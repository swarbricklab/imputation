# imputation

[![DOI](https://zenodo.org/badge/882188659.svg)](https://doi.org/10.5281/zenodo.23405367)
[![CI](https://github.com/swarbricklab/imputation/actions/workflows/ci.yml/badge.svg)](https://github.com/swarbricklab/imputation/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.32.4-brightgreen.svg)](https://snakemake.github.io)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Code style: snakefmt](https://img.shields.io/badge/code%20style-snakefmt-000000.svg)](https://github.com/snakemake/snakefmt)
[![WorkflowHub](https://img.shields.io/badge/WorkflowHub-2342-14b8a6.svg)](https://workflowhub.eu/workflows/2342)

A Snakemake workflow that takes **measured genotypes** (a VCF, e.g. from the
[genotyping](https://github.com/swarbricklab/genotyping) workflow) and prepares
them for single-cell demultiplexing by quality-controlling the calls and
**imputing** missing variants against a 1000 Genomes reference panel.

It contains two workflows that run in sequence:

1. **QC** (`Snakefile_qc`, `rules/qc.smk`) — filters samples (missingness),
   flags related samples, checks reported sex, and assigns ancestry by
   comparison against a 1000 Genomes reference.
2. **Imputation** (`Snakefile_imputation`, `rules/imputation.smk`) — lifts the
   genotypes to GRCh38, harmonises and fixes reference alleles, phases, imputes
   missing variants against a 1000 Genomes reference panel, and filters the
   result (MAF, imputation R², exonic regions) to produce SNP profiles.

These are the second and third stages of the SNP-based demultiplexing pipeline:

```
[genotyping](https://github.com/swarbricklab/genotyping)  ->  imputation (this repo: QC + imputation)  ->  [snp_demux](https://github.com/swarbricklab/snp_demux) (Demuxafy)
```

The final VCF of imputed SNP profiles is consumed by the [snp_demux](https://github.com/swarbricklab/snp_demux) workflow which uses
[Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/) to
assign cells to donors in multiplexed 10x Chromium pools.

> This workflow was **adapted from the sc-eQTLGen consortium WG1 genotype-QC + imputation
> pipeline** (Powell Lab / Garvan;
> [sc-eQTLgen-consortium/WG1-pipeline-QC](https://github.com/sc-eQTLgen-consortium/WG1-pipeline-QC)).
> See [`docs/UPSTREAM_DIFFERENCES.md`](docs/UPSTREAM_DIFFERENCES.md) for exactly how this
> version differs (and how it relates to the Powell Lab's sibling `SNP_imputation_1000g_hg38`).
> Citation details are in [`CITATION.cff`](CITATION.cff) and under [Attribution](#attribution) below.

## Inputs (from `genotyping`)

- **VCF** — genotype calls for all samples (hg19 for QC; hg38 for imputation, used only for chrX/chrY)
- **psam** — a sample description file for `plink`
- **id map** — maps original sample ids to the `plink`-safe ids in the `.psam`

## Outputs

- **QC**: a post-QC set of `plink` files (`pgen`/`pvar`/`psam`) with sex
  double-checked and ancestry assigned from the 1000 Genomes reference, plus:
  - `unrelated_sample_ids.txt` — the largest set of post-QC samples in which no
    pair is related (KING `--king-cutoff`); used downstream for variant statistics.
  - `derived_sample_metadata.csv` — per-sample sex, inferred ancestry, kinship
    group and genotyping call rate.
- **Imputation**: imputed, filtered SNP profiles ready for Demuxafy.

### Related samples

No sample is removed by the sex, ancestry or relatedness checks.
A sample that fails the sex or ancestry check has its annotation corrected instead: sex to the value inferred from the genotypes, ancestry to the PCA assignment.
Related samples (in practice, repeat arrays of the same donor) also stay: the final VCF is used for SNP demultiplexing, so every array a donor has must remain available downstream.
So that repeat arrays don't distort the variant statistics (HWE, MAF), those are computed on the unrelated subset only (`unrelated_sample_ids.txt`) and the resulting variant filters are applied to all samples (see rule `filter_preimpute_vcf`).
The exception is per-variant missingness, which measures probe quality: every array is an independent observation of that, so it is taken over all samples.
An ancestry batch with fewer than `min_stats_samples` unrelated samples (default 50) skips the HWE and MAF tests and gets the missingness filter only.
Group statistics mean little in a small batch, and requiring a site to vary within it mostly removes sites the few samples happen to agree at, which leaves too few measured sites to impute from.
50 is a rule of thumb, not a derived optimum: at the default `snp_hwe` of 1e-6 the HWE test cannot reject anything with fewer than about 24 samples, and at 50 samples a variant at 5% frequency is still only expected about 5 times.
In the metadata, arrays of the same donor (kinship at or above `king_duplicate_cutoff`; repeat arrays or identical twins) share a `kinship_group`, and `genotype_call_rate` gives a basis for choosing among them.
Sex is set per array from its own genotypes, so the arrays of one donor can disagree (a tumour array that has lost an X chromosome can be called male or left unknown); consumers should reconcile sex within a `kinship_group`.
The key is optional, and its default (0.3, the template's value) sits below the textbook same-person value (~0.35) because tumour arrays lose heterozygous sites (loss of heterozygosity), which lowers a donor's tumour–blood kinship, while staying well above the 0.25 expected for parent–child or sibling pairs.

## Rule graphs

### Plink QC

![QC rule graph](docs/qc_rulegraph.svg)

### Imputation

![Imputation rule graph](docs/imputation_rulegraph.svg)

## Tools

The rules drive standard population-genetics tooling, each pinned to a specific
public version:

| Step | Tool | Version |
|------|------|---------|
| VCF manipulation, reference fixing (`+fixref`) | `bcftools` | 1.10.2 |
| QC, ancestry, format conversion | `plink` / `plink2` | 1.90b6.21 / 2.00a3.7 |
| Missingness, heterozygosity, site filtering | `vcftools` | 0.1.16 |
| Liftover hg19 → GRCh38 | `CrossMap` | 0.6.5 |
| Strand/allele harmonisation | `GenotypeHarmonizer` | 1.4.23 |
| Phasing | `Eagle` | 2.4.1 |
| Imputation | `Minimac4` | 1.0.2 |
| Het filter + ancestry-PCA plotting (R scripts) | `R` (`r-base`) | 4.3 |
| Initial sample reheader | `bcftools` (biocontainer) | 1.21 |

Versions are pinned to those the upstream monolithic `.sif` shipped — see
`docs/UPSTREAM_DIFFERENCES.md`.

> **Containerised, with a conda fallback.** The former monolithic image
> (`SNP_imputation_1000g_hg38.sif`) has been retired. **By default** every rule runs
> from a pinned, public per-rule OCI image under
> [`ghcr.io/swarbricklab`](https://github.com/orgs/swarbricklab/packages) (built with
> [absconda(https://github.com/swarbricklab/absconda)), selected via the `containers:` map in the config; run with
> `--use-singularity` (the bundled `nci` profile already does). GenotypeHarmonizer and
> Minimac4 (no bioconda package) are baked into their images; the reheader step uses
> the public `quay.io/biocontainers/bcftools:1.21` image.
>
> **No Singularity/Apptainer?** Every rule also carries a commented `conda:` directive
> pointing at `workflow/envs/*.yaml` (the same pinned versions). Uncomment the `conda:`
> blocks and run with `--use-conda` instead of `--use-singularity` to build the tools
> from conda — no container runtime required. See issue #23.

## Reference data and provenance

All reference data is **public** and tracked via `dvc import-url` from public
sources (see the `.dvc` files under `resources/`), so it can be fetched without
access to any private registry:

- `resources/eQTLGenImpRef.tar.gz` — sceQTL-Gen / Powell Lab bundle (Minimac4
  imputation reference, 1000 Genomes 30x-GRCh38 phasing/panel, GRCh38 QC FASTA)
- `resources/1000G.tar.gz` — 1000 Genomes phase-3 plink (ancestry QC)
- `resources/bed/hg38exonsUCSC.bed` — hg38 exon BED
- `resources/liftover/GRCh37_to_GRCh38.chain.gz` — Ensembl GRCh37→GRCh38 liftover chain
- `resources/genomes/chr_map/`, `resources/genomes/GRCh38_chr.fai` — small, git-tracked

Fetch, then extract into the paths the config/rules expect:

```bash
# If you have access to the project's DVC remote:
dvc pull
# Or, without remote access, re-download straight from the public source URLs:
dvc update resources/eQTLGenImpRef.tar.gz.dvc resources/1000G.tar.gz.dvc \
           resources/bed/hg38exonsUCSC.bed.dvc \
           resources/liftover/GRCh37_to_GRCh38.chain.gz.dvc

./prep.sh    # extract the archives into place; tarballs can then be deleted
```

## Attribution

Adapted from the sc-eQTLGen consortium **WG1 genotype-QC + imputation pipeline**
([sc-eQTLgen-consortium/WG1-pipeline-QC](https://github.com/sc-eQTLgen-consortium/WG1-pipeline-QC);
Powell Lab / Garvan) — see [`docs/UPSTREAM_DIFFERENCES.md`](docs/UPSTREAM_DIFFERENCES.md) for
the differences, including how it relates to the Powell Lab's sibling pipeline
`powellgenomicslab/SNP_imputation_1000g_hg38`. The sc-eQTLGen WG1 authors (Powell Lab) have
said they are happy for this adapted workflow to be released under the MIT licence with
attribution.

**If you use this workflow — including in any publication arising from it — please cite the
sc-eQTLGen sources, as requested by the WG1 authors:**

- Kaptijn *et al.* (2026), *bioRxiv* — the main sc-eQTLGen consortium paper,
  "Federated single-cell QTL meta-analysis reveals novel disease mechanisms"
  ([doi:10.64898/2026.01.20.700519](https://doi.org/10.64898/2026.01.20.700519)).
- van der Wijst *et al.* (2020), *eLife* — the single-cell eQTLGen consortium.
- The sc-eQTLGen consortium **WG1 genotype-QC + imputation pipeline** (the upstream source
  this workflow is adapted from; linked above).
- Neavin *et al.* (2024), *Genome Biology* — **Demuxafy**, the downstream
  demultiplexing framework these SNP profiles feed.
- The reference panels and tools above per their own citation requirements
  (1000 Genomes Project; Minimac4; Eagle; plink; bcftools; GenotypeHarmonizer;
  CrossMap).

See `CITATION.cff` for how to cite this workflow itself.

## Running

Each stage has a driver script that runs from the top of a super-project that
mounts this repo as a module (see
[brca_mega_atlas-data](https://github.com/swarbricklab/brca_mega_atlas-data)):

```bash
./modules/imputation/run_qc.sh           # QC stage
./modules/imputation/run_imputation.sh   # imputation stage
```

On NCI the driver uses the shared PBS profile carried as a nested submodule
(`profiles/global` → `swarbricklab/snakemake_config`). Check the repo out
recursively:

```bash
git submodule update --init --recursive
```

## Status

Public, citable (`CITATION.cff`), and reproducible from public inputs — ready for the
**v1.0.0** release. Runs are deterministic: reruns from identical inputs are byte-identical.
Deliberate divergences from the upstream
sc-eQTLGen pipeline are documented in `docs/UPSTREAM_DIFFERENCES.md`; planned
post-1.0 improvements are tracked in the
[issue tracker](https://github.com/swarbricklab/imputation/issues).
