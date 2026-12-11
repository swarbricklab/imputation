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

1. **QC** (`Snakefile_qc`, `rules/qc.smk`) — flags sample missingness,
   flags related samples, checks reported sex, and assigns ancestry by
   comparison against a 1000 Genomes reference.
2. **Imputation** (`Snakefile_imputation`, `rules/imputation.smk`) — matches measured
   GRCh38 alleles to the phasing reference, phases one cohort, imputes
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

- **VCF** — genotype calls for all samples (hg19 for QC; hg38 for imputation on all measured chromosomes)
- **psam** — a sample description file for `plink`
- **id map** — maps original sample ids to the `plink`-safe ids in the `.psam`

## Outputs

- **QC**: a post-QC set of `plink` files (`pgen`/`pvar`/`psam`) with sex
  double-checked and ancestry assigned from the 1000 Genomes reference, plus:
  - `unrelated_sample_ids.txt` — the largest set of post-QC samples in which no
    pair is related (KING `--king-cutoff`); used downstream for variant statistics.
    It holds one array per donor, chosen by plink2 without regard to tissue or
    call rate. To count site statistics over germline arrays, list them in
    `deps.reference_arrays`.
  - `derived_sample_metadata.csv` — per-sample sex, inferred ancestry, kinship
    group and genotyping call rate. Its `gussid` and `kinship_group` are PLINK
    ids, which spell a hyphen as an underscore. `array_id` is the array's id
    as the VCFs and the `qc/` tables write it, so join on that column.
- **Imputation** writes indexed `imputed_wide.hg38.vcf.gz` and `imputed_filtered.hg38.vcf.gz`. The wide parent includes every modeled allele and measured-only alleles on the selected autosomes, X, Y and mitochondrial chromosomes. Where the ordered REF and ALT match, the parent takes the modeled record and retains its GP and DS. Every exact measured allele carries `MEASURED`, `MEASURED_PROBE` and the corresponding raw per-sample genotypes in `FORMAT/MGT`. Where the measured file gives each call a quality (`FORMAT/GQ`, which the genotyping module writes from its caller's confidence), the quality travels beside the call as `FORMAT/MGQ`, one value per probe in the same order, missing where the probe made no call; a measured file without `GQ` gives the file as it was before the tag. Phasing reads the calls alone. A modeled overlap retains its modeled GT, GP and DS. An unmatched measured record carries `MEASURED_ONLY`, including its original GT, missing calls, ploidy and `GQ`. Repeated raw-only alleles retain one row per probe, with that probe’s ID, GT, AC/AN and MGT. On a modeled overlap the single model record lists every matching probe and its MGT in producer order. Measured multiallelic records retain their ordered ALT list and original GT indices. The native Minimac4 1.0.2 model and its M3VCF reference represent biallelic variants. [Minimac4 source](https://github.com/statgen/Minimac4/blob/v1.0.2/src/HaplotypeSet.cpp#L886-L892) · [M3VCF reference converter](https://github.com/Santy-8128/Minimac3/blob/master/src/HaplotypeSet.cpp#L1267-L1271). An exon overlap sets `EXON=1`. The child, `imputed_filtered.hg38.vcf.gz`, selects biallelic SNPs with `EXON=1 && ((IMPUTED=0 && MEASURED_ONLY=0) || (IMPUTED=1 && MAF >= post_maf && R2 > post_r2) || (MEASURED_ONLY=1 && CHROM=="chrX"))`. By class of record it keeps typed records (the probe entered phasing, so Minimac writes no `IMPUTED`) at any MAF and R2, since a probe measured them (their `GT`, `DS` and `GP` are Minimac's call at a site it was given; the probe's own call is in `MGT`, and where the probe made no call, which `MGT` writes as `./.`, phasing filled the genotype in); imputed records that pass both floors, including a record a probe also measured (`MEASURED=1` does not admit a record by itself, and the probe's call stays in `MGT`); and measured-only records on chrX, which no model covers. A chrX record of the view has no `R2`, a male's calls there are haploid outside the regions shared with chrY, and a record a recalled probe set measured carries `OTV_RECALLED`; `docs/PANEL_FILTERS.md` says what a reader does with them. Measured-only records on autosomes, chrY and chrM stay in the wide file. The child is written in the contig order of `refs.hg38_chr_fai`, with that file's contig lines in its header. The parent hash, size, sample count and record count are in `qc/run.json`.
- [`docs/PANEL_FILTERS.md`](docs/PANEL_FILTERS.md) lists the fields of the wide parent worth filtering on for a donor panel, with the error against sequencing and the share of single-cell read sites measured at candidate cut-offs on one cohort.
- `low_call_rate` in the per-array QC metadata reports whether the fraction of missing calls exceeds `indiv_missingness_mind`. The default retains these arrays. Use `remove_low_call_rate_arrays: true` for the historical removal policy. An array whose sex the genotyping module's APT could not call has its chrX calls outside the pseudoautosomal regions written as missing, about two points of missingness on the UK Biobank array, so it can pass the threshold for that reason; genotyping's `n_x_nonpar_called_raw` tells the two cases apart.

### QC reports

Each workflow also writes a `qc/` folder inside its output folder:
`<outs.post_qc_plink>/qc/` for the QC workflow and `<outs.results>/qc/` for the
imputation workflow. The reference population list and allele-selection evidence record the populations and sites used by imputation.

Files the tools already write are kept under `qc/<tool>/` with the tool's own
names:

| Workflow | File | What it holds |
|---|---|---|
| QC | `plink2/sample_missingness.smiss` | Missing calls per array, before `--mind` |
| QC | `plink2/indiv_missingness.mindrem.id` | The arrays `--mind` removed; plink2's header alone when it removed none |
| QC | `plink/check_sex.sexcheck` | plink's sex check: the F statistic and the sex it infers per array |
| QC | `plink2/final_subset_pruned_data_pcs.sscore`, `plink2/subset_pruned_1000g_pcs_projected.sscore` | Principal-component scores of the arrays and of the 1000 Genomes reference, which the ancestry assignment clusters |
| QC | `plink2/relatedness_check.kin0`, `plink2/relatedness_check.king.cutoff.in.id`, `plink2/relatedness_check.king.cutoff.out.id` | KING's kinship table and the arrays it keeps in and leaves out of the unrelated subset (copies of the files in `relatedness/`) |
| Imputation | `vcftools/cohort_het.het`, `filter_het/cohort_het_failed.inds` | Heterozygosity per array, and the arrays more than 3 SD from their ancestry group's mean rate. With `het_remove_outliers: false` they are listed here and kept in the VCF |
| Imputation | `minimac4/cohort.info.gz` | Minimac's per-site accuracy and frequency, its `.info` files joined over the chromosomes |
| QC, Imputation | `run.json` | The run record of each workflow: a digest of every input, each tool's version, the parameters read, and a digest and row count of each kept table and delivered file. `run_id` is a digest of the inputs, tools and parameters. The module's commit is read when the record is written, so a move of the module's pin that changes no rule and no script plans nothing over a finished run. A pin move that changes a script plans the rules that run it, and a rule that keeps a report reads temporary files of Eagle or Minimac, so those tools are planned with it: where the change alters no output, run `snakemake --touch` over the finished run first |
| Imputation | `run_header.txt` | The header lines given to both delivered VCFs, `##imputation_run_id` among them. Kept so that writing the record again does not plan the wide file again. The exon view takes the line from the run that writes it, so after a change of `post_maf`, `post_r2` or `refs.hg38_chr_fai` alone the view carries the new id and the wide file the id it was written with |
| Imputation | `measured_samples.txt` | The arrays that passed QC, by the id the producer's hg38 VCF gives them, one per line in the order of the post-QC PSAM |
| Imputation | `modeling_samples.tsv` | One row per array that passed QC: its id, its PLINK id, its ancestry group and whether it enters phasing and imputation (`enters_model` is false only for an array the heterozygosity filter removes, with `het_remove_outliers: true`) |
| Imputation | `wide_output.tsv` | One row for `imputed_wide.hg38.vcf.gz`: its sha256, size, sample count and record count, which `run.json` repeats |

The imputation reports retain results for the single `cohort` batch. `phasing_population_members.tsv` maps the target IIDs to the population codes in `phasing_populations.tsv`. `phasing_reference_tests.tsv.gz` and `phasing_site_selection.tsv.gz` give the reference population counts, HWE, missingness and overlapping rejection reasons. A probe record the producer flags `OTV_RECALLED` (genotyping's OTV recall recovered the probe set; such calls disagree with sequencing at about one in five sequenced variants) is withheld from phasing with the reason `otv_recalled`, and the funnel then counts it at a step `withhold_otv_recalled` before `select_common_sites`. The record still reaches `imputed_wide.hg38.vcf.gz` as a measured record with the probe's call in `MGT`, and the wide file carries `OTV_RECALLED` in INFO, on a measured-only record and on a modeled record all of whose matching probes are flagged, so a panel builder can filter on it. Where an ordinary probe set measures the same allele, the recalled probe set is not used for it: `phasing_allele_match.tsv.gz` gives it the decision `otv_recalled_duplicate`, so the allele enters phasing from the ordinary probe set, and the modeled record lists only the ordinary probe sets in `MEASURED_PROBE` and `MGT`, without the flag. A producer VCF without the flag gives the same outputs as before. Per chromosome, `phasing_allele_match.tsv.gz` records the original probe ID and its allele match to the phasing reference, and `phasing_outcomes.tsv.gz` records the result for each measured probe in Eagle. `arrays.imputation.phasing.tsv` and `site_funnel.imputation.tsv` retain the actual sample order and stage counts. The original probe coordinates and calls come from the producer's hg38 VCF. The retired module liftover and allele-harmonization reports are replaced by these ordered-allele checks.

The QC workflow's record of the module's 20-array test run follows, abridged, with each
digest cut to its first 12 characters and `"…": "…"` where entries are left out:

```json
{
  "git_commit": "<commit of the module that ran>",
  "git_commit_status": "read",
  "git_dirty": false,
  "host_versions": {"numpy": "1.26.3", "pandas": "2.1.4", "python": "3.12.1", "snakemake": "7.32.4"},
  "ignored_keys": [],
  "inputs": {
    "input_vcf": {"file_sha256": "2c4c25d2d2f1…", "n_bytes": 26751061, "n_records": 805744},
    "input_psam": {"file_sha256": "193ad3025a33…", "n_bytes": 452, "n_rows": 20},
    "…": "…"
  },
  "module": "imputation",
  "outputs": {
    "unrelated_sample_ids.txt": {"file_sha256": "f0e65c31b5b8…", "n_bytes": 153, "n_rows": 20},
    "…": "…"
  },
  "parameters": {"king_cutoff": 0.0884, "king_duplicate_cutoff": 0.3, "ld_prune": "50 5 0.5", "…": "…"},
  "run_id": "5a44d97a31feae44",
  "tables": {
    "arrays.imputation_qc.tsv": {"file_sha256": "f3904deead81…", "n_bytes": 723, "n_rows": 20},
    "…": "…"
  },
  "tools": {
    "plink": {"container": "docker://ghcr.io/swarbricklab/imputation-plink:20260928", "execution": "container",
              "version_source": "executable", "versions": {"plink": "1.90b6.21", "plink2": "2.00a3.7LM"}},
    "…": "…"
  },
  "units_version": 1,
  "workflow": "qc"
}
```

The imputation workflow's record has the same keys, with each delivered VCF
under `outputs`.

### Related samples

No sample is removed by the sex, ancestry or relatedness checks.
QC preserves each supplied sex value, including unknown. The PLINK chromosome-X estimate and disagreement flag are available in `qc/arrays.imputation_qc.tsv`. An ancestry mismatch updates the PCA assignment.
Related samples (in practice, repeat arrays of the same donor) also stay: the final VCF is used for SNP demultiplexing, so every array a donor has must remain available downstream.
The default statistics use the post-QC unrelated subset. A consumer can list raw IDs in `deps.reference_arrays`. In that case, an unrelated set is chosen within the eligible arrays using the QC kinship pairs. Use `deps.kinship_pairs` for a historical QC run whose kinship table is outside the post-QC reports directory. Set `params.kinship_cutoff` to the QC cutoff and ensure its retained table includes all pairs above that cutoff. A QC run with no run record also needs `params.kinship_table_floor`, the lowest kinship its pairs table reports, which may not exceed the cutoff; with a run record both values are read from it. All target arrays receive the same selected site list. HWE is tested within ancestry groups having enough called unrelated reference arrays (`min_stats_samples`, default 50). `exclude_unobserved_allele` tests if both alleles were observed in the reference subset. `missingness_population` selects ALL or REFERENCE as the missingness denominator.

Minimac retains native AF and R². `AC_REF`, `AN_REF` and `AF_REF` count called alleles in the eligible unrelated arrays. `NH_<group>` and `AF_HDS_<group>` give the haplotype dosage count and mean per ancestry group. The header gives the reference sample count per group. The per-chromosome tables `qc/minimac4/chr<N>.haplotype_stats.tsv.gz` hold these columns, the same two for all arrays (`NH_COHORT`, `AF_HDS_COHORT`) and `R2_<group>` and `R2_COHORT`, the haplotype dosage variance divided by p(1−p). R² there is missing for monomorphic populations and where fewer than `min_r2_arrays` arrays have two callable haplotypes (default 2). The VCF's INFO carries none of the R² columns or the cohort columns: scored against whole-genome sequencing on arrays outside their own calculation, the group R² ranked errors worse than Minimac's `R2` in every group, and the cohort columns repeat Minimac's `R2` and `AF`. Read `R2` per record and `GP` per genotype.

In the metadata, arrays of the same donor (kinship at or above `king_duplicate_cutoff`; repeat arrays or identical twins) share a `kinship_group`, and `genotype_call_rate` gives a basis for choosing among them.
The key is optional, and its default (0.3, the template's value) sits below the textbook same-person value (~0.35) because tumour arrays lose heterozygous sites (loss of heterozygosity), which lowers a donor's tumour–blood kinship, while staying well above the 0.25 expected for parent–child or sibling pairs.
The PLINK diagnostic uses the cohort allele frequencies and the biallelic X markers of the hg19 fileset outside the pseudoautosomal regions (2,699,521 to 154,931,043), so an array with no call there is undetermined. Marker LD and ancestry are unadjusted. Tumour allele loss can affect its F statistic. The retained check log records how many X markers PLINK scanned.

A second diagnostic in `qc/arrays.imputation_qc.calibrated_sex.tsv` uses the non-PAR interval on hg19 (2,699,521–154,931,043), exact REF/ALT matches, and the post-QC ancestry assignment. Within the matching 1000 Genomes superpopulation it estimates frequencies on female founders, keeps polymorphic markers and prunes LD in windows of 50 markers, shifting by 5 and using an r² cutoff of 0.2. PLINK reads those external frequencies with `--read-freq` when estimating X F. The table reports the reference sample count, pruned marker count, callable target marker count and default PLINK call. Missing populations and empty marker sets have an explicit status. The retained marker table records the frequency and allele denominator. Both checks leave the supplied sex field unchanged. Neither can contradict a male call made by the genotyping module's APT: APT calls chromosome X outside the pseudoautosomal regions as one copy for an array it calls male, so the input holds no heterozygous call there and both F statistics are 1 whatever the array's true sex. A male array called female is still seen. [PLINK sex check](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex) · [PAR boundaries](https://www.cog-genomics.org/plink/1.9/data#split_x) · [LD pruning](https://www.cog-genomics.org/plink/1.9/ld#indep)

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
| VCF manipulation | `bcftools` | 1.10.2 |
| QC, ancestry, format conversion | `plink` / `plink2` | 1.90b6.21 / 2.00a3.7 |
| Heterozygosity | `vcftools` | 0.1.16 |
| Phasing | `Eagle` | 2.4.1 |
| Imputation | `Minimac4` | 1.0.2 |
| Het filter + ancestry-PCA plotting (R scripts) | `R` (`r-base`) | 4.3 |
| Initial sample reheader | `bcftools` (biocontainer) | 1.21 |

Versions are pinned to those the upstream monolithic `.sif` shipped — see
`docs/UPSTREAM_DIFFERENCES.md`.

> **Containerised.** The former monolithic image
> (`SNP_imputation_1000g_hg38.sif`) has been retired. **By default** every rule runs
> from a pinned, public per-rule OCI image under
> [`ghcr.io/swarbricklab`](https://github.com/orgs/swarbricklab/packages) (built with
> [absconda](https://github.com/swarbricklab/absconda)), selected via the `containers:` map in the config; run with
> `--use-singularity` (the bundled `nci` profile already does). Minimac4 (no bioconda
> package) and Eagle (bioconda's build runs on one thread) are baked into their images
> from the upstream releases (`containers/`); the reheader step uses
> the public `quay.io/biocontainers/bcftools:1.21` image.

## Reference data and provenance

All reference data is **public** and tracked via `dvc import-url` from public
sources (see the `.dvc` files under `resources/`), so it can be fetched without
access to any private registry:

- `resources/eQTLGenImpRef.tar.gz` — sceQTL-Gen / Powell Lab bundle (Minimac4
  imputation reference, 1000 Genomes 30x-GRCh38 phasing/panel, GRCh38 QC FASTA)
- `resources/1000G.tar.gz` — 1000 Genomes phase-3 plink (ancestry QC)
- `resources/bed/hg38exonsUCSC.bed` — hg38 exon BED
- `resources/liftover/GRCh37_to_GRCh38.chain.gz` — Ensembl GRCh37→GRCh38 liftover chain; still tracked, but no rule reads it, since imputation reads the producer's hg38 VCF
- `resources/genomes/chr_map/`, `resources/genomes/GRCh38_chr.fai` — small, git-tracked

Fetch, then extract into the paths the config/rules expect:

```bash
# If you have access to the project's DVC remote:
dvc pull
# Or, without remote access, re-download straight from the public source URLs:
dvc update resources/eQTLGenImpRef.tar.gz.dvc resources/1000G.tar.gz.dvc \
           resources/bed/hg38exonsUCSC.bed.dvc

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
  (1000 Genomes Project; Minimac4; Eagle; plink; bcftools).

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

## Configuration

Each workflow reads one YAML config, checked against
`workflow/schemas/config_qc.schema.yaml` or
`workflow/schemas/config_imputation.schema.yaml` when the workflow starts.
`config/template_qc.yaml` and `config/template_imputation.yaml` describe every
key. The imputation workflow sets a default for these optional keys, among
others, so a config without them runs as before:

| Key | Default | Meaning |
|---|---|---|
| `params.min_stats_samples` | `50` | Unrelated reference arrays an ancestry group needs, in all and with a call at the site, before a site is tested for HWE in that group; a smaller group is not tested ([Related samples](#related-samples)) |
| `params.het_remove_outliers` | `false` | Remove heterozygosity-rate outliers within an ancestry group |
| `params.chromosomes` | 1 to 22 | Autosomes to split by chromosome, phase and impute, as integers without repeats |

A shorter `chromosomes` list makes a smaller run, for a test or a first look.
The measured calls are read for the listed autosomes only, so site selection,
each array's heterozygosity rate, phasing and imputation see those autosomes
alone, and the heterozygosity rate differs from a full run's. chrX, chrY and
chrM are not imputed. Their records are copied into the wide file from
`deps.input_vcf` whatever the list holds, so a run with
`chromosomes: [20, 21, 22]` writes chr20, chr21 and chr22 and the same chrX,
chrY and chrM records as a full run.

Set `chromosomes` in a config file. Snakemake 7 reads a value given with
`--config` as text, so `--config 'params={chromosomes: [21, 22]}'` stops at start
with `'21' is not of type 'integer'`. A second `--configfile` flag replaces the
first, so for a one-off list write it in a small file and give both files to one
flag:

```bash
# chromosomes.yaml holds the line: params: {chromosomes: [20, 21, 22]}
snakemake --snakefile modules/imputation/workflow/Snakefile_imputation \
    --configfile config/imputation/config_imputation.yaml chromosomes.yaml
```

`run_imputation.sh` passes its own `--configfile` flag before the arguments it
is given, so through the driver the flag names the config file again:
`./modules/imputation/run_imputation.sh --configfile config/imputation/config_imputation.yaml chromosomes.yaml`.

## Tests

- `.tests/ci/` holds the placeholders for the data-free dry runs of
  `.github/workflows/ci.yml`.
- `.tests/integration/` holds the DVC-tracked fixture and its expected results.
  The fixture is four files imported from the genotyping module's own test
  output (20 arrays, one ancestry group), and `run_test.sh` runs both
  workflows on them. The expected results are every file that run writes,
  apart from the two run records and PLINK's sex-check log, which name the
  commit, the host or the time. After a run,
  `dvc status .tests/integration/results.dvc` reports whether any file differs.
- `.tests/unit/` holds pytest tests of the scripts in `workflow/scripts/` and
  of the config schema, with small made-up inputs. CI runs them with
  `pytest -q .tests/unit`.

`workflow/schemas/qc_columns.tsv` is the column dictionary of the workflows'
QC tables, with one row per table and column. Its nine required columns may be
followed by `definition` and `values`.

## Status

Public, citable (`CITATION.cff`), and reproducible from public inputs.
Runs are deterministic: reruns from identical inputs are byte-identical.
Deliberate divergences from the upstream
sc-eQTLGen pipeline are documented in `docs/UPSTREAM_DIFFERENCES.md`; planned
post-1.0 improvements are tracked in the
[issue tracker](https://github.com/swarbricklab/imputation/issues).
