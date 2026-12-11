# Differences from the upstream sc-eQTLGen WG1 pipeline

This workflow is adapted from the **sc-eQTLGen consortium WG1 genotype-QC + imputation
pipeline** (Powell Lab / Garvan; maintainer Drew Neavin — the group behind
[Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/)). The WG1 pipeline
was built for germline PBMC/blood cohorts to support the OneK1K project; our adaptations are
partly intended to support tumour cohorts, where some loss of heterozygosity (LOH) is to be
expected.

- Upstream repo: <https://github.com/sc-eQTLgen-consortium/WG1-pipeline-QC>
  (pinned reference for the comparison below: `@a9a81bd`,
  `Imputation/includes/{urmo_imputation_hg38.smk, plink_gender_ancestry_QC.smk}`)
- Upstream docs: <https://wg1-pipeline-qc.readthedocs.io/>
- Inherited scripts: `scripts/filter_het.R`, `PCA_Projection_Plotting.R`
  (*Jose Alquicira Hernandez, 2019*).

> **A note on lineage.** The Powell Lab also publishes
> [`powellgenomicslab/SNP_imputation_1000g_hg38`](https://github.com/powellgenomicslab/SNP_imputation_1000g_hg38),
> a **sibling** of WG1 — *not* our parent and not WG1's ancestor. The two repos share a
> common sc-eQTLGen origin and diverged on 2021-11-16 (when the Powell repo was spun out);
> Powell then switched ancestry assignment from `pam` clustering to `knn` (2022-06) and
> carries no post-imputation filtering. This workflow is on the **WG1 line** — it keeps
> `pam` clustering and an R²/MAF/exon post-imputation filter, both of which Powell dropped
> after the split. The table includes Powell to make the distinction explicit; everything
> after the table compares against WG1.

## At a glance

| Aspect | **This workflow** | **WG1-pipeline-QC** `@a9a81bd` | Powell `SNP_imputation_1000g_hg38` `@437b0bd` |
|---|---|---|---|
| Input | VCF → pgen (`reheader_vcf`; genotyping's psam: APT's `SEX`, `Provided_Ancestry=NONE`) | starts from pgen (real `SEX`/`Provided_Ancestry`) | starts from pgen |
| het `het_pass` logic | symmetric `&` (fixed) | **OR-bug** — keeps low-het outliers | symmetric `&` |
| het outlier removal | opt-in, **default keep all** | always removes | always removes |
| Ancestry method | `pam(PC1–10)`, explicit cols | `pam(scores[,2:11])` — **IID-col bug** | `knn` (caret, PC1–10) |
| Sex/ancestry mismatch | sex kept and reported per array; ancestry auto-`UPDATE`, unattended | blank col, **interactive** curation | blank col, interactive |
| Pre-imputation MAF | **none**: sites are chosen by missingness, HWE within ancestry groups and an unobserved-allele test | per-ancestry, **interactive prompt** | per-ancestry, interactive |
| Chromosomes | 1–22 imputed **+ measured X, Y and mitochondrial records kept** | 1–22 only (X/Y dropped) | 1–22 only |
| Post-imputation filter | `exon_view` of the wide file | `filter4demultiplexing` | **none** |
| &nbsp;&nbsp;· R² | **`> post_r2`** (0.8), configurable | `>= 0.3`, hardcoded | — |
| &nbsp;&nbsp;· MAF | `>= post_maf`, configurable (0.05) | `>= 0.05`, hardcoded | — |
| &nbsp;&nbsp;· scope | imputed records only; typed records kept, measured-only records on chrX only | all variants | — |
| &nbsp;&nbsp;· `+fill-tags` first | no (uses Minimac MAF) | yes | — |
| &nbsp;&nbsp;· complete-cases (`--max-missing 1`) | **no** | yes | — |
| Final chr naming | `wide_imputation_parent`: `chr` names from `int2chr`, run-varying headers stripped (deterministic) | string order, run-varying | string order, run-varying |
| Relatedness check | yes | no | no |
| Sample-metadata export | yes | no | no |
| Tooling | per-rule public OCI images | monolithic `.sif` | monolithic `.sif` |
| Reference data | public `dvc import-url` + `prep.sh` | baked / manual | baked / manual |

The sections below explain the *why* behind these differences (all vs WG1).

## Processing differences

### Bug fixes

**Heterozygosity-rate filter** (`scripts/filter_het.R`). WG1's "passed" subset uses a
malformed boolean that collapses to `HET_RATE < mean + 3*sd` (both clauses use `<`), so it
only removes *high*-het outliers and silently keeps every *low*-het one:

```r
# WG1 (buggy): both OR clauses reduce to (HET_RATE < mean + 3*sd)
het_pass <- subset(het, (HET_RATE < mean-3*sd) | (HET_RATE < mean+3*sd))
# ours: symmetric +/-3 SD
het_pass <- subset(het, (HET_RATE > mean-3*sd) & (HET_RATE < mean+3*sd))
```

We use the symmetric band and make removal opt-in via `het_remove_outliers` (**default
`false`**: list outliers, found within each ancestry group, in
`qc/filter_het/cohort_het_failed.inds` beside the rates in `qc/vcftools/cohort_het.het`, keep
all samples). Rationale: tumour-derived
genotypes have low heterozygosity from LOH; dropping them discards good donors and harms
demultiplexing. (The sibling Powell repo independently uses the symmetric band too.)

**Ancestry-PCA clustering** (`PCA_Projection_Plotting.R`). WG1 clusters with
`pam(scores[, 2:11], …)`, which positionally includes the IID column instead of ten PCs,
collapsing borderline ancestry calls under R ≥ 4. We select the PC columns explicitly
(`pam(scores[, pc_cols], …)`).

**LD pruning before the ancestry PCA and KING** (`prune_1000g`). WG1 prunes the 1000 Genomes
reference with `--indep-pairwise` and then keeps the markers listed in `.prune.out`, which are
the ones pruning excludes. This workflow keeps the markers listed in `.prune.in`, which are in
approximate linkage equilibrium, as the
[PLINK 2 documentation of `--indep-pairwise`](https://www.cog-genomics.org/plink/2.0/ld)
describes them and as the module's calibrated X check (`calibrated_x_check.sh`) already does.
The ancestry PCA and the KING kinship estimates therefore run on about three times as many
sites.

### Behavioural changes

**Fully automated, unattended operation.** WG1 prompts the operator interactively — for a
per-ancestry pre-imputation MAF, and to curate sex/ancestry mismatches (it writes a blank
`UPDATE/REMOVE/KEEP` column and halts). This version runs unattended: it keeps each array's
supplied sex and reports PLINK's sex checks beside it, auto-sets `UPDATE` for every ancestry
mismatch (to the PCA value) and takes thresholds from config, so **no sample is dropped for a
sex/ancestry mismatch**. Related samples are kept too
(see *Related samples kept* below), and so are arrays over the `--mind` missingness threshold,
unless `remove_low_call_rate_arrays: true`. Appropriate for an array cohort with no curated phenotype;
it is not a provided-vs-inferred QC gate.

**Measured records kept** (`wide_imputation_parent`). WG1 imputes autosomes 1–22 only and
discards X/Y. This workflow also imputes the autosomes only, and writes a wide file that adds
every measured allele the model lacks, with its original calls, from the genotyping stage's
hg38 VCF: on the imputed autosomes, X, Y and the mitochondrial chromosome. Such records carry
`MEASURED_ONLY`; every exact measured allele carries `MEASURED` and its raw calls in
`FORMAT/MGT`, with each call's quality in `FORMAT/MGQ` where the genotyping stage writes
`FORMAT/GQ`. Samples are in the imputed file's order.

**Array/VCF input front-end.** WG1 starts from a populated plink2 pgen/pvar/psam (real `SEX`,
`Provided_Ancestry`). This version takes the genotyping stage's VCF: `reheader_vcf` relabels
sample IDs from `id_map`; `run_plink` builds a pgen with the genotyping stage's psam, whose
`SEX` is APT's call (0 where APT made none) and whose `Provided_Ancestry` is `NONE`;
`wide_imputation_parent` renames samples back before the final output. With no provided ancestry,
every sample registers an ancestry mismatch that the auto-`UPDATE` fills.

**No pre-imputation MAF.** WG1 applies a per-ancestry MAF (from the interactive prompt).
This workflow applies none: `score_common_sites` keeps a site by its missingness
(`snp_missing_pct`), by HWE (`snp_hwe`) and, by default, by a test that both alleles are
observed in the unrelated reference arrays (`exclude_unobserved_allele`). Both run
`bcftools +fill-tags` first; ours counts the unrelated reference arrays apart (next
paragraph). `pre_maf` is still accepted in the config and no rule reads it.

**Related samples kept.** The relatedness check no longer removes anyone: the final VCF feeds
demultiplexing, so every array a donor has stays available. KING's keep-list is published as
`unrelated_sample_ids.txt` (or the arrays listed in `deps.reference_arrays`, thinned to an
unrelated set). The whole cohort is phased together: `score_common_sites` tests HWE within
each ancestry group on its unrelated reference arrays and applies the one resulting site list
to all samples (missingness is taken over all samples by default, `missingness_population`).
An ancestry group with fewer than `min_stats_samples` unrelated reference arrays (default 50)
gets no HWE test, so a small ancestry group keeps its measured sites. WG1 has no relatedness
step.

### New outputs

- **Relatedness check** (`relatedness_check`) — flags related sample pairs and defines the
  unrelated subset, exported as `unrelated_sample_ids.txt` (absent in WG1).
- **Sample-metadata export** (`export_sample_metadata`) — per-sample supplied sex, PCA ancestry,
  `kinship_group` (arrays of the same donor) and `genotype_call_rate` as first-class outputs.

### Post-imputation filtering

WG1's `filter4demultiplexing` runs `+fill-tags` → `bcftools filter 'MAF>=0.05 & R2>=0.3'`
(every variant) → exon/indel filter → `--max-missing 1` complete-cases. Our `exon_view`
derives `imputed_filtered.hg38.vcf.gz` from the wide file with one expression, biallelic SNPs
with `EXON=1 && ((IMPUTED=0 && MEASURED_ONLY=0) || (IMPUTED=1 && MAF >= post_maf && R2 > post_r2)
|| (MEASURED_ONLY=1 && CHROM=="chrX"))`, written in the contig order of `refs.hg38_chr_fai`. It keeps the
same *shape* — filter by MAF and R², restrict to exons — but differs, trading variant count
for confidence (fewer, higher-quality SNPs for demultiplexing):

- **R² `> post_r2`** (WG1: `>= 0.3`) and **MAF `>= post_maf`** — both **config params**
  (template values `0.8` / `0.05`), so a site can retune without editing rules.
- **imputed variants only**: typed variants (`IMPUTED=0`, the probe entered phasing) pass
  unconditionally, as measured calls. An imputed record passes only on MAF and R², also where
  a probe measured the same alleles (`MEASURED=1`). Measured-only records pass on chrX, which
  no model covers, and stay in the wide file elsewhere. WG1 applies its MAF/R² cut to every
  variant.
- **no `+fill-tags`** before the filter — uses Minimac4's emitted MAF rather than recomputing
  it across the cohort.
- **no `--max-missing 1`** complete-cases step — variants with any missing genotype are kept.
- **`wide_imputation_parent`** names chromosomes with the `chr` prefix and strips run-varying
  header lines, so reruns from identical inputs are byte-identical (WG1 leaves string-sorted
  output with run-varying headers). The sibling Powell repo has no post-imputation filtering
  at all.

## Packaging & reproducibility

- **Containers, not a monolith.** Each rule runs a pinned public tool in a per-rule OCI image,
  replacing the retired monolithic Singularity image.
  Tool versions are pinned to those the retired `.sif` shipped (bcftools 1.10.2, plink
  1.90b6.21 / plink2 2.00a3.7, vcftools 0.1.16, Eagle 2.4.1, Minimac4 1.0.2). See the
  README.
- **Public reference data** via `dvc import-url` + `prep.sh`, vs baked-in / manual refs.
- **Configurable thresholds** (`post_maf`, `post_r2`, `snp_missing_pct`, `snp_hwe`,
  `min_stats_samples`, `exclude_unobserved_allele`, `chunk_length`, `het_remove_outliers`) vs
  hard-coded / interactive.
- **Deterministic & unattended** — no interactive prompts; run-varying header metadata is
  stripped, so reruns from identical inputs are byte-identical; the final file is written in
  one stream, with no uncompressed copy beside it.
- **Portable execution** — Snakemake 7.32.4 (the `het_filter` param `remove` → `remove_outliers`,
  since `remove` is reserved); `nci` (PBS) + workflow profiles; runs as a submodule in a DVC
  super-project.

## Known limitations

Deliberate trade-offs for the array / tumour / demultiplexing use case; each is tracked for a
possible goal-2 revisit (measurements below are from the 211-donor cohort).

- **Ancestry assignment uses `pam` clustering, not `knn`.** We fixed WG1's positional
  `scores[,2:11]` bug, but the sibling Powell repo later replaced pam clustering with a
  supervised `knn` predictor — likely a better ancestry classifier
  ([#41](https://github.com/swarbricklab/imputation/issues/41)).
- **No provided-vs-inferred sex/ancestry gate.** The array front-end supplies APT's sex and no
  ancestry. Sex is kept and PLINK's checks are reported without removing an array, and the
  ancestry auto-`UPDATE` has nothing to catch
  ([#42](https://github.com/swarbricklab/imputation/issues/42)).
- **`post_maf` filters on Minimac's estimated MAF, not a cohort genotype recount.** It differs
  from a `+fill-tags` GT recount by ~0.036 on average; ~4.8% of kept variants have a cohort GT
  MAF < 0.05. For demultiplexing the cohort recount may be more appropriate
  ([#43](https://github.com/swarbricklab/imputation/issues/43)).
- **Measured records can carry missing genotypes.** Imputed autosomal records have no missing
  calls; measured records kept from the genotyping VCF (all of X and Y, which are not imputed —
  WG1 has no X/Y) keep their missing calls, and there is no complete-cases filter ([#44](https://github.com/swarbricklab/imputation/issues/44)).
- **Heterozygosity-outlier removal is off by default** (`het_remove_outliers: false`) — no
  het-based sample QC runs unless enabled, intended for tumour/LOH cohorts (see *Bug fixes*).
