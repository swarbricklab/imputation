# Choosing records for a donor panel

`imputed_wide.hg38.vcf.gz` keeps every record and labels it, so that a panel
builder can choose what to use. One user will accept more disagreement with
sequencing to cover more of the sites that cells are read at, and another will
want precision. This page lists the fields worth filtering on and what each
cut-off kept and cost on one cohort. It is a menu and recommends no threshold.

## How the numbers were measured

- **Cohort.** 360 Axiom UK Biobank arrays in one imputation run. 274 arrays
  have whole-genome sequencing of the same donor's normal sample: 100 blood
  arrays and 174 tumour arrays.
- **Sites.** Chromosomes 20 to 22, biallelic SNPs, unless a row says
  genome-wide.
- **Wrong at sequenced variants.** The share of an array's genotypes that
  differ from the sequencing genotype, at sites where sequencing calls a
  variant in that donor.
- **Sites that cells are read at.** The share of the common SNP sites that
  138 pooled single-cell RNA captures of the same donors had reads at. Rarer
  sites were not counted there, so a share of zero means "not counted".
- **Arrays.** Blood arrays, unless a row says otherwise. Each rate is pooled,
  with the equal-weight mean over ancestry groups of two or more arrays in
  brackets where it was computed.

The rates describe this cohort, this array and this reference panel. Measure
again before carrying a number to another.

## The fields

| Field | Where | What it says |
|---|---|---|
| `TYPED` | INFO flag | A probe measured the alleles and the probe entered phasing. `GT` is the measured call, phased |
| `IMPUTED` | INFO flag | The model filled the record in. `GT`, `DS` and `GP` are the model's |
| `MEASURED`, `MEASURED_PROBE`, `MGT` | INFO flag, INFO, FORMAT | A probe measured exactly these alleles. `MGT` is that probe's own call for each array. With `IMPUTED` it means the probe was kept out of phasing |
| `MEASURED_ONLY` | INFO flag | The phasing reference has no such record. `GT` is the probe's call, and there is no `R2`, `DS` or `GP` |
| `OTV_RECALLED` | INFO flag | The genotyping module recovered the probe set by recalling an off-target-variant candidate. On a modeled record it is set only when every probe set that measures the alleles was recovered so; an ordinary probe set at the same alleles is used in its place |
| `R2`, `MAF` | INFO | Minimac's estimated accuracy and minor allele frequency over all arrays of the run |
| `GP`, `DS` | FORMAT | The model's genotype probabilities and dosage for one array |
| `EXON` | INFO | 1 when the record lies in the configured exon intervals |
| `AC_REF`, `AN_REF`, `AF_REF` | INFO | Allele counts of the delivered `GT` in the unrelated reference arrays |

## What each choice keeps and costs

| Records or genotypes kept | Sites that cells are read at (%) | Wrong at sequenced variants (%) |
|---|---|---|
| Typed records | 7.0 | 0.24 (0.25) |
| Imputed, `R2` 0.3 or more | 90.4 | 4.37 (4.64) |
| Imputed, `R2` 0.5 or more | 89.7 | 3.87 (4.10) |
| Imputed, `R2` 0.7 or more | 87.2 | 3.19 (3.39) |
| Imputed, `R2` above 0.8 | 81.7 | 2.64 (2.81) |
| Imputed, `R2` 0.9 or more | 59.7 | 1.65 (1.72) |
| Imputed, `R2` 0.95 or more | 31.0 | 0.87 (0.87) |
| Imputed, `R2` above 0.8, genotypes whose largest `GP` is 0.9 or more | 87 per cent of those genotypes | 0.90 |
| Imputed, `R2` above 0.8, genotypes whose largest `GP` is 0.99 or more | 31 per cent of those genotypes | 0.71 |
| Imputed, `R2` above 0.8, `MAF` 0.05 or more | 79.9 | 2.49 (2.67) |
| Imputed, `R2` above 0.8, `MAF` 0.01 to 0.05 | 1.7 | 6.15 |
| Imputed, `R2` above 0.8, inside exons | 5.7 | 2.57 |
| Imputed, `R2` above 0.8, outside exons | 75.9 | 2.64 |
| Typed, `MAF` under 0.01 | not counted | 0.51 |
| Measured only, genome-wide | not counted | 6.8, from about 1 to 14 by chromosome |
| `OTV_RECALLED`, genome-wide | not counted | about 20 |

Reading it:

- **Loosening `R2` below 0.8 adds few sites and much error.** From 0.8 down to
  0.3 the sites that cells are read at rise by 9 points and the error rises
  from 2.6 to 4.4 per cent. The band under 0.3 is wrong at 39 per cent of
  sequenced variants.
- **Tightening `R2` costs sites fast.** At 0.9 the error falls to 1.7 per cent
  and a quarter of the sites are gone. At 0.95 it is 0.9 per cent on under
  half of them.
- **`GP` is the cheaper way to precision.** It is a statement about one
  genotype, so it drops the doubtful genotypes of a record and keeps the
  rest. A largest `GP` of 0.9 or more, on records with `R2` above 0.8, cuts
  the error by two thirds and keeps 87 per cent of the genotypes.
- **`MAF` separates little.** Rare imputed records are worse at the same `R2`
  and hold almost none of the sites that cells are read at.
- **`EXON` does not separate accuracy.** Sites outside exons are as accurate at
  the same `R2`, and they are most of the sites that cells are read at.

## Records a probe measured that phasing did not use

A record with both `MEASURED` and `IMPUTED` carries two calls: the model's in
`GT` and the probe's in `MGT`. Which one to take depends on why the probe was
kept out of phasing. The reason is in `qc/phasing_site_selection.tsv.gz`, one
row per probe, with the allele counts the decision used. A probe whose alleles
are not single bases, such as one that measures an indel, has no row there: its
reason, `unsupported_alleles`, is in `qc/chr<N>.phasing_allele_match.tsv.gz`.

| Reason in the selection table | Which call is better | Measured genome-wide |
|---|---|---|
| `unobserved_allele`, the reference arrays show no ALT allele, and the probe calls a carrier in an array outside the reference set | The probe's (`MGT`) | In tumour arrays of donors with no reference array the probe is wrong at 3.0 per cent of sequenced variants and the model at 29.8 |
| `unobserved_allele`, and no array carries the allele by the probe | The model's (`GT`) | The probe sees none of the carriers that sequencing finds, and the model recovers over 90 per cent |
| `unobserved_allele`, the reference arrays show no REF allele | The model's (`GT`) | Sequencing confirms 99.3 per cent of the model's carrier calls and 77.3 per cent of the probe's |
| `otv_recalled` | Neither without care | The probe's calls are wrong at about one in five sequenced variants |

The exon view (`imputed_filtered.hg38.vcf.gz`) leaves these records out unless
the imputed call passes its floors.

## Tumour arrays

A tumour array reads higher in every row, because a tumour that has lost an
allele shows a homozygote where the donor is heterozygous. Typed records are
wrong at 1.27 per cent of sequenced variants, and imputed records at 3.48 per
cent at `R2` above 0.8. Inside a tumour's own allele-loss segments the error is
6.1 per cent, against 2.4 outside them, and blood arrays show no such
difference at the same segments. Where a donor has both, prefer the blood
array.

## Ancestry groups

`R2` is computed over all arrays of the run, and most of this cohort is of
European ancestry. At `R2` above 0.8 the error at sequenced variants is 2.6 per
cent pooled and 2.8 with groups weighted equally, and the one array of African
ancestry reads 11.8 per cent. For an array of a group that is small in the run,
`GP` describes the array's own genotype and `R2` does not. Ancestry-labelled R2
values computed from each group's reference arrays ranked errors worse than
`R2` in every group, so they are kept in the per-chromosome statistics tables
under `qc/minimac4/` and are not written to the VCF.
