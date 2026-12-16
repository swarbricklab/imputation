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
  genome-wide. Rows marked "exon view" count the 69,798 typed records of
  `imputed_filtered.hg38.vcf.gz` over the whole genome.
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
| `TYPED` | INFO flag | A probe measured the alleles and the probe entered phasing. `GT`, `DS` and `GP` are Minimac's call at a site it was given. They equal the probe's call in `MGT` for all but about 0.15 per cent of genotypes. Where the probe made no call (`MGT` is `./.`), the genotype was filled in by phasing |
| `IMPUTED` | INFO flag | The model filled the record in. `GT`, `DS` and `GP` are the model's |
| `MEASURED`, `MEASURED_PROBE`, `MGT` | INFO flag, INFO, FORMAT | A probe measured exactly these alleles. `MGT` is that probe's own call for each array. With `IMPUTED` it means the probe was kept out of phasing |
| `MGQ` | FORMAT | The quality of the probe's call in `MGT`: the genotyping module's `GQ`, the Phred scale of its caller's confidence, capped at 50. A larger value is a surer call. One value per probe set, in `MEASURED_PROBE` order, and missing where the probe made no call. The tag is there when the genotyping run writes `GQ`. A measured-only record carries the same value as `GQ`, the quality of its `GT` |
| `MEASURED_ONLY` | INFO flag | The phasing reference has no such record. `GT` is the probe's call, and there is no `R2`, `DS` or `GP` |
| `OTV_RECALLED` | INFO flag | The genotyping module recovered the probe set by recalling an off-target-variant candidate. On a modeled record it is set only when every probe set that measures the alleles was recovered so; an ordinary probe set at the same alleles is used in its place |
| `MULTIALLELIC` | INFO flag | The array tests more than one alternate allele at the position, each with its own probe set, and this record's probe set measures one of them. A donor who carries another one is not called correctly at the record. The genotyping module sets the flag ([genotyping #71](https://github.com/swarbricklab/genotyping/pull/71)). An imputed record that no probe measures never has it. The tag is in the header only when the genotyping VCF has it |
| `R2`, `MAF` | INFO | Minimac's estimated accuracy and minor allele frequency over all arrays of the run |
| `ER2` | INFO | Typed records only. Minimac's leave-one-out estimate: how well the model predicts the probe's calls when the probe is hidden |
| `GP`, `DS` | FORMAT | The model's genotype probabilities and dosage for one array |
| `EXON` | INFO | 1 when the record lies in the configured exon intervals |
| `AC_REF`, `AN_REF`, `AF_REF` | INFO | Allele counts of the delivered `GT` in the unrelated reference arrays |
| `NH_<group>`, `AF_HDS_<group>` | INFO | For the unrelated reference arrays of one ancestry group: the number of haplotype dosages that could be read, and their mean, which is the group's ALT frequency by dosage. The header line of each tag gives the number of arrays |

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
| Typed, `ER2` 0.9 or more (exon view) | not counted | 0.11 (0.12) |
| Typed, `ER2` 0.8 to 0.9 (exon view) | not counted | 0.39 (0.42) |
| Typed, `ER2` 0.5 to 0.8 (exon view) | not counted | 0.70 (0.72) |
| Typed, `ER2` under 0.5 (exon view) | not counted | 2.07 (1.89) |
| Typed, the probe's call in `MGT` in place of `GT` (exon view) | not counted | 0.16 |
| Typed, genotypes with no probe call, filled in by phasing (exon view) | not counted | 8.5 |
| Typed, `MULTIALLELIC` (exon view, 92 records) | not counted | 1.69 |
| A probe's call, genome-wide | not counted | 0.32 (0.36) |
| A probe's call with `MGQ` 20 or more, genome-wide | 99.2 per cent of those calls | 0.26 (0.28) |
| A probe's call with `MGQ` 30 or more, genome-wide | 97.2 per cent of those calls | 0.23 (0.24) |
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
  the error by two thirds and keeps 87 per cent of the genotypes. `GP` is the
  model's at a typed record too, so it does not show that a probe made the
  call (see the next section).
- **`MAF` separates little.** Rare imputed records are worse at the same `R2`
  and hold almost none of the sites that cells are read at.
- **`MULTIALLELIC` marks records that cannot show every donor's base.** 38 of
  the 43 wrong genotypes in that row are donors who carry a base the record
  does not name, 37 of them at one SNP, chr5:134601688. The probe set there
  tests G and C, and these donors carry a T. The probe calls a C in 36 of the
  37 (`MGT`). The model's `GT` keeps that C in 8 and is 0/0 in the rest, which
  means "no C", not G/G. The imputed G>T record beside it is right in 35. `ER2`
  shows the fault too (0.002). Away from such donors these records are as
  accurate as the other typed ones (0.20 against 0.28 per cent).
- **`EXON` does not separate accuracy.** Sites outside exons are as accurate at
  the same `R2`, and they are most of the sites that cells are read at.

## Typed records: the model's call, the probe's call and filled genotypes

At a typed record `GT`, `DS` and `GP` are Minimac's, and the probe's own call
is in `MGT`. On the exon view of the cohort:

- **The two calls differ at 0.15 per cent of the genotypes that have a probe
  call** (0.11 to 0.21 by ancestry group). Where they differ, sequencing
  agrees with the model at 53 per cent and with the probe at 44 per cent of
  the genotypes scored in blood arrays (61 and 37 per cent in tumour arrays).
  Neither call is the safer one to take, and over all typed genotypes the
  probe's call is wrong a little less often (0.16 against 0.23 per cent of
  sequenced variants).
- **`ER2` ranks typed records.** The error rises as `ER2` falls, for `GT`
  (0.11 to 2.07 per cent) more than for the probe's call (0.10 to 0.91).
  Typed records with `ER2` under 0.5 are still no worse than the imputed
  records with `R2` above 0.8 (2.07 against 2.64 per cent).
- **A no-call in `MGT` marks a genotype that phasing filled in.** Where the
  probe made no call, `MGT` is the string `./.` (one entry per probe set when
  several measure the alleles) and `GT` holds a call all the same: 0.63 per
  cent of typed genotypes, about 220 for a typical array. Such a genotype is wrong at 3.8
  per cent of the genotypes scored in blood arrays and 16.6 per cent in
  tumour arrays (8.5 and 25.8 per cent where sequencing calls a variant). A
  `GP` value of 1 does not make it a measurement: those genotypes are still
  wrong at 1.1 and 10.3 per cent. To keep measured genotypes only, set `GT`
  to missing where `MGT` holds no called allele:

  ```bash
  bcftools +setGT in.vcf.gz -- -t q -n . -i 'TYPED=1 & FMT/MGT!~"[01]"'
  ```

  `DS` and `GP` keep the model's values. The VCF missing value is not the
  test: `MGT` is `.` only where no probe measured the alleles, so
  `FMT/MGT="."` selects no typed genotype.

## The quality of a probe's call

`MGQ` is the quality the genotyping module's caller gave the call in `MGT`. It
describes `GT` where `GT` is the probe's call or follows it: at typed records
and at measured-only records. At a record with both `MEASURED` and `IMPUTED`,
`GT` is the model's.

Measured genome-wide on the probe's own call, at sites where sequencing calls
a variant in the donor:

| Floor on `MGQ` | Blood arrays: calls kept (%) | Blood arrays: wrong at sequenced variants (%) | Tumour arrays: calls kept (%) | Tumour arrays: wrong at sequenced variants (%) |
|---|---|---|---|---|
| none | 100 | 0.32 (0.36) | 100 | 1.23 (1.12) |
| 20 | 99.2 | 0.26 (0.28) | 97.8 | 0.83 (0.82) |
| 30 | 97.2 | 0.23 (0.24) | 93.8 | 0.58 (0.62) |
| 40 | 87.2 | 0.21 (0.22) | 81.3 | 0.40 (0.45) |

Reading it:

- **A low floor removes the least sure calls for little.** The calls under 20
  are 0.8 per cent of a blood array's calls and 2.2 per cent of a tumour
  array's, and they are wrong at 8.0 and 18.5 per cent.
- **A tumour array gains most.** A floor of 30 halves its error for 6 per
  cent of its calls.
- **The top value is not the safest.** `MGQ` ranks the calls of a probe set
  whose clusters are apart. A probe set that puts every array in one cluster
  makes each call with full confidence: at 50, 92 per cent of the blood
  arrays' wrong calls came from probe sets the genotyping module classes
  `MonoHighResolution`, which made 1.2 per cent of those calls. The class is
  in that module's `qc/snpolisher/Ps.performance.txt.gz`, by the probe set id
  in `MEASURED_PROBE`.

To set `GT` to missing where the probe's call is under a floor:

```bash
bcftools +setGT in.vcf.gz -- -t q -n . -i 'IMPUTED=0 & FMT/MGQ<20'
```

`IMPUTED=0` leaves the model's call alone at a record whose probe stayed out
of phasing. Where several probe sets measure the alleles, one value under the
floor sets the genotype missing. `DS` and `GP` keep the model's values.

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

## chrX, chrY and chrM

No model covers these chromosomes, so every record on them is a probe's own
call (`MEASURED_ONLY`), with no `R2`, `DS` or `GP`. The wide file holds all
three. The exon view holds chrX only.

- **A male's calls are haploid.** On chrX outside the regions it shares with
  chrY, on chrY and on chrM, a genotype is one allele (`0` or `1`), from the
  sex the genotyping module's caller computed. A female's chrY call is
  missing.
- **A recalled probe set can be in the exon view on chrX.** On the autosomes
  a recalled probe set reaches the view only through the model's call. Its
  flag is `OTV_RECALLED`.

What to do with these records depends on the use:

| Use | What to do | Why |
|---|---|---|
| An identity panel for demultiplexing | Leave the three chromosomes out: `bcftools view -t ^chrX,chrY,chrM` | souporcell reads two alleles from every known genotype and stops at a haploid call. On chrX a cell with one active X shows one allele of a heterozygous site, so the donor looks homozygous there |
| A check of a donor's sex | chrX records outside the shared regions | A haploid call marks an array the caller found male, and heterozygous calls mark two copies |
| Demultiplexing on mitochondrial variants | The chrM records of the wide file | One allele per array, the predominant one |
| Any use where a recalled probe set's error matters | `bcftools view -e 'OTV_RECALLED=1'` | About one of its calls in five is wrong at sequenced variants |

The `OTV_RECALLED` tag is in the header only when the genotyping run recovered a
probe set, and bcftools stops on this expression in a file without it.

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
