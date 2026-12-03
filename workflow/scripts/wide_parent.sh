#!/usr/bin/env bash
# Keep the modeled record when the measured file contains its exact alleles.
set -euo pipefail
model=$1 raw=$2 raw_index=$3 expected=$4 regions=$5
chr2int=$6 int2chr=$7 exons=$8 exon_header=$9
shift 9
provenance=$1 output=$2 index=$3 identity=$4 threads=$5
# All cohort-sized temporary files are on the results filesystem.
tmp=$(mktemp -d "$(dirname "$output")/.imputation-wide.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT

bcftools query -l "$model" >"$tmp/order"
LC_ALL=C sort "$tmp/order" >"$tmp/modeled.sorted"
LC_ALL=C sort "$expected" >"$tmp/expected.sorted"
cmp "$tmp/modeled.sorted" "$tmp/expected.sorted"

# The integer-chromosome model already has an index. Move only the small
# measured file into that namespace for the exact-allele set difference.
bcftools view -S "$tmp/order" -r "$regions" "$raw##idx##$raw_index" -Ou |
    bcftools annotate --no-version --rename-chrs "$chr2int" -Ob -o "$tmp/raw.bcf"
bcftools index "$tmp/raw.bcf"
bcftools isec -c none -n=1 -w1 "$tmp/raw.bcf" "$model" -Ob -o "$tmp/raw_only.bcf"
bcftools index "$tmp/raw_only.bcf"
bcftools annotate --no-version --pair-logic exact -a "$tmp/raw.bcf" -m +MEASURED_ONLY \
    -Ob -o "$tmp/measured.bcf" "$tmp/raw_only.bcf"
bcftools index "$tmp/measured.bcf"

bcftools concat --no-version -a "$model" "$tmp/measured.bcf" -Ou |
    bcftools annotate --no-version -a "$exons" -h "$exon_header" -c CHROM,FROM,TO,INFO/EXON -Ou |
    bcftools annotate --no-version -x FORMAT/HDS --rename-chrs "$int2chr" \
        --threads "$threads" -Oz -o "$tmp/parent.vcf.gz"

# Reheader copies compressed VCF blocks. Only header lines enter awk.
bcftools view --no-version -h "$tmp/parent.vcf.gz" |
    awk -v hdr="$provenance" '/^##(reference=|phasing=|imputation_run_id=|bcftools_|filedate=|minimac4_Command=)/ {next}
        /^#CHROM/ {while ((getline h < hdr)>0) print h} {print}' >"$tmp/header"
bcftools reheader -h "$tmp/header" -o "$output" "$tmp/parent.vcf.gz"
bcftools index --threads "$threads" -o "$index" "$output"
hash=$(sha256sum "$output" | cut -d' ' -f1)
printf 'file_sha256\tn_bytes\tn_samples\tn_records\n%s\t%s\t%s\t%s\n' \
    "$hash" "$(stat -c %s "$output")" "$(wc -l <"$tmp/order")" "$(bcftools index -n "$output")" >"$identity"
