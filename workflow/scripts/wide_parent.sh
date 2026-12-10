#!/usr/bin/env bash
# Keep the modeled record when the measured file contains its exact alleles.
set -euo pipefail
model=$1 raw=$2 raw_index=$3 expected=$4 regions=$5
chr2int=$6 int2chr=$7 exons=$8 exon_header=$9
shift 9
provenance=$1 output=$2 index=$3 identity=$4 threads=$5
# Each stage of the concat/annotate/annotate pipe has a calling thread.
# On smaller allocations these stages share the available cores.
compression_workers=$((threads > 3 ? threads - 3 : 0))
index_workers=$((threads - 1))
# All cohort-sized temporary files are on the results filesystem.
tmp=$(mktemp -d "$(dirname "$output")/.imputation-wide.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT

bcftools query -l "$model" >"$tmp/order"
LC_ALL=C sort "$tmp/order" >"$tmp/modeled.sorted"
awk -F '\t' 'NR>1 && $4=="true" {print $1}' "$expected" | LC_ALL=C sort >"$tmp/expected.sorted"
cmp "$tmp/modeled.sorted" "$tmp/expected.sorted"

# The integer-chromosome model already has an index. Move only the small
# measured file into that namespace for the exact-allele set difference.
bcftools view -S "$tmp/order" -r "$regions" "$raw##idx##$raw_index" -Ou |
    bcftools annotate --no-version --rename-chrs "$chr2int" -Ob -o "$tmp/raw.bcf"
bcftools index "$tmp/raw.bcf"
bcftools view --no-version -h "$tmp/raw.bcf" >"$tmp/raw.header"
# Genotyping flags probe sets it recovered by OTV recall. Measured-only records
# keep the flag with their native INFO; a modeled record gets it when every one
# of its matching probes carries it, and otherwise lists only the unflagged
# probes. Without the flag nothing changes.
columns=INFO/MEASURED,INFO/MEASURED_PROBE,FORMAT/MGT
otv=0 otv_field=
if grep -q '^##INFO=<ID=OTV_RECALLED,' "$tmp/raw.header"; then
    otv=1 otv_field='\t%INFO/OTV_RECALLED'
    columns=$columns,INFO/OTV_RECALLED
fi
# Genotyping writes each call's quality as FORMAT/GQ. Where it does, the
# quality travels with the call in MGT as MGQ, one value per probe. A measured
# file without GQ gives the file this script wrote before the tag existed.
gq=0 sample_field='%GT'
if grep -q '^##FORMAT=<ID=GQ,' "$tmp/raw.header"; then
    gq=1 sample_field='%GT:%GQ'
    columns=$columns,FORMAT/MGQ
fi
# This small annotation contains all raw measurements per exact ordered
# allele, including multiple probes, discordant GTs, and missing GTs.
{
    awk -v gq="$gq" '/^##fileformat=|^##contig=|^##INFO=<ID=OTV_RECALLED,/{print}
            /^#CHROM/ {
                print "##INFO=<ID=MEASURED,Number=0,Type=Flag,Description=\"Exact allele present in the measured genotype VCF\">"
                print "##INFO=<ID=MEASURED_PROBE,Number=.,Type=String,Description=\"Producer probe IDs in MGT order\">"
                print "##FORMAT=<ID=MGT,Number=.,Type=String,Description=\"Original producer GT strings in MEASURED_PROBE order\">"
                if (gq) print "##FORMAT=<ID=MGQ,Number=.,Type=Integer,Description=\"Producer genotype quality (FORMAT/GQ) of each MGT call, in MEASURED_PROBE order\">"
                print
            }' "$tmp/raw.header"
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT'"$otv_field"'[\t'"$sample_field"']\n' "$tmp/raw.bcf" |
        awk -v otv="$otv" -v gq="$gq" -f "$(dirname "$0")/measured_genotypes.awk"
} | bcftools view --no-version -Ob -o "$tmp/measured_annotation.bcf"
bcftools index "$tmp/measured_annotation.bcf"

# Both set operations compare exact alleles at measured positions, so they read
# only the model's records at those positions, cut out by index.
bcftools query -f '%CHROM\t%POS\t%END\n' "$tmp/raw.bcf" | uniq >"$tmp/raw.regions"
bcftools view --no-version -R "$tmp/raw.regions" "$model" -Ob -o "$tmp/model.bcf"
bcftools index "$tmp/model.bcf"

# The raw-only stream can contain multiple probes with the same alleles.
# Each row retains its native fields and gets its own measured provenance.
bcftools isec -c none -n=1 -w1 "$tmp/raw.bcf" "$tmp/model.bcf" -Ov |
    awk -f "$(dirname "$0")/mark_measured_only.awk" |
    bcftools view --no-version -Ob -o "$tmp/measured.bcf"
bcftools index "$tmp/measured.bcf"

# Annotate the small modeled/measured intersection. Its GT, GP and DS
# remain modeled, including where the raw call was missing.
bcftools isec -c none -n=2 -w2 "$tmp/measured_annotation.bcf" "$tmp/model.bcf" -Ob -o "$tmp/intersection.bcf"
bcftools index "$tmp/intersection.bcf"
bcftools annotate --no-version --pair-logic exact -a "$tmp/measured_annotation.bcf" \
    -c "$columns" -Ob -o "$tmp/overlap.bcf" "$tmp/intersection.bcf"
bcftools index "$tmp/overlap.bcf"
# For repeated exact records across inputs, retain the annotated overlap
# placed before the original model. All other modeled alleles pass through.
bcftools concat --no-version -a -d exact "$tmp/overlap.bcf" "$model" "$tmp/measured.bcf" -Ou |
    bcftools annotate --no-version -a "$exons" -h "$exon_header" -c CHROM,FROM,TO,INFO/EXON -Ou |
    bcftools annotate --no-version -x FORMAT/HDS --rename-chrs "$int2chr" \
        --threads "$compression_workers" -Oz -o "$tmp/parent.vcf.gz"

# Reheader copies compressed VCF blocks. Only header lines enter awk.
bcftools view --no-version -h "$tmp/parent.vcf.gz" |
    awk -v hdr="$provenance" '/^##(reference=|phasing=|imputation_run_id=|bcftools_|filedate=|minimac4_Command=)/ {next}
        /^#CHROM/ {while ((getline h < hdr)>0) print h} {print}' >"$tmp/header"
bcftools reheader -h "$tmp/header" -o "$output" "$tmp/parent.vcf.gz"
bcftools index --threads "$index_workers" -o "$index" "$output"
hash=$(sha256sum "$output" | cut -d' ' -f1)
printf 'file_sha256\tn_bytes\tn_samples\tn_records\n%s\t%s\t%s\t%s\n' \
    "$hash" "$(stat -c %s "$output")" "$(wc -l <"$tmp/order")" "$(bcftools index -n "$output")" >"$identity"
