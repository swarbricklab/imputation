#!/usr/bin/env bash
# Keep the modeled record when the measured file contains its exact alleles.
set -euo pipefail
id_map=$1 raw=$2 raw_index=$3 expected=$4 regions=$5
chr2int=$6 int2chr=$7 exons=$8 exon_header=$9
shift 9
provenance=$1 output=$2 index=$3 identity=$4 threads=$5
shift 5
# The model: one annotated Minimac file per chromosome, in the order they are joined.
models=("$@")
# Each contig's steps run in turn, three contigs for every four threads at once,
# since a contig keeps about 1.3 CPUs busy.
at_once=$((threads > 1 ? threads * 3 / 4 : 1))
compression_workers=1
index_workers=$((threads - 1))
# All cohort-sized temporary files are on the results filesystem.
tmp=$(mktemp -d "$(dirname "$output")/.imputation-wide.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT

# The model's header as one merged file of the chromosomes would carry it: concat
# merges their headers, and the samples take back their names in deps.id_map.
for i in "${!models[@]}"; do
    bcftools view --no-version -h -Oz -o "$tmp/model_header.$i.vcf.gz" "${models[$i]}"
    echo "$tmp/model_header.$i.vcf.gz" >>"$tmp/model_headers"
done
bcftools concat --no-version -f "$tmp/model_headers" -Oz -o "$tmp/model_header.vcf.gz"
awk -F '\t' '{print $2 "\t" $1}' "$id_map" |
    bcftools reheader -s - -o "$tmp/no_model.vcf.gz" "$tmp/model_header.vcf.gz"
bcftools index "$tmp/no_model.vcf.gz"
bcftools view --no-version -h "$tmp/no_model.vcf.gz" >"$tmp/model.header"
# Each file's chromosome is that of its first record.
: >"$tmp/model.files"
for file in "${models[@]}"; do
    contig=$(bcftools head -h 0 -n 1 "$file" | cut -f1)
    [ -z "$contig" ] || printf '%s\t%s\n' "$contig" "$file" >>"$tmp/model.files"
done
bcftools query -l "$tmp/no_model.vcf.gz" >"$tmp/order"
LC_ALL=C sort "$tmp/order" >"$tmp/modeled.sorted"
awk -F '\t' 'NR>1 && $4=="true" {print $1}' "$expected" | LC_ALL=C sort >"$tmp/expected.sorted"
cmp "$tmp/modeled.sorted" "$tmp/expected.sorted"

# The model is on integer chromosome names. Move only the small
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
otv=0 flag_fields=
if grep -q '^##INFO=<ID=OTV_RECALLED,' "$tmp/raw.header"; then
    otv=1 flag_fields='\t%INFO/OTV_RECALLED'
    columns=$columns,INFO/OTV_RECALLED
fi
# Genotyping also flags the probe sets at positions where the array tests more
# than one alternate allele. A modeled record one of them measures gets the flag.
multi=0
if grep -q '^##INFO=<ID=MULTIALLELIC,' "$tmp/raw.header"; then
    multi=1 flag_fields+='\t%INFO/MULTIALLELIC'
    columns=$columns,INFO/MULTIALLELIC
fi
# Genotyping writes each call's quality as FORMAT/GQ. Where it does, the
# quality travels with the call in MGT as MGQ, one value per probe. A measured
# file without GQ gives the file this script wrote before the tag existed.
gq=0 sample_field='%GT'
if grep -q '^##FORMAT=<ID=GQ,' "$tmp/raw.header"; then
    gq=1 sample_field='%GT:%GQ'
    columns=$columns,FORMAT/MGQ
fi
# Contigs share no records, so the steps below run once per contig, and the
# pieces are joined in the order one pipe would write them: concat -a reads the
# contigs as its inputs list them, in turn (a BCF in its header, a VCF in its index).
contig_ids() { bcftools view -h "$1" | sed -n 's/^##contig=<ID=\([^,>]*\).*/\1/p'; }
cut -f1 "$tmp/model.files" >"$tmp/model.contigs"
bcftools index -s "$tmp/raw.bcf" | cut -f1 | cat "$tmp/model.contigs" - >"$tmp/with_records"
{ contig_ids "$tmp/no_model.vcf.gz"; cat "$tmp/model.contigs"; contig_ids "$tmp/raw.bcf"; } |
    awk 'NR==FNR {keep[$1]; next} $1 in keep && !seen[$1]++' "$tmp/with_records" - >"$tmp/contigs"
wide_piece() {
    local contig=$1 d=$2 model file
    mkdir "$d"
    # The contig's model under the merged header. A reheader copies the compressed
    # records, so the index is made on the copy.
    file=$(awk -F '\t' -v c="$contig" '$1==c {print $2}' "$tmp/model.files")
    if [ -n "$file" ]; then
        model=$d/model.vcf.gz
        bcftools reheader -h "$tmp/model.header" -o "$model" "$file"
        bcftools index "$model"
    else
        model=$tmp/no_model.vcf.gz
    fi
    bcftools view --no-version -r "$contig" "$tmp/raw.bcf" -Ob -o "$d/raw.bcf"
    bcftools index "$d/raw.bcf"
    # This small annotation contains all raw measurements per exact ordered
    # allele, including multiple probes, discordant GTs, and missing GTs.
    {
        awk -v gq="$gq" '/^##fileformat=|^##contig=|^##INFO=<ID=(OTV_RECALLED|MULTIALLELIC),/{print}
                /^#CHROM/ {
                    print "##INFO=<ID=MEASURED,Number=0,Type=Flag,Description=\"Exact allele present in the measured genotype VCF\">"
                    print "##INFO=<ID=MEASURED_PROBE,Number=.,Type=String,Description=\"Producer probe IDs in MGT order\">"
                    print "##FORMAT=<ID=MGT,Number=.,Type=String,Description=\"Original producer GT strings in MEASURED_PROBE order\">"
                    if (gq) print "##FORMAT=<ID=MGQ,Number=.,Type=Integer,Description=\"Producer genotype quality (FORMAT/GQ) of each MGT call, in MEASURED_PROBE order\">"
                    print
                }' "$tmp/raw.header"
        bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT'"$flag_fields"'[\t'"$sample_field"']\n' "$d/raw.bcf" |
            awk -v otv="$otv" -v multi="$multi" -v gq="$gq" -f "$(dirname "$0")/measured_genotypes.awk"
    } | bcftools view --no-version -Ob -o "$d/measured_annotation.bcf"
    bcftools index "$d/measured_annotation.bcf"

    # Both set operations compare exact alleles at measured positions, so they read
    # only the model's records at those positions, cut out by index.
    bcftools query -f '%CHROM\t%POS\t%END\n' "$d/raw.bcf" | uniq >"$d/raw.regions"
    # view -R stops on an empty regions file: a contig no probe measures takes
    # the model's header alone.
    if [ -s "$d/raw.regions" ]; then
        bcftools view --no-version -R "$d/raw.regions" "$model" -Ob -o "$d/model.bcf"
    else
        bcftools view --no-version -h "$model" -Ob -o "$d/model.bcf"
    fi
    bcftools index "$d/model.bcf"

    # The raw-only stream can contain multiple probes with the same alleles.
    # Each row retains its native fields and gets its own measured provenance.
    bcftools isec -c none -n=1 -w1 "$d/raw.bcf" "$d/model.bcf" -Ov |
        awk -f "$(dirname "$0")/mark_measured_only.awk" |
        bcftools view --no-version -Ob -o "$d/measured.bcf"
    bcftools index "$d/measured.bcf"

    # Annotate the small modeled/measured intersection. Its GT, GP and DS
    # remain modeled, including where the raw call was missing.
    bcftools isec -c none -n=2 -w2 "$d/measured_annotation.bcf" "$d/model.bcf" -Ob -o "$d/intersection.bcf"
    bcftools index "$d/intersection.bcf"
    bcftools annotate --no-version --pair-logic exact -a "$d/measured_annotation.bcf" \
        -c "$columns" -Ob -o "$d/overlap.bcf" "$d/intersection.bcf"
    bcftools index "$d/overlap.bcf"
    # For repeated exact records across inputs, retain the annotated overlap
    # placed before the original model. All other modeled alleles pass through.
    bcftools concat --no-version -a -d exact -r "$contig" "$d/overlap.bcf" "$model" "$d/measured.bcf" -Ou |
        bcftools annotate --no-version -a "$exons" -h "$exon_header" -c CHROM,FROM,TO,INFO/EXON -Ou |
        bcftools annotate --no-version --rename-chrs "$int2chr" \
            --threads "$compression_workers" -Oz -o "$d/piece.vcf.gz"
}
echo "$tmp/head.vcf.gz" >"$tmp/pieces"
pids=()
while read -r contig; do
    while [ "$(jobs -pr | wc -l)" -ge "$at_once" ]; do sleep 1; done
    wide_piece "$contig" "$tmp/${#pids[@]}" &
    echo "$tmp/${#pids[@]}/piece.vcf.gz" >>"$tmp/pieces"
    pids+=($!)
done <"$tmp/contigs"
# A failed contig fails the job once every contig has stopped, so that no
# contig still writes to the temporary folder when it is removed.
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
[ "$failed" = 0 ]
# With the header alone in the first file, --naive copies each piece's records
# block for block, so the blocks do not follow the length of the header lines the
# reheader below drops, some of which name temporary folders.
bcftools view --no-version -h "$tmp/0/piece.vcf.gz" -Oz -o "$tmp/head.vcf.gz"
bcftools concat --naive -f "$tmp/pieces" -o "$tmp/parent.vcf.gz"

# Reheader copies compressed VCF blocks. Only header lines enter awk.
bcftools view --no-version -h "$tmp/parent.vcf.gz" |
    awk -v hdr="$provenance" '/^##(reference=|phasing=|imputation_run_id=|bcftools_|filedate=|minimac4_Command=)/ {next}
        /^#CHROM/ {while ((getline h < hdr)>0) print h} {print}' >"$tmp/header"
bcftools reheader -h "$tmp/header" -o "$output" "$tmp/parent.vcf.gz"
bcftools index --threads "$index_workers" -o "$index" "$output"
hash=$(sha256sum "$output" | cut -d' ' -f1)
printf 'file_sha256\tn_bytes\tn_samples\tn_records\n%s\t%s\t%s\t%s\n' \
    "$hash" "$(stat -c %s "$output")" "$(wc -l <"$tmp/order")" "$(bcftools index -n "$output")" >"$identity"
