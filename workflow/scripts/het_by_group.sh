#!/usr/bin/env bash
set -euo pipefail
vcf=$1 psam=$2 filter=$3 het=$4 failed=$5 passed=$6 ids=$7
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
awk -F '\t' 'BEGIN{OFS="\t"} NR==1{for(i=1;i<=NF;i++){name=$i;sub(/^#/,"",name);col[name]=i}next}
    {print $(col["IID"]), $(col["Provided_Ancestry"])}' "$psam" >"$tmp/population"
cut -f2 "$tmp/population" | LC_ALL=C sort -u >"$tmp/groups"
: >"$het"; : >"$failed"; : >"$passed"; : >"$ids"
while IFS= read -r group; do
    awk -F '\t' -v g="$group" '$2==g {print $1}' "$tmp/population" >"$tmp/keep"
    vcftools --vcf "$vcf" --keep "$tmp/keep" --het --out "$tmp/group"
    Rscript "$filter" "$tmp/group.het" "$tmp/fail" "$tmp/pass" "$tmp/ids"
    if [[ ! -s "$het" ]]; then head -n1 "$tmp/group.het" >"$het"; fi
    tail -n+2 "$tmp/group.het" >>"$het"
    cat "$tmp/fail" >>"$failed"
    cat "$tmp/pass" >>"$passed"
    cat "$tmp/ids" >>"$ids"
done <"$tmp/groups"
