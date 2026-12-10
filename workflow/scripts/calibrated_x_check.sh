#!/usr/bin/env bash
# Compare non-PAR X homozygosity with an ancestry-matched 1000 Genomes panel.
set -euo pipefail
target=$1
reference=$2
mapping=$3
report=$4
markers=$5
threads=$6
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# PLINK's hg19 --split-x boundaries are inclusive in the PARs. Read the
# complementary non-PAR interval from both GRCh37 inputs. Allele-aware IDs
# let the reference and target use their own original marker names.
extract_x() {
    local source=$1 prefix=$2
    shift 2
    plink2 --pfile "$source" --threads "$threads" --chr X --from-bp 2699521 --to-bp 154931043 \
        --max-alleles 2 --snps-only just-acgt --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all \
        "$@" --make-bed --out "$prefix"
}
# The target PSAM contains the PCA assignment at this point. Report all
# surviving samples even if a target lacks a matching reference group.
awk -F '\t' 'BEGIN{OFS="\t"} NR==1{for(i=1;i<=NF;i++){c=$i;sub(/^#/,"",c);col[c]=i}next}
    {print ((col["FID"])?$(col["FID"]):0),$(col["IID"]),$(col["Provided_Ancestry"])}' "$target.psam" >"$tmp/targets"
awk -F '\t' 'BEGIN{OFS="\t"} NR==1{for(i=1;i<=NF;i++){c=$i;sub(/^#/,"",c);col[c]=i}next}
    $(col["SEX"])==2 && $(col["PAT"])==0 && $(col["MAT"])==0 {
        print ((col["FID"])?$(col["FID"]):0),$(col["IID"]),$(col["SuperPop"])}' "$reference.psam" >"$tmp/reference"
printf 'array_id\tancestry_group\tn_reference_arrays\tn_x_markers\tn_x_markers_called\tsex_plink_calibrated\tsex_plink_calibrated_f\tsex_check_status\n' >"$report"
printf 'ancestry_group\tvariant_id\tallele1\tallele2\tallele1_frequency\tn_observed_alleles\n' >"$tmp/markers"
touch "$tmp/results"
# By using the target variant positions to subset the reference, the group
# loops only read array-sized BED files.
awk '$1=="X" && $2>2699520 && $2<154931044 && $4~/^[ACGT]$/ && $5~/^[ACGT]$/ {print $2}' "$target.pvar" >"$tmp/positions"
if [[ -s "$tmp/positions" ]]; then
    extract_x "$target" "$tmp/target"
    awk 'BEGIN{OFS="\t"} {print "X",$4,$4,$2}' "$tmp/target.bim" >"$tmp/ranges"
    if ! extract_x "$reference" "$tmp/ref" --force-intersect --extract range "$tmp/ranges"; then
        grep -Eq 'No variants remaining|No variants in the current dataset' "$tmp/ref.log" || exit 1
    fi
fi

cut -f3 "$tmp/targets" | LC_ALL=C sort -u >"$tmp/groups"
while IFS= read -r group; do
    awk -F '\t' -v g="$group" '$3==g {print $1,$2}' "$tmp/targets" >"$tmp/t.keep"
    awk -F '\t' -v g="$group" '$3==g {print $1,$2}' "$tmp/reference" >"$tmp/r.keep"
    nref=$(wc -l <"$tmp/r.keep")
    status=no_common_markers
    if [[ "$nref" -lt 2 ]]; then
        status=no_reference_population
    elif [[ -s "$tmp/ref.bim" ]]; then
        awk 'NR==FNR {p[$2];next} $2 in p {print $2}' "$tmp/target.bim" "$tmp/ref.bim" >"$tmp/common"
        if [[ -s "$tmp/common" ]]; then
            plink --bfile "$tmp/ref" --keep "$tmp/r.keep" --extract "$tmp/common" --freq --out "$tmp/freq"
            awk 'NR>1 && $5!="NA" && $5>0 && $5<1 && $6>0 {print $2}' "$tmp/freq.frq" >"$tmp/poly"
            if [[ -s "$tmp/poly" ]]; then
                plink --bfile "$tmp/ref" --keep "$tmp/r.keep" --extract "$tmp/poly" --indep-pairwise 50 5 0.2 --out "$tmp/pruned"
                if [[ -s "$tmp/pruned.prune.in" ]]; then
                    plink --bfile "$tmp/target" --keep "$tmp/t.keep" --extract "$tmp/pruned.prune.in" \
                        --read-freq "$tmp/freq.frq" --check-sex --missing --out "$tmp/check"
                    awk -v g="$group" 'BEGIN{OFS="\t"} NR==FNR{p[$1];next} $2 in p{print g,$2,$3,$4,$5,$6}' \
                        "$tmp/pruned.prune.in" "$tmp/freq.frq" >>"$tmp/markers"
                    awk -v g="$group" -v nr="$nref" -v nm="$(wc -l <"$tmp/pruned.prune.in")" 'BEGIN{OFS="\t"}
                        NR==FNR{if(FNR>1)called[$2]=$5-$4;next} FNR>1{
                            status=($6=="nan" || $6=="-nan" || $6=="NA" || called[$2]==0)?"unavailable":($4==0?"undetermined":"checked");
                            print $2,g,nr,nm,called[$2],(status=="checked"?($4==1?"Male":"Female"):""),(status=="unavailable"?"":$6),status
                        }' "$tmp/check.imiss" "$tmp/check.sexcheck" >>"$tmp/results"
                    continue
                fi
            fi
        fi
    fi
    awk -v g="$group" -v n="$nref" -v status="$status" 'BEGIN{OFS="\t"} {print $2,g,n,0,0,"","",status}' "$tmp/t.keep" >>"$tmp/results"
done <"$tmp/groups"
awk -F '\t' 'BEGIN{OFS="\t"} NR==FNR {name[$2]=$1;next} !($1 in name){exit 1} {$1=name[$1];print}' "$mapping" "$tmp/results" | LC_ALL=C sort -t $'\t' -k1,1 >>"$report"
gzip -nc "$tmp/markers" >"$markers"
