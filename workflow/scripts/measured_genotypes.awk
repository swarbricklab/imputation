# Collect measured probe IDs and their original GT strings by ordered allele.
# Input is bcftools query CHROM POS ID REF ALT [GT], ordered by coordinate.
# With -v otv=1 a sixth column holds INFO/OTV_RECALLED ("1" when set). A
# flagged probe is listed only at an allele no unflagged probe measures, and
# the allele is flagged only then, when every one of its probes is.
BEGIN { FS=OFS="\t"; first=(otv ? 7 : 6) }
function flush(    i,j,k,s) {
    for (i=1; i<=n; i++) {
        k=keys[i]
        s=((k,0) in probes) ? 0 : 1
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tMEASURED;MEASURED_PROBE=%s%s\tMGT", chrom,pos,ref[k],alt[k],probes[k,s],(s ? ";OTV_RECALLED" : "")
        for (j=first; j<=width; j++) printf "\t%s",calls[k,s,j]
        printf "\n"
    }
    delete keys; delete ref; delete alt; delete probes; delete calls
    n=0
}
{
    if (NR>1 && ($1!=chrom || $2!=pos)) flush()
    chrom=$1; pos=$2; width=NF
    k=$4 SUBSEP $5
    s=(otv && $6=="1") ? 1 : 0
    if (!(k in ref)) {
        keys[++n]=k
        ref[k]=$4; alt[k]=$5
    }
    if (!((k,s) in probes)) {
        probes[k,s]=$3
        for (i=first;i<=NF;i++) calls[k,s,i]=$i
    } else {
        probes[k,s]=probes[k,s] "," $3
        for (i=first;i<=NF;i++) calls[k,s,i]=calls[k,s,i] "," $i
    }
}
END { flush() }
