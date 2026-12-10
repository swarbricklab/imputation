# Collect measured probe IDs and their original GT strings by ordered allele.
# Input is bcftools query CHROM POS ID REF ALT [GT], ordered by coordinate.
BEGIN { FS=OFS="\t" }
function flush(    i,j,k) {
    for (i=1; i<=n; i++) {
        k=keys[i]
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tMEASURED;MEASURED_PROBE=%s\tMGT", chrom,pos,ref[k],alt[k],probes[k]
        for (j=6; j<=width; j++) printf "\t%s",calls[k,j]
        printf "\n"
    }
    delete keys; delete ref; delete alt; delete probes; delete calls
    n=0
}
{
    if (NR>1 && ($1!=chrom || $2!=pos)) flush()
    chrom=$1; pos=$2; width=NF
    k=$4 SUBSEP $5
    if (!(k in probes)) {
        keys[++n]=k
        ref[k]=$4; alt[k]=$5; probes[k]=$3
        for (i=6;i<=NF;i++) calls[k,i]=$i
    } else {
        probes[k]=probes[k] "," $3
        for (i=6;i<=NF;i++) calls[k,i]=calls[k,i] "," $i
    }
}
END { flush() }
