# Collect measured probe IDs and their original GT strings by ordered allele.
# Input is bcftools query CHROM POS ID REF ALT [GT], ordered by coordinate.
# With -v otv=1 a sixth column holds INFO/OTV_RECALLED ("1" when set). A
# flagged probe is listed only at an allele no unflagged probe measures, and
# the allele is flagged only then, when every one of its probes is.
# With -v multi=1 the next column holds INFO/MULTIALLELIC, and the allele is
# flagged when one of its probes is.
# With -v gq=1 each sample column is GT:GQ, and the qualities are written
# beside the calls as MGQ, in the same probe order.
BEGIN { FS=OFS="\t"; first=6+otv+multi; format=(gq ? "MGT:MGQ" : "MGT") }
function flush(    i,j,k,s) {
    for (i=1; i<=n; i++) {
        k=keys[i]
        s=((k,0) in probes) ? 0 : 1
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tMEASURED;MEASURED_PROBE=%s%s\t%s", chrom,pos,ref[k],alt[k],probes[k,s],(s ? ";OTV_RECALLED" : "") (k in many ? ";MULTIALLELIC" : ""),format
        for (j=first; j<=width; j++) printf "\t%s%s",calls[k,s,j],(gq ? ":" quals[k,s,j] : "")
        printf "\n"
    }
    delete keys; delete ref; delete alt; delete probes; delete calls; delete quals; delete many
    n=0
}
{
    if (NR>1 && ($1!=chrom || $2!=pos)) flush()
    chrom=$1; pos=$2; width=NF
    k=$4 SUBSEP $5
    s=(otv && $6=="1") ? 1 : 0
    if (multi && $(6+otv)=="1") many[k]=1
    if (!(k in ref)) {
        keys[++n]=k
        ref[k]=$4; alt[k]=$5
    }
    more=((k,s) in probes)
    probes[k,s]=(more ? probes[k,s] "," : "") $3
    for (i=first;i<=NF;i++) {
        call=$i
        if (gq) {
            cut=index($i,":")
            call=substr($i,1,cut-1)
            quals[k,s,i]=(more ? quals[k,s,i] "," : "") substr($i,cut+1)
        }
        calls[k,s,i]=(more ? calls[k,s,i] "," : "") call
    }
}
END { flush() }
