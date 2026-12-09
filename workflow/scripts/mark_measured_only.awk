# Add provenance directly to each raw-only VCF record. Equal ordered alleles
# can describe distinct probes, each with its own ID, GT and native fields.
# Where the measured file writes FORMAT/GQ, each record also gets MGQ, the
# quality of the call in MGT, so one tag holds it on every measured record.
BEGIN { FS=OFS="\t" }
/^##FORMAT=<ID=GQ,/ { has_gq=1 }
/^##/ { print; next }
/^#CHROM/ {
    print "##INFO=<ID=MEASURED,Number=0,Type=Flag,Description=\"Exact allele present in the measured genotype VCF\">"
    print "##INFO=<ID=MEASURED_ONLY,Number=0,Type=Flag,Description=\"Measured by a probe and absent from the imputation model; GT is the measured call\">"
    print "##INFO=<ID=MEASURED_PROBE,Number=.,Type=String,Description=\"Producer probe IDs in MGT order\">"
    print "##FORMAT=<ID=MGT,Number=.,Type=String,Description=\"Original producer GT strings in MEASURED_PROBE order\">"
    if (has_gq) print "##FORMAT=<ID=MGQ,Number=.,Type=Integer,Description=\"Producer genotype quality (FORMAT/GQ) of each MGT call, in MEASURED_PROBE order\">"
    print; next
}
{
    nfmt=split($9,formats,":")
    gt=0; gq=0
    for (i=1;i<=nfmt;i++) {
        if (formats[i]=="GT") gt=i
        if (formats[i]=="GQ") gq=i
    }
    if (!gt) { print "Missing FORMAT/GT at " $1 ":" $2 >"/dev/stderr"; exit 1 }
    $8=($8=="." ? "" : $8 ";") "MEASURED;MEASURED_PROBE=" $3 ";MEASURED_ONLY"
    $9=$9 (has_gq ? ":MGT:MGQ" : ":MGT")
    for (i=10;i<=NF;i++) {
        count=split($i,values,":")
        while (count++<nfmt) $i=$i ":."
        $i=$i ":" values[gt]
        if (has_gq) $i=$i ":" (gq && values[gq]!="" ? values[gq] : ".")
    }
    print
}
