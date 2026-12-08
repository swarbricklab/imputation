# Add provenance directly to each raw-only VCF record. Equal ordered alleles
# can describe distinct probes, each with its own ID, GT and native fields.
BEGIN { FS=OFS="\t" }
/^##/ { print; next }
/^#CHROM/ {
    print "##INFO=<ID=MEASURED,Number=0,Type=Flag,Description=\"Exact allele present in the measured genotype VCF\">"
    print "##INFO=<ID=MEASURED_ONLY,Number=0,Type=Flag,Description=\"Measured by a probe and absent from the imputation model; GT is the measured call\">"
    print "##INFO=<ID=MEASURED_PROBE,Number=.,Type=String,Description=\"Producer probe IDs in MGT order\">"
    print "##FORMAT=<ID=MGT,Number=.,Type=String,Description=\"Original producer GT strings in MEASURED_PROBE order\">"
    print; next
}
{
    nfmt=split($9,formats,":")
    for (gt=1;gt<=nfmt && formats[gt]!="GT";gt++) {}
    if (gt>nfmt) { print "Missing FORMAT/GT at " $1 ":" $2 >"/dev/stderr"; exit 1 }
    $8=($8=="." ? "" : $8 ";") "MEASURED;MEASURED_PROBE=" $3 ";MEASURED_ONLY"
    $9=$9 ":MGT"
    for (i=10;i<=NF;i++) {
        count=split($i,values,":")
        while (count++<nfmt) $i=$i ":."
        $i=$i ":" values[gt]
    }
    print
}
