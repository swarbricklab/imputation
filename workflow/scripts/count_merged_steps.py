"""Count the records into and out of each step after the ancestry groups are
merged, from each step's own files.

Rule count_merged_steps of the imputation workflow runs this script. A VCF
with an index is counted from the index (the count bcftools index -n prints);
the exon filter's output has no index and is read. One row per step: step,
ancestry group (all), records in, records out.
"""

from qc_io import csi_record_count, vcf_record_count, write_text


def merged_steps(restored_csi, reinserted_csi, maf_r2_csi, exons_vcf, final_csi):
    """Return the rows for the four steps after the merge of the groups."""
    restored = csi_record_count(restored_csi)
    reinserted = csi_record_count(reinserted_csi)
    maf_r2 = csi_record_count(maf_r2_csi)
    exons = vcf_record_count(exons_vcf)
    final = csi_record_count(final_csi)
    return [
        ["reinsert_XY", "all", restored, reinserted],
        ["filter_maf_r2", "all", reinserted, maf_r2],
        ["filter_exons_indels", "all", maf_r2, exons],
        ["rename_chromosomes", "all", exons, final],
    ]


# Snakemake's script directive defines the snakemake object
if __name__ == "__main__":
    rows = merged_steps(
        snakemake.input.restored_csi,
        snakemake.input.reinserted_csi,
        snakemake.input.maf_r2_csi,
        snakemake.input.exons_vcf,
        snakemake.input.final_csi,
    )
    lines = ["\t".join(map(str, row)) for row in rows]
    write_text(snakemake.output[0], lines)
    write_text(snakemake.log[0], lines)
