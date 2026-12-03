"""Tests of workflow/scripts/qc_io.py, keep_reports.py and count_merged_steps.py.

data/qc/csi/ holds three indexes written by bcftools index (htslib 1.21) for
made-up VCFs: three_contigs (5 records on contig 1, none on contig 2, 2 on
contig 3), no_records (a header alone) and one_contig (11 records). bcftools
index -n printed 7, 0 and 11 for them.
"""

import gzip

import pytest

from conftest import DATA, load_script

qc_io = load_script("qc_io")
keep_reports = load_script("keep_reports")
count_merged_steps = load_script("count_merged_steps")

CSI = DATA / "qc" / "csi"
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA_1\tB2\n"


def vcf_text(n_records, chrom="1"):
    lines = [
        f"{chrom}\t{100 + i}\tp{i}\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n"
        for i in range(n_records)
    ]
    return HEADER + "".join(lines)


def write_gz(path, text):
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


@pytest.mark.parametrize(
    "name, expected", [("three_contigs", 7), ("no_records", 0), ("one_contig", 11)]
)
def test_csi_record_count_matches_bcftools(name, expected):
    assert qc_io.csi_record_count(CSI / f"{name}.vcf.gz.csi") == expected


def test_csi_record_count_refuses_another_file(tmp_path):
    # Negative control: a gzip file that is not an index
    path = write_gz(tmp_path / "not_an_index.csi", "CSI is not here")
    with pytest.raises(ValueError, match="not a CSI index"):
        qc_io.csi_record_count(path)


@pytest.mark.parametrize("n", [0, 1, 5])
def test_vcf_record_count_plain_and_compressed(tmp_path, n):
    plain = tmp_path / "a.vcf"
    plain.write_text(vcf_text(n))
    assert qc_io.vcf_record_count(plain) == n
    assert qc_io.vcf_record_count(write_gz(tmp_path / "a.vcf.gz", vcf_text(n))) == n


def test_vcf_records_reads_samples_and_sites(tmp_path):
    samples, records = qc_io.vcf_records(write_gz(tmp_path / "a.vcf.gz", vcf_text(2)))
    assert samples == ["A_1", "B2"]
    assert records == [("1", "100", "p0", "A", "G"), ("1", "101", "p1", "A", "G")]


def test_vcf_records_needs_a_header(tmp_path):
    # Negative control: records without a #CHROM line
    path = tmp_path / "a.vcf"
    path.write_text(vcf_text(1).split("\n", 2)[2])
    with pytest.raises(ValueError, match="#CHROM"):
        qc_io.vcf_records(path)


def test_write_gzip_is_the_same_bytes_every_time(tmp_path):
    first = tmp_path / "first.tsv.gz"
    second = tmp_path / "second.tsv.gz"
    qc_io.write_gzip(first, ["a\tb", "1\t2"])
    qc_io.write_gzip(second, ["a\tb", "1\t2"])
    data = first.read_bytes()
    assert data == second.read_bytes()
    # No time stamp (bytes 4 to 7) and no file name flag (bit 3 of byte 3)
    assert data[4:8] == b"\0\0\0\0" and not data[3] & 0x08
    assert gzip.decompress(data) == b"a\tb\n1\t2\n"
    # Negative control: Python's default header names the file and the time
    plain = tmp_path / "plain.gz"
    with gzip.open(plain, "wb") as handle:
        handle.write(b"a\tb\n1\t2\n")
    assert plain.read_bytes()[3] & 0x08


def test_id_updates_map_back_in_order(tmp_path):
    path = tmp_path / "x_idUpdates.txt"
    path.write_text(
        "chr\tpos\toriginalId\tnewId\n"
        "1\t500\tAX-5a\t1:500:G:A\n"
        "1\t500\tAX-5b\t1:500:G:A\n"
        "1\t800\tAX-8\tnull\n"
    )
    mapper = qc_io.IdMapper(qc_io.id_update_map(path))
    # Two probe sets of one reference variant come back in file order, and an
    # id the list does not change is the probe set's own
    assert mapper.original("1", "500", "1:500:G:A") == "AX-5a"
    assert mapper.original("1", "500", "1:500:G:A") == "AX-5b"
    assert mapper.original("1", "800", "AX-8") == "AX-8"
    assert mapper.original("1", "900", "AX-9") == "AX-9"


def test_id_updates_need_their_header(tmp_path):
    # Negative control: another column order
    path = tmp_path / "x_idUpdates.txt"
    path.write_text("chr\tpos\tnewId\toriginalId\n1\t500\t1:500:G:A\tAX-5\n")
    with pytest.raises(ValueError, match="unexpected header"):
        qc_io.id_update_map(path)


def test_read_bim_and_pvar(tmp_path):
    bim = tmp_path / "a.bim"
    bim.write_text("1 AX-1 0 1000 G A\n1\tAX-2\t0\t2000\tT\tC\n")
    assert qc_io.read_bim(bim) == [("1", "AX-1", "1000"), ("1", "AX-2", "2000")]
    pvar = tmp_path / "a.pvar"
    pvar.write_text("##x\n#CHROM\tPOS\tID\tREF\tALT\n1\t5\tAX-1\tA\tG\n")
    assert qc_io.read_pvar_ids(pvar) == ["AX-1"]


# keep_reports.py


def test_keep_file_copies_or_compresses(tmp_path):
    source = tmp_path / "a.het"
    source.write_bytes(b"INDV\tF\nA_1\t0.01\n")
    qc_io.copy_file(source, tmp_path / "copy.het")
    keep_reports.keep_file(source, tmp_path / "kept" / "a.het")
    keep_reports.keep_file(source, tmp_path / "kept" / "a.het.gz")
    assert (tmp_path / "kept" / "a.het").read_bytes() == source.read_bytes()
    assert gzip.decompress((tmp_path / "kept" / "a.het.gz").read_bytes()) == (
        source.read_bytes()
    )


def test_keep_optional_writes_the_header_when_the_tool_wrote_nothing(tmp_path):
    psam = tmp_path / "x.psam"
    psam.write_text("#FID\tIID\tPAT\tMAT\tSEX\n0\tA_1\t0\t0\t2\n")
    header = keep_reports.id_list_header(psam)
    assert header == "#FID\tIID"
    kept = tmp_path / "kept.mindrem.id"
    keep_reports.keep_optional(tmp_path / "absent.mindrem.id", kept, header)
    assert kept.read_text() == "#FID\tIID\n"
    # When plink2 wrote the list, it is copied as it is
    written = tmp_path / "x.mindrem.id"
    written.write_text("#FID\tIID\n0\tA_1\n")
    keep_reports.keep_optional(written, kept, header)
    assert kept.read_text() == "#FID\tIID\n0\tA_1\n"


def test_id_list_header_needs_an_iid_column(tmp_path):
    # Negative control
    psam = tmp_path / "x.psam"
    psam.write_text("#FID\tID\tSEX\n")
    with pytest.raises(ValueError, match="IID"):
        keep_reports.id_list_header(psam)


def test_keep_reports_keeps_every_output(tmp_path):
    smiss = tmp_path / "s.smiss"
    smiss.write_text("#FID\tIID\tF_MISS\n0\tA_1\t0.01\n")
    psam = tmp_path / "i.psam"
    psam.write_text("#FID\tIID\tSEX\n0\tA_1\t2\n")
    out = {"smiss": tmp_path / "qc" / "s.smiss", "mindrem": tmp_path / "qc" / "m.id"}
    keep_reports.keep_reports(
        {"smiss": smiss, "psam": psam},
        out,
        {"mindrem": tmp_path / "absent.mindrem.id"},
        psam,
    )
    assert out["smiss"].read_text() == smiss.read_text()
    assert out["mindrem"].read_text() == "#FID\tIID\n"


# count_merged_steps.py


def test_merged_steps_count_each_file(tmp_path):
    exons = write_gz(tmp_path / "exons.recode.vcf.gz", vcf_text(7))
    rows = count_merged_steps.merged_steps(
        CSI / "one_contig.vcf.gz.csi",
        CSI / "one_contig.vcf.gz.csi",
        CSI / "three_contigs.vcf.gz.csi",
        exons,
        CSI / "three_contigs.vcf.gz.csi",
    )
    assert rows == [
        ["reinsert_XY", "all", 11, 11],
        ["filter_maf_r2", "all", 11, 7],
        ["filter_exons_indels", "all", 7, 7],
        ["rename_chromosomes", "all", 7, 7],
    ]
