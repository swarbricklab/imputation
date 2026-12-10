"""Tests of workflow/scripts/qc_io.py and keep_reports.py."""

import gzip

import pytest

from conftest import load_script

qc_io = load_script("qc_io")
keep_reports = load_script("keep_reports")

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
