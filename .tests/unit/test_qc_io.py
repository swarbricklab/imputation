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


def test_missingness_ids_use_the_two_declared_psams(tmp_path):
    before, after, kept = (tmp_path / name for name in ("before", "after", "kept"))
    before.write_text("#FID\tIID\tSEX\n01\tB\t1\n02\tA\t2\n")
    after.write_text("#FID\tIID\tSEX\n02\tA\t2\n")
    keep_reports.keep_reports({"before": before, "after": after}, {"mindrem": kept})
    assert kept.read_text() == "#FID\tIID\n01\tB\n"
    after.write_text("#FID\tIID\tSEX\n03\tA\t2\n")
    with pytest.raises(ValueError, match="FID/IID"):
        keep_reports.keep_reports({"before": before, "after": after}, {"mindrem": kept})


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
        {"smiss": smiss, "before": psam, "after": psam}, out,
    )
    assert out["smiss"].read_text() == smiss.read_text()
    assert out["mindrem"].read_text() == "#FID\tIID\n"
