import csv
import gzip
import io

import pytest

from measure_handoff import sample_map, match


def test_ordered_alleles_and_probe_identity(tmp_path):
    ref, ledger = tmp_path / "ref", tmp_path / "ledger.gz"
    ref.write_text("4\tA\tT\n7\tG\tC\n8\tA\tT\n")
    target = io.StringIO("1\t4\tgood\tA\tT\t.\t.\t.\tGT\t0/1\n"
                         "1\t4\tdup\tA\tT\t.\t.\t.\tGT\t1/1\n"
                         "1\t7\tperm\tC\tG\t.\t.\t.\tGT\t0/1\n"
                         "1\t8\tmulti\tG\tN,C,T\t.\t.\t.\tGT\t2/2\n")
    output = io.StringIO()
    match(ref,ledger,target,output)
    assert output.getvalue().split("\t")[2] == "good"
    with gzip.open(ledger, "rt") as stream:
        assert [r["decision"] for r in csv.DictReader(stream, delimiter="\t")] == [
            "exact", "duplicate_allele", "allele_order_differs", "unsupported_alleles"]


def test_raw_names_and_order(tmp_path):
    mapping, psam, header, output = [tmp_path / s for s in ("map","psam","head","out")]
    mapping.write_text("raw-a\traw_a\nraw-b\traw_b\n")
    psam.write_text("#FID\tIID\n0\traw_b\n0\traw_a\n")
    header.write_text("raw-a\nraw-b\n")
    sample_map(mapping,psam,header,output)
    assert output.read_text() == "raw-b\nraw-a\n"
    header.write_text("raw-b\n")
    with pytest.raises(ValueError, match="must agree"):
        sample_map(mapping,psam,header,output)
