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


def test_recalled_probe_gives_way_to_an_ordinary_probe_at_its_allele(tmp_path):
    ref, ledger = tmp_path / "ref", tmp_path / "ledger.gz"
    ref.write_text("".join(f"{pos}\tA\tG\n" for pos in range(1, 6)))
    rows = [("1", "r1", "OTV_RECALLED"), ("1", "p1", "."),      # recalled first
            ("2", "p2", "."), ("2", "r2", "AC=1;OTV_RECALLED"),  # recalled second
            ("3", "r3", "OTV_RECALLED"),                         # recalled only
            ("4", "p4", "."),                                    # ordinary only
            ("5", "p5", "."), ("5", "p6", ".")]                  # two ordinary
    target = io.StringIO("".join(f"1\t{pos}\t{probe}\tA\tG\t.\t.\t{info}\tGT\t0/1\n"
                                 for pos, probe, info in rows))
    output = io.StringIO()
    match(ref, ledger, target, output)
    assert [line.split("\t")[2] for line in output.getvalue().splitlines()] == ["p1", "p2", "r3", "p4", "p5"]
    with gzip.open(ledger, "rt") as stream:
        assert [(r["probe"], r["decision"]) for r in csv.DictReader(stream, delimiter="\t")] == [
            ("r1", "otv_recalled_duplicate"), ("p1", "exact"),
            ("p2", "exact"), ("r2", "otv_recalled_duplicate"),
            ("r3", "exact"),
            ("p4", "exact"),
            ("p5", "exact"), ("p6", "duplicate_allele")]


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
