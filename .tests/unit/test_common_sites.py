import csv
import gzip
import io
import numpy as np

from haplotype_stats import stats, write_stats
from phasing_samples import membership
from select_common_sites import select


def test_reference_membership_before_kinship(tmp_path):
    psam, mapping, king, pairs, reference, members, manifest = [tmp_path / x for x in
        ("psam", "map", "king", "pairs", "reference", "members", "manifest")]
    psam.write_text("IID\tProvided_Ancestry\nA_T\tX\nA_B\tX\nB_B\tY\n")
    mapping.write_text("a-t\tA_T\na-b\tA_B\nb-b\tB_B\n")
    king.write_text("A_T\nB_B\n")
    pairs.write_text("#FID1\tIID1\tIID2\tKINSHIP\n0\tA_B\tA_T\t0.45\n")
    reference.write_text("a-b\nb-b\n")
    membership(psam, mapping, king, reference, members, manifest, pairs)
    rows = dict(line.split("\t") for line in members.read_text().splitlines())
    assert "REFERENCE" in rows["A_B"] and "REFERENCE" not in rows["A_T"]
    assert "REFERENCE" in rows["B_B"]


def test_one_or_two_character_sample_names_are_refused(tmp_path):
    import pytest

    psam, mapping, king, members, manifest = [tmp_path / x for x in ("psam", "map", "king", "members", "manifest")]
    mapping.write_text("a-t\tA_T\nb\tB0\n")
    king.write_text("A_T\n")
    psam.write_text("IID\tProvided_Ancestry\nA_T\tX\nB0\tX\n")
    with pytest.raises(ValueError, match="one or two characters: B0"):
        membership(psam, mapping, king, None, members, manifest)
    mapping.write_text("a-t\tA_T\nb\tB_0\n")
    psam.write_text("IID\tProvided_Ancestry\nA_T\tX\nB_0\tX\n")
    membership(psam, mapping, king, None, members, manifest)


def test_hds_population_limits_and_partial_calls():
    data = np.array([[[0., 1.], [0., 1.]], [[0., 1.], [np.nan, np.nan]], [[1., 1.], [1., 1.]]])
    n, af, r2 = stats(data, 2)
    assert n.tolist() == [4, 2, 4]
    assert af.tolist() == [0.5, 0.5, 1.]
    assert r2[0] == 1 and np.isnan(r2[1:]).all()


def test_common_site_unobserved_in_reference(tmp_path):
    manifest = tmp_path / "pop"
    manifest.write_text("population\tancestry_group\tn_arrays\nALL\t\t4\nREFERENCE\t\t3\nG0\tX\t3\n")
    base = "1\t1\tp\tA\tC\t.\t.\tNS_ALL=4;NS_REFERENCE=3;AC_ALL=1;AN_ALL=8;AC_REFERENCE=0;AN_REFERENCE=6;HWE_G0=1\tGT\t0/0\n"
    ledger = tmp_path / "audit.gz"
    stream = io.StringIO()
    select(io.StringIO(base), stream, manifest, ledger, 0.05, 1e-6, 2, "ALL", True)
    assert stream.getvalue() == ""
    assert gzip.open(ledger, "rt").read().splitlines()[-1].endswith("unobserved_allele")
    select(io.StringIO(base), stream, manifest, ledger, 0.05, 1e-6, 2, "ALL", False)
    assert stream.getvalue() == base


def test_annotation_roundtrip(tmp_path):
    native, groups, manifest, out, header = (tmp_path / s for s in ("sites.gz","groups","pop","out.gz","hdr"))
    groups.write_text("A\tALL,REFERENCE,G0,G0_ARRAYS\nB\tALL,G0_ARRAYS\n")
    manifest.write_text("population\tancestry_group\tn_arrays\nALL\t\t2\nREFERENCE\t\t1\nG0\tX\t1\nG0_ARRAYS\tX\t2\n")
    with gzip.open(native, "wt") as f:
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tA\n")
        f.write("1\t5\t.\tC\tT\t.\t.\tAF=0.5;R2=1\tGT:HDS\t0|0:0,0\t1|1:1,1\n")
    write_stats(native, groups, manifest, out, header, 2)
    old = out.read_bytes()
    with gzip.open(out, "rt") as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    assert (row["AF_REF"], row["R2_COHORT"], row["R2_X"], row["NH_X"]) == ("1","1",".","2")
    # The table keeps every column; the VCF header lists only the INFO tags written.
    in_vcf = [line.split(",")[0].removeprefix("##INFO=<ID=") for line in header.read_text().splitlines()]
    assert in_vcf == ["AC_REF", "AN_REF", "AF_REF", "NH_X", "AF_HDS_X"]
    assert {"R2_COHORT", "NH_COHORT", "AF_HDS_COHORT", "R2_X"} <= set(row)
    write_stats(native, groups, manifest, out, header, 2)
    assert out.read_bytes() == old


def test_worker_pool_writes_the_same_bytes_and_passes_errors_on(tmp_path):
    import pytest

    native, groups, manifest, header = (tmp_path / s for s in ("sites.gz", "groups", "pop", "hdr"))
    groups.write_text("A\tALL,REFERENCE,G0\nB\tALL,REFERENCE,G0\nC\tALL,G0_ARRAYS\n")
    manifest.write_text("population\tancestry_group\tn_arrays\nALL\t\t3\nREFERENCE\t\t2\nG0\tX\t2\n")
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\tB\tA\n"
    rng = np.random.default_rng(1)
    lines = []
    for pos in range(1, 701):  # three batches of 256 records, the last one short
        cells = []
        for _ in range(3):
            h = rng.random(2).round(3)
            gt = "|".join(str(int(x > 0.5)) for x in h)
            cells.append(f"{gt}:{h.sum():.3f}:{'.' if pos % 97 == 0 else f'{h[0]:g},{h[1]:g}'}")
        lines.append(f"1\t{pos}\t.\tC\tT\t.\t.\t.\tGT:DS:HDS\t" + "\t".join(cells) + "\n")
    with gzip.open(native, "wt") as f:
        f.write(head + "".join(lines))
    tables = {}
    for workers in (1, 3):
        out = tmp_path / f"out{workers}.gz"
        write_stats(native, groups, manifest, out, header, 2, workers=workers)
        tables[workers] = (out.read_bytes(), header.read_bytes())
    assert tables[3] == tables[1]
    with gzip.open(tmp_path / "out1.gz", "rt") as f:
        assert sum(1 for _ in f) == 701
    # Negative control: a third allele in the second batch stops the run.
    lines[300] = "1\t301\t.\tC\tT\t.\t.\t.\tGT:DS:HDS\t0|0:0:0,0\t0|0:0:0,0\t0|2:1:0,1\n"
    with gzip.open(native, "wt") as f:
        f.write(head + "".join(lines))
    with pytest.raises(ValueError, match="biallelic"):
        write_stats(native, groups, manifest, tmp_path / "bad.gz", header, 2, workers=3)


def test_sparse_kinship_table_is_rejected():
    import pytest
    from phasing_samples import checked_cutoff

    with pytest.raises(ValueError, match="reporting floor"):
        checked_cutoff(None, None, 0.0884, 0.177)
    assert checked_cutoff(None, None, 0.0884, 0.0442) == 0.0884


def test_group_labels_never_collide_with_cohort_or_literal_encoded_label():
    from haplotype_stats import tag_suffix
    labels = ["EUR","South-Asian","South Asian","COHORT","GROUP_434f484f5254"]
    assert len(set(map(tag_suffix,labels))) == len(labels)
    assert tag_suffix("EUR") == "EUR"
    assert all(tag_suffix(label) != "COHORT" for label in labels)


def test_otv_recalled_probe_is_withheld_with_its_own_reason(tmp_path):
    manifest = tmp_path / "pop"
    manifest.write_text("population\tancestry_group\tn_arrays\nALL\t\t4\nREFERENCE\t\t3\nG0\tX\t3\n")
    info = "NS_ALL=4;NS_REFERENCE=3;AC_ALL=3;AN_ALL=8;AC_REFERENCE=2;AN_REFERENCE=6;HWE_G0=1"
    plain = "1\t1\tp\tA\tC\t.\t.\t" + info + "\tGT\t0/1\n"
    flagged = "1\t2\tq\tA\tC\t.\t.\tOTV_RECALLED;" + info + "\tGT\t0/1\n"
    ledger = tmp_path / "audit.gz"
    stream = io.StringIO()
    select(io.StringIO(plain + flagged), stream, manifest, ledger, 0.05, 1e-6, 2, "ALL", True)
    assert stream.getvalue() == plain
    decisions = [line.split("\t")[-1] for line in gzip.open(ledger, "rt").read().splitlines()[1:]]
    assert decisions == ["keep", "otv_recalled"]


def test_funnel_counts_otv_withheld_probes_only_when_present(tmp_path):
    from phasing_outcomes import cohort

    order, counts, minimac = tmp_path / "order", tmp_path / "counts", tmp_path / "minimac"
    psam, mapping, samples, funnel = tmp_path / "psam", tmp_path / "map", tmp_path / "samples", tmp_path / "funnel"
    order.write_text("A_1\n")
    counts.write_text("10\t9\t6\t6\t6\n")
    minimac.write_text("40")
    psam.write_text("IID\tProvided_Ancestry\nA_1\tX\n")
    mapping.write_text("a-1\tA_1\n")
    selection = tmp_path / "selection.gz"
    with gzip.open(selection, "wt") as f:
        f.write("chrom\tdecision\n1\tkeep\n1\totv_recalled\n1\totv_recalled,missing\n1\tmissing\n")
    cohort([order], [counts], minimac, psam, mapping, samples, funnel, selection)
    rows = {r["step"]: r for r in csv.DictReader(funnel.open(), delimiter="\t")}
    assert (rows["withhold_otv_recalled"]["n_sites_in"], rows["withhold_otv_recalled"]["n_sites_out"]) == ("9", "7")
    assert (rows["select_common_sites"]["n_sites_in"], rows["select_common_sites"]["step_order"]) == ("7", "3")
    with gzip.open(selection, "wt") as f:
        f.write("chrom\tdecision\n1\tkeep\n1\tmissing\n")
    cohort([order], [counts], minimac, psam, mapping, samples, funnel, selection)
    rows = {r["step"]: r for r in csv.DictReader(funnel.open(), delimiter="\t")}
    assert "withhold_otv_recalled" not in rows
    assert (rows["select_common_sites"]["n_sites_in"], rows["select_common_sites"]["step_order"]) == ("9", "2")


def test_measured_annotation_prefers_ordinary_probes_over_recalled_ones():
    import shutil
    import subprocess
    from pathlib import Path

    import pytest

    if not shutil.which("awk"):
        pytest.skip("awk is not available")
    script = Path(__file__).parents[2] / "workflow/scripts/measured_genotypes.awk"

    def annotate(text, *args):
        return subprocess.run(["awk", *args, "-f", script], input=text, capture_output=True, text=True, check=True).stdout

    # Without -v otv=1 the annotation is the same as before the flag existed
    plain = "1\t5\tp1\tC\tT\t0/1\n1\t5\tp2\tC\tT\t1/1\n1\t9\tp3\tA\tG\t0/0\n"
    assert annotate(plain) == ("1\t5\t.\tC\tT\t.\t.\tMEASURED;MEASURED_PROBE=p1,p2\tMGT\t0/1,1/1\n"
                               "1\t9\t.\tA\tG\t.\t.\tMEASURED;MEASURED_PROBE=p3\tMGT\t0/0\n")
    # One allele per position: recalled first, recalled second, recalled only,
    # ordinary only, two ordinary probes
    flagged = ("1\t5\tr1\tC\tT\t1\t1/1\n1\t5\tp1\tC\tT\t.\t0/1\n"
               "1\t6\tp2\tC\tT\t.\t0/0\n1\t6\tr2\tC\tT\t1\t1/1\n"
               "1\t7\tr3\tA\tG\t1\t0/1\n1\t7\tr4\tA\tG\t1\t1/1\n"
               "1\t8\tp3\tA\tG\t.\t0/1\n"
               "1\t9\tp4\tA\tG\t.\t0/1\n1\t9\tp5\tA\tG\t.\t1/1\n")
    lines = [line.split("\t")[7:] for line in annotate(flagged, "-v", "otv=1").splitlines()]
    assert lines == [
        ["MEASURED;MEASURED_PROBE=p1", "MGT", "0/1"],
        ["MEASURED;MEASURED_PROBE=p2", "MGT", "0/0"],
        ["MEASURED;MEASURED_PROBE=r3,r4;OTV_RECALLED", "MGT", "0/1,1/1"],
        ["MEASURED;MEASURED_PROBE=p3", "MGT", "0/1"],
        ["MEASURED;MEASURED_PROBE=p4,p5", "MGT", "0/1,1/1"],
    ]
    # With -v gq=1 each call brings its quality, one per probe in the same order
    scored = "1\t5\tp1\tC\tT\t0/1:30\t1/1:50\n1\t5\tp2\tC\tT\t./.:.\t1/1:7\n1\t9\tp3\tA\tG\t0/0:50\t1:12\n"
    assert annotate(scored, "-v", "gq=1") == (
        "1\t5\t.\tC\tT\t.\t.\tMEASURED;MEASURED_PROBE=p1,p2\tMGT:MGQ\t0/1,./.:30,.\t1/1,1/1:50,7\n"
        "1\t9\t.\tA\tG\t.\t.\tMEASURED;MEASURED_PROBE=p3\tMGT:MGQ\t0/0:50\t1:12\n")
    # and a recalled probe set still gives way to an ordinary one
    both = "1\t5\tr1\tC\tT\t1\t1/1:50\n1\t5\tp1\tC\tT\t.\t0/1:22\n"
    assert annotate(both, "-v", "otv=1", "-v", "gq=1").split("\t")[7:] == ["MEASURED;MEASURED_PROBE=p1", "MGT:MGQ", "0/1:22\n"]
