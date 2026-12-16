"""wide_parent.sh and the exon view of rule exon_view on a few records.

The model, one VCF per chromosome, holds samples B, A on integer chromosome
names, as the annotated Minimac files do; the measured VCF holds A, B on chr
names. Each record below is one class the wide file and the view must
handle (comments give the class).
"""

import gzip
import os
import re
import shutil
import subprocess

import pytest
from conftest import REPO, SCRIPTS

pytestmark = pytest.mark.skipif(
    not all(shutil.which(tool) for tool in ("bcftools", "bgzip", "tabix")),
    reason="needs bcftools, bgzip and tabix on PATH",
)

GT = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
MODEL = f"""##fileformat=VCFv4.2
##contig=<ID=1,length=200>
##contig=<ID=X,length=200>
##INFO=<ID=TYPED,Number=0,Type=Flag,Description="Typed">
##INFO=<ID=IMPUTED,Number=0,Type=Flag,Description="Imputed">
##INFO=<ID=MAF,Number=1,Type=Float,Description="MAF">
##INFO=<ID=R2,Number=1,Type=Float,Description="R2">
{GT}
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT B A
1 5 typed A T . PASS TYPED;MAF=0.001;R2=0.3 GT 0|1 0|0
1 6 imp_pass C G . PASS IMPUTED;MAF=0.2;R2=0.9 GT 0|1 0|0
1 7 imp_fail C G . PASS IMPUTED;MAF=0.2;R2=0.3 GT 0|1 0|0
1 8 withheld C T . PASS IMPUTED;MAF=0.005;R2=0.5 GT 0|1 0|0
1 9 two_probes A G . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0
1 10 model_at_10 A T . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0
1 31 intron C G . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0
"""
MEASURED = f"""##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
##contig=<ID=chrX,length=200>
##contig=<ID=chrY,length=200>
##contig=<ID=chrM,length=200>
{GT}
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT A B
chr1 5 p_typed A T . PASS . GT 1/1 0/1
chr1 8 p_withheld C T . PASS . GT 0/1 ./.
chr1 9 p_first A G . PASS . GT 0/1 1/1
chr1 9 p_second A G . PASS . GT 0/0 ./.
chr1 10 p_auto_only A C . PASS . GT 0/1 0/0
chrX 9 p_x_only A G . PASS . GT 1 0/1
chrY 12 p_y_only A T . PASS . GT 1 .
chrM 23 p_mt_only T A . PASS . GT 0 1
"""
# The same records as genotyping writes them with a quality for each call.
QUALITIES = {
    "p_typed": (50, 13),
    "p_withheld": (9, None),
    "p_first": (31, 50),
    "p_second": (20, None),
    "p_auto_only": (42, 50),
    "p_x_only": (50, 17),
    "p_y_only": (33, None),
    "p_mt_only": (50, 8),
}


def with_qualities(text):
    lines = []
    for line in text.splitlines():
        fields = line.split(" ")
        if line == GT:
            line += '\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">'
        elif fields[0].startswith("chr"):
            quals = ("." if q is None else q for q in QUALITIES[fields[2]])
            calls = (f"{call}:{q}" for call, q in zip(fields[9:], quals))
            line = " ".join([*fields[:8], "GT:GQ", *calls])
        lines.append(line)
    return "\n".join(lines) + "\n"


EXONS = "1 0 20 1\nX 0 20 1\nY 0 20 1\nchrM 0 30 1\n"
NAMES = ["1", "X", "Y"]


def write(path, text):
    """Write text with the spaces of every line but ## header lines as tabs."""
    lines = [
        line if line.startswith("##") else line.replace(" ", "\t") for line in text.splitlines()
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


def run(*args):
    return subprocess.run(args, check=True, capture_output=True, text=True).stdout


def build_wide(d, measured, model_text=MODEL, names=NAMES, threads=2, env=None, id_map="A A\nB B\nC C"):
    raw = d / "raw.vcf.gz"
    # One model file per chromosome, each with the whole model header.
    lines = model_text.splitlines()
    header = [line for line in lines if line.startswith("#")]
    by_chrom = {}
    for line in lines:
        if not line.startswith("#"):
            by_chrom.setdefault(line.split(" ")[0], []).append(line)
    models = []
    for chrom, recs in by_chrom.items():
        models.append(d / f"model_chr{chrom}.vcf.gz")
        run("bcftools", "view", "-Oz", "-o", str(models[-1]), str(write(d / f"m{chrom}.vcf", "\n".join(header + recs))))
    write(d / "id_map.tsv", id_map)
    run("bcftools", "view", "-Oz", "-o", str(raw), str(write(d / "r.vcf", measured)))
    run("bcftools", "index", "-t", str(raw))
    write(d / "expected.tsv", "sample_id a b modeled\nA x x true\nB x x true\nC x x false\n")
    write(d / "chr2int", "\n".join(f"chr{n} {n}" for n in names))
    write(d / "int2chr", "\n".join(f"{n} chr{n}" for n in names))
    write(d / "exons.bed", EXONS)
    run("bgzip", "-f", str(d / "exons.bed"))
    run("tabix", "-p", "bed", str(d / "exons.bed.gz"))
    (d / "exon.hdr").write_text('##INFO=<ID=EXON,Number=1,Type=Integer,Description="Exon">\n')
    (d / "provenance.hdr").write_text("##imputation_run_id=test\n")
    out = d / "wide.vcf.gz"
    inputs = [d / "id_map.tsv", raw, f"{raw}.tbi", d / "expected.tsv", ",".join([f"chr{n}" for n in names] + ["chrM"])]
    inputs += [d / n for n in ("chr2int", "int2chr", "exons.bed.gz", "exon.hdr", "provenance.hdr")]
    outputs = [out, d / "wide.vcf.gz.csi", d / "identity.tsv", threads, *models]
    subprocess.run(["bash", str(SCRIPTS / "wide_parent.sh"), *map(str, inputs + outputs)], check=True, capture_output=True, env=env)
    return out


@pytest.fixture(scope="module")
def wide(tmp_path_factory):
    return build_wide(tmp_path_factory.mktemp("wide"), MEASURED)


@pytest.fixture(scope="module")
def wide_with_quality(tmp_path_factory):
    return build_wide(tmp_path_factory.mktemp("wide_gq"), with_qualities(MEASURED))


# The script reads the model only at measured positions. Here the model also has
# records around them: two alleles at one position, a deletion that starts before
# a measured position, a record inside a measured deletion, and one far away.
SLICED_MODEL = MODEL.replace(
    "1 31 intron",
    """1 11 del_over_12 AC A . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0
1 12 multi_a C A . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0
1 12 multi_t C T . PASS IMPUTED;MAF=0.3;R2=0.95 GT 1|1 0|1
1 13 in_deletion G A . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|0 0|1
1 31 intron""",
)
SLICED_MEASURED = MEASURED.replace(
    "chrX 9 p_x_only",
    """chr1 12 p12_t C T . PASS . GT 0/1 1/1
chr1 12 p12_g C G . PASS . GT 0/0 0/1
chr1 12 p12_del CG C . PASS . GT 0/0 ./.
chrX 9 p_x_only""",
)


@pytest.fixture(scope="module")
def wide_sliced(tmp_path_factory):
    return build_wide(tmp_path_factory.mktemp("wide_sliced"), SLICED_MEASURED, SLICED_MODEL)


def sample_tags(vcf, tags):
    """{(chrom, pos, alt): {sample: tag values}} of a VCF, a missing tag as "."."""
    fmt = "%CHROM\t%POS\t%ALT[\t%SAMPLE=" + "=".join(f"%{tag}" for tag in tags) + "]\n"
    recs = {}
    for c, p, a, *samples in (line.split("\t") for line in run("bcftools", "query", "-f", fmt, str(vcf)).splitlines()):
        recs[(c, int(p), a)] = {s.split("=")[0]: tuple(s.split("=")[1:]) for s in samples}
    return recs


def records(vcf, *view):
    """{(chrom, pos, alt): fields} of a VCF, optionally through bcftools view."""
    source, data = str(vcf), None
    if view:
        source = "-"
        data = subprocess.run(
            ["bcftools", "view", *view, str(vcf)], check=True, capture_output=True
        ).stdout
    fmt = (
        "%CHROM\t%POS\t%ALT\t%ID\t%TYPED\t%IMPUTED\t%MEASURED\t%MEASURED_ONLY\t%MEASURED_PROBE\t%EXON"
        "[\t%SAMPLE=%GT=%MGT]\n"
    )
    query = ["bcftools", "query", "-f", fmt, source]
    out = subprocess.run(query, input=data, check=True, capture_output=True).stdout.decode()
    keys = "id typed imputed measured only probe exon B A".split()
    recs = {}
    for c, p, a, *rest in (line.split("\t") for line in out.splitlines()):
        r = dict(zip(keys, rest))
        for flag in ("typed", "imputed", "measured", "only"):
            r[flag] = "1" if r[flag] == "1" else "0"  # an absent flag prints "."
        recs[(c, int(p), a)] = r
    return recs


def test_typed_record_carries_each_samples_measured_call(wide):
    r = records(wide)[("chr1", 5, "T")]
    assert (r["typed"], r["imputed"], r["measured"], r["only"]) == tuple("1010")
    assert r["probe"] == "p_typed"
    # Model order B, A; measured A=1/1, B=0/1; the model's GT stays.
    assert (r["B"], r["A"]) == ("B=0|1=0/1", "A=0|0=1/1")


def test_imputed_records_without_a_probe(wide):
    recs = records(wide)
    for pos in (6, 7):
        r = recs[("chr1", pos, "G")]
        assert (r["imputed"], r["measured"], r["probe"], r["A"]) == ("1", "0", ".", "A=0|0=.")


def test_imputed_record_a_withheld_probe_measured(wide):
    r = records(wide)[("chr1", 8, "T")]
    assert (r["imputed"], r["measured"], r["only"], r["probe"]) == ("1", "1", "0", "p_withheld")
    assert (r["B"], r["A"]) == ("B=0|1=./.", "A=0|0=0/1")


def test_two_probes_at_one_allele_make_one_record(wide):
    recs = records(wide)
    assert [k for k in recs if k[:2] == ("chr1", 9)] == [("chr1", 9, "G")]
    r = recs[("chr1", 9, "G")]
    assert r["probe"] == "p_first,p_second"
    assert (r["B"], r["A"]) == ("B=0|1=1/1,./.", "A=0|0=0/1,0/0")


def test_measured_only_records(wide):
    recs = records(wide)
    for key, probe in [
        (("chr1", 10, "C"), "p_auto_only"),
        (("chrX", 9, "G"), "p_x_only"),
        (("chrY", 12, "T"), "p_y_only"),
        (("chrM", 23, "A"), "p_mt_only"),
    ]:
        r = recs[key]
        assert (r["imputed"], r["measured"], r["only"], r["probe"]) == ("0", "1", "1", probe), key
    assert recs[("chr1", 10, "T")]["only"] == "0"
    assert recs[("chrX", 9, "G")]["A"] == "A=1=1"


def test_exon_tag_follows_the_bed(wide):
    recs = records(wide)
    assert recs[("chr1", 31, "G")]["exon"] == "."
    assert {k for k, r in recs.items() if r["exon"] != "1"} == {("chr1", 31, "G")}


def exon_view_expression():
    text = (REPO / "workflow" / "rules" / "wide.smk").read_text()
    rule = re.search(r"^rule exon_view:\n(.*?)(?=^rule |\Z)", text, re.S | re.M)
    found = rule and re.search(r"bcftools view[^\n]*\n?[^']*-i '([^']+)'", rule.group(1))
    if not found:
        pytest.fail(
            "no -i '...' expression in the bcftools view of rule exon_view in workflow/rules/wide.smk"
        )
    return found.group(1).replace("{params.maf}", "0.01").replace("{params.r2}", "0.8")


def test_exon_view_keeps_records_by_class(wide):
    kept = set(records(wide, "-m2", "-M2", "-v", "snps", "-i", exon_view_expression(), "-Ov"))
    assert kept == {
        ("chr1", 5, "T"),  # typed, at any MAF and R2
        ("chr1", 6, "G"),  # imputed, passes both floors
        ("chr1", 9, "G"),  # imputed and measured, passes
        ("chr1", 10, "T"),  # imputed, passes
        ("chrX", 9, "G"),  # measured only on chrX
    }  # out: imputed failing (7; 8 also measured), measured only on chr1, chrY
    # and chrM, and the record outside the exons (31)


def test_quality_travels_with_each_measured_call(wide_with_quality):
    tags = sample_tags(wide_with_quality, ("GT", "MGT", "MGQ"))
    # Typed: the model's GT stays, and each array's probe call has its quality.
    assert tags[("chr1", 5, "T")] == {"B": ("0|1", "0/1", "13"), "A": ("0|0", "1/1", "50")}
    # A probe kept out of phasing: no quality where it made no call.
    assert tags[("chr1", 8, "T")] == {"B": ("0|1", "./.", "."), "A": ("0|0", "0/1", "9")}
    # Two probes at one allele: one quality per probe, in MEASURED_PROBE order.
    assert tags[("chr1", 9, "G")] == {"B": ("0|1", "1/1,./.", "50,."), "A": ("0|0", "0/1,0/0", "31,20")}
    # No probe at an imputed record: no call and no quality.
    assert tags[("chr1", 6, "G")] == {"B": ("0|1", ".", "."), "A": ("0|0", ".", ".")}


def test_measured_only_records_keep_their_quality_under_both_tags(wide_with_quality):
    tags = sample_tags(wide_with_quality, ("GT", "GQ", "MGT", "MGQ"))
    assert tags[("chr1", 10, "C")] == {"B": ("0/0", "50", "0/0", "50"), "A": ("0/1", "42", "0/1", "42")}
    assert tags[("chrX", 9, "G")] == {"B": ("0/1", "17", "0/1", "17"), "A": ("1", "50", "1", "50")}
    assert tags[("chrY", 12, "T")] == {"B": (".", ".", ".", "."), "A": ("1", "33", "1", "33")}
    # GQ is the quality of GT, so a modeled record has none.
    assert {s[1] for s in tags[("chr1", 5, "T")].values()} == {"."}


def test_quality_changes_no_record_and_no_call(wide, wide_with_quality):
    assert records(wide_with_quality) == records(wide)


def test_no_quality_tag_without_quality_in_the_measured_file(wide):
    header = run("bcftools", "view", "-h", str(wide))
    assert "ID=MGT," in header
    assert "ID=MGQ," not in header and "ID=GQ," not in header


@pytest.mark.parametrize("otv", [False, True])
def test_the_multiallelic_flag_travels_with_the_probe(wide, tmp_path, otv):
    # Flagged: the typed record's probe, one at an allele the model lacks, and both
    # probes at one allele, with and without the recall's flag in the file.
    info = '##INFO=<ID=MULTIALLELIC,Number=0,Type=Flag,Description="Several alternate alleles">\n'
    if otv:
        info += '##INFO=<ID=OTV_RECALLED,Number=0,Type=Flag,Description="Recalled">\n'
    measured = MEASURED.replace(GT, info + GT)
    for probe in ("p_typed A T", "p_auto_only A C", "p_first A G", "p_second A G"):
        measured = measured.replace(f"{probe} . PASS .", f"{probe} . PASS MULTIALLELIC")
    if otv:
        measured = measured.replace("p_withheld C T . PASS .", "p_withheld C T . PASS OTV_RECALLED")
    out = build_wide(tmp_path, measured)
    flagged = run("bcftools", "query", "-i", "MULTIALLELIC=1", "-f", "%CHROM:%POS:%ALT\n", str(out))
    assert flagged.split() == ["chr1:5:T", "chr1:9:G", "chr1:10:C"]
    if otv:
        recalled = run("bcftools", "query", "-i", "OTV_RECALLED=1", "-f", "%POS\n", str(out))
        assert recalled.split() == ["8"]
    assert records(out) == records(wide)


def test_the_guides_floor_on_quality_sets_only_probe_led_calls_missing(wide_with_quality, tmp_path):
    plugins = subprocess.run(["bcftools", "plugin", "-l"], capture_output=True, text=True).stdout
    if "setGT" not in plugins:
        pytest.skip("the bcftools setGT plugin is not available")
    guide = (REPO / "docs" / "PANEL_FILTERS.md").read_text()
    expression = re.search(r"\+setGT in\.vcf\.gz -- -t q -n \. -i '(IMPUTED=0 & FMT/MGQ<20)'", guide).group(1)
    out = tmp_path / "floored.vcf"
    run("bcftools", "+setGT", str(wide_with_quality), "-Ov", "-o", str(out), "--", "-t", "q", "-n", ".", "-i", expression)
    before, after = (sample_tags(v, ("GT",)) for v in (wide_with_quality, out))
    changed = {(k, s): after[k][s][0] for k in before for s in before[k] if after[k][s] != before[k][s]}
    assert changed == {
        (("chr1", 5, "T"), "B"): "./.",  # typed, quality 13
        (("chrX", 9, "G"), "B"): "./.",  # measured only, quality 17
        (("chrM", 23, "A"), "B"): ".",  # measured only and haploid, quality 8
    }  # unchanged: the model's call where a withheld probe has quality 9 (chr1:8)


def test_model_records_around_measured_positions(wide, wide_sliced):
    recs = records(wide_sliced)
    # The probe's allele of the two at one position takes the probe; the other does not.
    assert (recs[("chr1", 12, "T")]["measured"], recs[("chr1", 12, "T")]["probe"]) == ("1", "p12_t")
    assert (recs[("chr1", 12, "A")]["measured"], recs[("chr1", 12, "A")]["probe"]) == ("0", ".")
    # Probe alleles the model lacks are measured only, the deletion among them.
    for key, probe in [(("chr1", 12, "G"), "p12_g"), (("chr1", 12, "C"), "p12_del")]:
        assert (recs[key]["only"], recs[key]["probe"]) == ("1", probe), key
    # Model records that only overlap a measured position pass through unmeasured.
    for key in [("chr1", 11, "A"), ("chr1", 13, "A")]:
        assert (recs[key]["imputed"], recs[key]["measured"]) == ("1", "0"), key
    # Every other record is as in the file without them.
    added = {("chr1", p, a) for p, a in [(11, "A"), (12, "A"), (12, "T"), (12, "G"), (12, "C"), (13, "A")]}
    assert {k: r for k, r in recs.items() if k not in added} == records(wide)


# Three modeled chromosomes, one of them with no probe, and a chromosome only the
# measured file holds.
TWO_MODEL = MODEL.replace("##contig=<ID=X,", "##contig=<ID=2,length=200>\n##contig=<ID=4,length=200>\n##contig=<ID=X,") + (
    "2 5 two_typed A T . PASS TYPED;MAF=0.2;R2=0.9 GT 1|1 0|1\n2 9 two_imputed C G . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|0 0|1\n"
    "4 7 four_imputed G A . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 0|0\n"
)
TWO_MEASURED = MEASURED.replace("##contig=<ID=chrX,", "##contig=<ID=chr2,length=200>\n##contig=<ID=chr3,length=200>\n##contig=<ID=chrX,").replace(
    "chrX 9 p_x_only", "chr2 5 p2_typed A T . PASS . GT 0/1 1/1\nchr3 4 p3_only G A . PASS . GT 0/1 0/0\nchrX 9 p_x_only"
)


def test_pieces_per_contig_are_joined_in_the_order_of_one_pipe(wide, tmp_path):
    out = build_wide(tmp_path, TWO_MEASURED, TWO_MODEL, NAMES + ["2", "3", "4"], threads=8)
    chroms = [line.split("\t")[0] for line in run("bcftools", "view", "-H", str(out)).splitlines()]
    # concat -a reads the model's contigs (its header lists 1, 2, 4, X), then the
    # measured file's others (3, Y, M) in its header's order.
    assert list(dict.fromkeys(chroms)) == ["chr1", "chr2", "chr4", "chrX", "chr3", "chrY", "chrM"]
    assert run("bcftools", "view", "-h", str(out)).count("#CHROM") == 1
    recs = records(out)
    assert (recs[("chr2", 5, "T")]["typed"], recs[("chr2", 5, "T")]["probe"]) == ("1", "p2_typed")
    assert (recs[("chr3", 4, "A")]["only"], recs[("chr3", 4, "A")]["probe"]) == ("1", "p3_only")
    assert (recs[("chr4", 7, "A")]["imputed"], recs[("chr4", 7, "A")]["measured"]) == ("1", "0")
    assert {k: r for k, r in recs.items() if k[0] not in ("chr2", "chr3", "chr4")} == records(wide)
    assert run("bcftools", "index", "-n", str(out)).strip() == str(len(chroms))


def test_samples_take_back_their_names_in_the_id_map(wide, tmp_path):
    # The model names B as phasing did (B_x); the map names it back, keeps A and
    # lists an array the model lacks.
    renamed = MODEL.replace("FORMAT B A", "FORMAT B_x A")
    assert build_wide(tmp_path, MEASURED, renamed, id_map="A A\nB B_x\nC C_x").read_bytes() == wide.read_bytes()
    # Without B's row the model's samples differ from the modeled arrays: it stops.
    (tmp_path / "no_row").mkdir()
    with pytest.raises(subprocess.CalledProcessError):
        build_wide(tmp_path / "no_row", MEASURED, renamed, id_map="A A\nC C_x")


def test_a_failed_piece_fails_the_script(tmp_path):
    # A bcftools that fails the pipe of contig 2 only.
    shim = tmp_path / "bin"
    shim.mkdir()
    (shim / "bcftools").write_text(f'#!/bin/bash\n[[ " $* " == *" -r 2 "* ]] && exit 3\nexec {shutil.which("bcftools")} "$@"\n')
    (shim / "bcftools").chmod(0o755)
    env = {**os.environ, "PATH": f"{shim}:{os.environ['PATH']}"}
    with pytest.raises(subprocess.CalledProcessError):
        build_wide(tmp_path, TWO_MEASURED, TWO_MODEL, NAMES + ["2", "3", "4"], threads=8, env=env)
    assert not list(tmp_path.glob(".imputation-wide.*"))


def test_the_files_blocks_do_not_follow_the_temporary_folders_path(tmp_path):
    # Enough records to fill BGZF blocks. Header lines the reheader drops name the
    # temporary folder, whose path differs in length between the two runs.
    big = MODEL.replace("ID=1,length=200", "ID=1,length=9000") + "".join(
        f"1 {pos} r{pos} A G . PASS IMPUTED;MAF=0.3;R2=0.95 GT 0|1 1|0\n" for pos in range(40, 8040, 4)
    )
    files = []
    for name in ("a", "a_folder_with_a_longer_name"):
        (tmp_path / name).mkdir()
        files.append(build_wide(tmp_path / name, MEASURED, big, threads=4).read_bytes())
    assert len(gzip.decompress(files[0])) > 65280 and files[0] == files[1]
