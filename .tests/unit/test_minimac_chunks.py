"""minimac_chunks.sh with a stand-in for Minimac4 1.0.2.

The stand-in prints a chunk table in Minimac's layout and writes a dose VCF and
an .info file whose values follow position and sample. In a region run, records
outside the core of the whole run's chunk it covers carry other values, as a
region's edges would, so only the cores can give the whole run's output.
"""

import gzip
import os
import shutil
import subprocess

import pytest
from conftest import SCRIPTS

pytestmark = pytest.mark.skipif(not shutil.which("bgzip"), reason="needs bgzip on PATH")

FAKE = r'''#!/usr/bin/env python3
import gzip, os, subprocess, sys
args = sys.argv[1:]
opt = {a: b for a, b in zip(args, args[1:] + [""]) if a.startswith("--")}
positions = range(10, 1001, 10)
table = [tuple(map(int, row.split())) for row in os.environ["FAKE_TABLE"].split(";")]
with gzip.open(opt["--haps"], "rt") as f:
    samples = next(line for line in f if line.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
if "--start" in opt:
    start, end = int(opt["--start"]), int(opt["--end"])
    if opt["--start"] == os.environ.get("FAKE_FAIL_START"):
        sys.exit("ERROR")
    core = next((le, rp) for lb, le, rp, rb in table if (lb, rb) == (start, end))
    rows = [(start, start, end, end)] * (2 if opt["--start"] == os.environ.get("FAKE_SPLIT_START") else 1)
    kept = [p for p in positions if start <= p <= end]
else:
    core, rows, kept = (0, 10**9), table, list(positions)
print(" CHUNKING INFORMATION")
print(f" Chunking region into {os.environ.get('FAKE_COUNT', len(rows))} chunk(s) with atleast 5 variants in each chunk ... ")
print(" No   LeftBuffer      LeftEnd   RightPoint  RightBuffer       #Sites(GWAS/Ref/%)")
for n, (lb, le, rp, rb) in enumerate(rows, 1):
    sites = sum(lb <= p <= rb for p in positions)
    print(f"  {n}  {lb}  {le}  {rp}  {rb}    {sites}/  {sites}/ 100.00%")
print(" MAIN IMPUTATION ANALYSIS")
edge = lambda p: "" if core[0] <= p <= core[1] else "1"
header = ["##fileformat=VCFv4.1", "##filedate=" + os.environ.get("FAKE_DATE", "2026.12.11"), "##source=Minimac4.v1.0.2",
          "##minimac4_Command=" + " ".join(sys.argv),
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
records = [f"20\t{p}\t20:{p}:A:G\tA\tG\t.\tPASS\tR2={p % 7}{edge(p)}\tGT:DS\t"
           + "\t".join(f"{(p // 10 + k) % 2}|0:{(p + k) % 3}{edge(p)}" for k in range(len(samples))) for p in kept]
with open(opt["--prefix"] + ".dose.vcf.gz", "wb") as out:
    subprocess.run(["bgzip", "-c"], input="\n".join(header + records).encode() + b"\n", stdout=out, check=True)
with open(opt["--prefix"] + ".info", "w") as out:
    out.write("SNP\tREF(0)\tALT(1)\tRsq\n" + "".join(f"20:{p}:A:G\tA\tG\t{p % 7}{edge(p)}\n" for p in kept))
'''
# Three chunks whose cores meet base for base, and one chunk.
THREE = "10 10 330 400;280 331 660 720;600 661 1000 1000"
ONE = "10 10 1000 1000"


@pytest.fixture
def setup(tmp_path):
    fake = tmp_path / "minimac4"
    fake.write_text(FAKE)
    fake.chmod(0o755)
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n20\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t1|1\t0|0\n"
    haps = tmp_path / "phased.vcf.gz"
    with open(haps, "wb") as out:
        subprocess.run(["bgzip", "-c"], input=text.encode(), stdout=out, check=True)
    (tmp_path / "out").mkdir()
    return fake, haps, tmp_path / "out"


def chunked(fake, haps, out, table, threads=4, **env):
    environ = {**os.environ, "FAKE_TABLE": table, **env}
    args = [fake, "ref.m3vcf.gz", haps, out / "cohort_chr20", "GT,DS", "40", "20", threads]
    return subprocess.run(["bash", str(SCRIPTS / "minimac_chunks.sh"), *map(str, args)], env=environ, capture_output=True, text=True)


def whole(fake, haps, prefix, table):
    args = ["--refHaps", "ref.m3vcf.gz", "--haps", haps, "--prefix", prefix, "--format", "GT,DS", "--noPhoneHome", "--cpus", "4", "--ChunkLengthMb", "40"]
    environ = {**os.environ, "FAKE_TABLE": table, "FAKE_DATE": "another day"}
    subprocess.run([str(fake), *map(str, args)], env=environ, check=True, capture_output=True)


def text(prefix, drop=("##minimac4_Command=", "##filedate=")):
    with gzip.open(f"{prefix}.dose.vcf.gz", "rt") as f:
        return [line for line in f if not line.startswith(drop)]


@pytest.mark.parametrize("table", [THREE, ONE])
def test_chunks_side_by_side_give_the_whole_runs_output(setup, table):
    fake, haps, out = setup
    run = chunked(fake, haps, out, table)
    assert run.returncode == 0, run.stderr
    whole(fake, haps, out / "whole", table)
    assert text(out / "cohort_chr20") == text(out / "whole")
    assert (out / "cohort_chr20.info").read_bytes() == (out / "whole.info").read_bytes()
    # The log holds the chunk table pass, then each region's log or the whole run.
    assert run.stdout.count("Chunk table") == 1
    assert run.stdout.count("the region 20:") == (3 if table == THREE else 0)
    assert sorted(p.name for p in out.iterdir()) == ["cohort_chr20.dose.vcf.gz", "cohort_chr20.info", "whole.dose.vcf.gz", "whole.info"]


def test_one_chunk_at_a_time_on_one_thread(setup):
    fake, haps, out = setup
    assert chunked(fake, haps, out, THREE, threads=1).returncode == 0
    whole(fake, haps, out / "whole", THREE)
    assert text(out / "cohort_chr20") == text(out / "whole")


@pytest.mark.parametrize(
    "table, env, message",
    [
        ("10 10 330 400;280 331 660 720;600 671 1000 1000", {}, "cannot read the chunk table"),  # cores leave a gap
        (THREE, {"FAKE_COUNT": "4"}, "cannot read the chunk table"),  # a row short
        (THREE, {"FAKE_FAIL_START": "280"}, "a chunk failed"),
        (THREE, {"FAKE_SPLIT_START": "280"}, "chunk 2 is not one chunk of 45/ target sites"),
    ],
)
def test_a_table_or_chunk_that_fails_fails_the_job(setup, table, env, message):
    fake, haps, out = setup
    run = chunked(fake, haps, out, table, **env)
    assert run.returncode != 0
    assert message in run.stdout + run.stderr
    assert not [p for p in out.iterdir() if p.name.startswith(".minimac-chunks.")]
