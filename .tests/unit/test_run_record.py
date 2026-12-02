import gzip
import json
from types import SimpleNamespace

from run_record import collect_identity, file_facts, finish


class Files(dict):
    __getattr__ = dict.__getitem__


def test_inputs_and_parameters_define_id_before_output(tmp_path):
    raw = tmp_path / "input"
    raw.write_bytes(b"A\nB\n")
    identity = tmp_path / "identity.json"
    header = tmp_path / "header.txt"
    params = SimpleNamespace(labels=["reference"], kinds=["rows"], containers={"tool": "docker://example:1"}, settings={"cut": 1}, workflow_name="qc")
    job = SimpleNamespace(params=params, input=Files(files=[raw]), output=Files(identity=identity, header=header))
    collect_identity(job)
    record = json.loads(identity.read_text())
    assert record["run_id"] in header.read_text()
    assert record["inputs"]["reference"]["n_rows"] == 2
    assert str(tmp_path) not in identity.read_text()
    target = tmp_path / "run.json"
    output_job = SimpleNamespace(params=SimpleNamespace(commit="one"), input=Files(identity=identity, tables=[]), output=[target])
    finish(output_job)
    output_job.params.commit = "two"
    finish(output_job)
    assert json.loads(target.read_text()) == dict(record, git_commit="two", tables={})
    params.settings["cut"] = 2
    collect_identity(job)
    assert json.loads(identity.read_text())["run_id"] != record["run_id"]
    params.settings["cut"] = 1
    raw.write_bytes(b"B\nA\n")
    collect_identity(job)
    assert json.loads(identity.read_text())["run_id"] != record["run_id"]


def test_table_and_vcf_counts_exclude_headers(tmp_path):
    p = tmp_path / "data.vcf.gz"
    with gzip.open(p, "wb") as stream:
        stream.write(b"##fileformat=VCFv4.2\n#CHROM\tPOS\nchr1\t1\n")
    assert file_facts(p, "vcf")["n_records"] == 1
    p = tmp_path / "empty.tsv"
    p.write_text("col\n")
    assert file_facts(p, "table")["n_rows"] == 0
