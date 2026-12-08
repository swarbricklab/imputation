import gzip
import json
from types import SimpleNamespace

from run_record import collect_identity, file_facts, finish


class Files(dict):
    __getattr__ = dict.__getitem__


def test_inputs_and_parameters_define_id_before_output(tmp_path, monkeypatch):
    raw = tmp_path / "input"
    raw.write_bytes(b"A\nB\n")
    identity = tmp_path / "identity.json"
    header = tmp_path / "header.txt"
    params = SimpleNamespace(labels=["reference"], kinds=["rows"], containers={"tool": "docker://example:1"}, settings={"cut": 1}, workflow_name="qc", ignored_keys=[])
    probe = tmp_path / "probe.tsv"
    probe.write_text("plink2\t2.0a3.7\n")
    params.containerized = True
    params.local_images = {}
    job = SimpleNamespace(params=params, input=Files(files=[raw], versions=[probe]), output=Files(identity=identity, header=header))
    collect_identity(job)
    record = json.loads(identity.read_text())
    assert record["run_id"] in header.read_text()
    assert record["inputs"]["reference"]["n_rows"] == 2
    assert record["tools"]["tool"]["versions"] == {"plink2": "2.0a3.7"}
    assert str(tmp_path) not in identity.read_text()
    original = probe.read_text()
    probe.write_text("plink2\t2.0a5\n")
    collect_identity(job)
    assert json.loads(identity.read_text())["run_id"] != record["run_id"]
    probe.write_text(original)
    image = tmp_path / "custom.sif"
    image.write_bytes(b"a synthetic local image")
    params.local_images = {"tool": str(image)}
    collect_identity(job)
    local = json.loads(identity.read_text())["tools"]["tool"]
    assert local["container_sha256"] == file_facts(image, "binary")["file_sha256"]
    assert str(tmp_path) not in identity.read_text()
    params.containerized = False
    collect_identity(job)
    host = json.loads(identity.read_text())["tools"]["tool"]
    assert host["execution"] == "host" and "container_sha256" not in host
    params.local_images = {}
    params.containerized = True
    collect_identity(job)
    target = tmp_path / "run.json"
    # The commit is read when the record is written, from the module that
    # holds the script, so the rule has no parameter that changes with it.
    import run_record

    git = {"git_commit": "one", "git_commit_status": "read", "git_dirty": False}
    asked = []
    monkeypatch.setattr(run_record, "module_revision", lambda root: asked.append(root) or dict(git))
    # Snakemake names the script's folder as the rule file writes it.
    output_job = SimpleNamespace(params=SimpleNamespace(), scriptdir=str(tmp_path / "module/workflow/rules/../scripts"),
                                 input=Files(identity=identity, tables=[]), output=[target])
    finish(output_job)
    git.update(git_commit="two", git_dirty=True)
    finish(output_job)
    assert asked == [(tmp_path / "module").resolve()] * 2
    assert json.loads(target.read_text()) == dict(record, git_commit="two", git_commit_status="read",
                                                  git_dirty=True, tables={})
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


def test_minimac_rows_are_counted_from_the_kept_file(tmp_path, monkeypatch):
    import run_record

    monkeypatch.setattr(run_record, "module_revision", lambda root: {"git_commit": "test"})
    info = tmp_path / "minimac4" / "group.info.gz"
    info.parent.mkdir()
    with gzip.open(info, "wb") as stream:
        stream.write(b"SNP\tRsq\nchr1:1:A:C\t0.9\nchr1:2:G:T\t0.4\n")
    source = tmp_path / "identity.json"
    source.write_text("{}")
    job = SimpleNamespace(params=SimpleNamespace(), scriptdir=str(tmp_path), input=Files(identity=source, tables=[], minimac=[info]),
                          output=[tmp_path / "run.json"])
    finish(job)
    facts = json.loads(job.output[0].read_text())["tables"]["minimac4/group.info.gz"]
    assert facts == dict(file_facts(info, "binary"), n_rows=2)


def test_module_revision_reads_the_checkout(tmp_path):
    import subprocess

    from run_record import module_revision

    assert module_revision(tmp_path)["git_commit_status"] == "not_a_git_checkout"
    git = ["git", "-C", str(tmp_path), "-c", "user.name=test", "-c", "user.email=test@example.invalid",
           "-c", "commit.gpgsign=false"]
    subprocess.check_call([*git, "init", "-q"])
    (tmp_path / "tracked.txt").write_text("one\n")
    subprocess.check_call([*git, "add", "tracked.txt"])
    subprocess.check_call([*git, "commit", "-q", "-m", "first"])
    head = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    assert module_revision(tmp_path) == {"git_commit": head, "git_commit_status": "read", "git_dirty": False}
    (tmp_path / "tracked.txt").write_text("two\n")
    assert module_revision(tmp_path)["git_dirty"] is True
    # A folder inside a checkout is not the module's own checkout.
    (tmp_path / "inner").mkdir()
    assert module_revision(tmp_path / "inner")["git_commit_status"] == "not_a_git_checkout"


def test_csv_counts_logical_records(tmp_path):
    table = tmp_path / "metadata.csv"
    table.write_text('id,label\nA,"two\nlines"\n')
    assert file_facts(table, "csv")["n_rows"] == 1


def test_run_id_ignores_host_time_and_unread_keys(tmp_path, monkeypatch):
    import run_record

    raw = tmp_path / "input"
    raw.write_bytes(b"A\n")
    probe = tmp_path / "probe.tsv"
    probe.write_text("bcftools\t1.21\n")
    identity = tmp_path / "identity.json"

    def run_id(settings, ignored, python):
        monkeypatch.setattr(run_record.platform, "python_version", lambda: python)
        params = SimpleNamespace(labels=["reference"], kinds=["rows"], containers={"tool": "docker://example:1"},
                                 settings=settings, workflow_name="imputation", ignored_keys=ignored,
                                 containerized=True, local_images={})
        job = SimpleNamespace(params=params, input=Files(files=[raw], versions=[probe]),
                              output=Files(identity=identity, header=tmp_path / "header.txt"))
        collect_identity(job)
        return json.loads(identity.read_text())

    used = {"exclude_unobserved_allele": True, "min_r2_arrays": 2, "impute_format": "GT,DS,GP,HDS"}
    first = run_id(dict(used), [], "3.11.0")
    second = run_id(dict(used), ["pre_maf"], "3.12.1")
    assert second["run_id"] == first["run_id"]
    assert second["ignored_keys"] == ["pre_maf"] and second["host_versions"]["python"] == "3.12.1"
    assert run_id(dict(used, exclude_unobserved_allele=False), [], "3.11.0")["run_id"] != first["run_id"]


def test_headerless_tables_count_every_line(tmp_path, monkeypatch):
    import run_record

    monkeypatch.setattr(run_record, "module_revision", lambda root: {})
    qc = tmp_path / "qc"
    qc.mkdir()
    members = qc / "phasing_population_members.tsv"
    members.write_text("s001\tALL\ns002\tALL\n")
    header = qc / "chr1.haplotype_stats.hdr"
    header.write_text("##INFO=<ID=AC_REF>\n")
    table = qc / "phasing_populations.tsv"
    table.write_text("population\tn_arrays\nALL\t2\n")
    source = tmp_path / "identity.json"
    source.write_text("{}")
    job = SimpleNamespace(params=SimpleNamespace(), scriptdir=str(tmp_path), input=Files(identity=source, tables=[members, header, table]),
                          output=[qc / "run.json"])
    finish(job)
    tables = json.loads((qc / "run.json").read_text())["tables"]
    assert [tables[n]["n_rows"] for n in (members.name, header.name, table.name)] == [2, 1, 1]


def test_qc_record_enters_identity_by_what_phasing_reads(tmp_path):
    from run_record import qc_kinship

    record = tmp_path / "run.json"
    facts = {"parameters": {"king_cutoff": 0.0884, "king_table_cutoff": 0.0442, "ld_prune": "50 5 0.5"},
             "tables": {"plink2/relatedness_check.kin0": {"file_sha256": "abc"}}}
    record.write_text(json.dumps(dict(facts, git_commit="one", host_versions={"python": "3.11.0"})))
    first = qc_kinship(record)
    assert first == {"kinship_table_sha256": "abc", "king_cutoff": 0.0884, "king_table_cutoff": 0.0442}
    record.write_text(json.dumps(dict(facts, git_commit="two", host_versions={"python": "3.12.1"})))
    assert qc_kinship(record) == first
    facts["parameters"]["king_cutoff"] = 0.177
    record.write_text(json.dumps(facts))
    assert qc_kinship(record) != first
