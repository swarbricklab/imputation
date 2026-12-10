"""Fingerprint the inputs, tools, parameters and outputs of an imputation workflow."""
import csv
import gzip
import hashlib
import json
import platform
import subprocess
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

# Tables written without a header line: every line is a row.
HEADERLESS_SUFFIXES = {".unmap", ".inds", ".hdr"}
HEADERLESS_NAMES = {"phasing_population_members.tsv"}


def identity(value):
    data = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(data.encode("utf-8")).hexdigest()


def file_facts(path, kind):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            digest.update(block)
    facts = {"file_sha256": digest.hexdigest(), "n_bytes": path.stat().st_size}
    if kind == "csv":
        with path.open(newline="", encoding="utf-8") as stream:
            rows = csv.reader(stream)
            next(rows)
            facts["n_rows"] = sum(1 for _ in rows)
    elif kind in {"rows", "vcf", "table"}:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rb") as source:
            if kind == "table":
                next(source)
            facts["n_records" if kind == "vcf" else "n_rows"] = sum(
                1 for line in source if line.strip() and (kind != "vcf" or not line.startswith(b"#"))
            )
    return facts


def qc_kinship(path):
    """What the reference selection reads from QC's record: the KING table's digest and the two cut-offs."""
    record = json.loads(Path(path).read_text())
    return {"kinship_table_sha256": record["tables"]["plink2/relatedness_check.kin0"]["file_sha256"],
            "king_cutoff": record["parameters"]["king_cutoff"],
            "king_table_cutoff": record["parameters"]["king_table_cutoff"]}


def host_versions():
    """Versions of the Python packages that run the workflow; not part of run_id."""
    versions = {"python": platform.python_version()}
    for package in ("snakemake", "pandas", "numpy"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            pass
    return versions


def collect_identity(job):
    inputs = {role: qc_kinship(path) if kind == "qc_kinship" else file_facts(path, kind) for role, kind, path in
              zip(job.params.labels, job.params.kinds, job.input.files)}
    tools = {}
    for role, probe in zip(job.params.containers, job.input.versions):
        image = job.params.containers[role]
        versions = dict(line.split("\t", 1) for line in Path(probe).read_text().splitlines())
        details = {"versions": versions, "version_source": "executable", "execution": "container" if job.params.containerized else "host"}
        if job.params.containerized:
            if role in job.params.local_images:
                details["container_sha256"] = file_facts(job.params.local_images[role], "binary")["file_sha256"]
            else:
                details["container"] = image
        tools[role] = details
    basis = {"module": "imputation", "units_version": 1, "tools": tools,
             "parameters": job.params.settings, "inputs": inputs}
    record = dict(basis, run_id=identity(basis)[:16], workflow=job.params.workflow_name,
                  ignored_keys=list(job.params.ignored_keys), host_versions=host_versions())
    Path(job.output.identity).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    if "header" in job.output.keys():
        Path(job.output.header).write_text("##reference=GRCh38\n##phasing=partial\n##imputation_run_id=" + record["run_id"] + "\n")


def module_revision(root):
    """The module's commit and whether a tracked file differs from it."""
    root = Path(root).resolve()
    unread = {"git_commit": None, "git_dirty": None}
    try:
        checkout = subprocess.check_output(["git", "-C", str(root), "rev-parse", "--show-toplevel"],
                                           text=True, stderr=subprocess.DEVNULL).strip()
    except FileNotFoundError:
        return dict(unread, git_commit_status="git_unavailable")
    except subprocess.CalledProcessError:
        return dict(unread, git_commit_status="not_a_git_checkout")
    if Path(checkout).resolve() != root:
        return dict(unread, git_commit_status="not_a_git_checkout")
    changed = subprocess.check_output(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"], text=True)
    commit = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    return {"git_commit": commit, "git_commit_status": "read", "git_dirty": bool(changed.strip())}


def finish(job):
    record = json.loads(Path(job.input.identity).read_text())
    # The commit is read here, when the record is written, and is not a
    # parameter of the rule: a parameter that changed with every commit would
    # plan the record again over a finished run whenever the module's pin moved.
    # The module is the folder two above this script's. Snakemake names the
    # script's folder as the rule file writes it, workflow/rules/../scripts, so
    # the path is resolved before its parents are taken.
    record.update(module_revision(Path(job.scriptdir).resolve().parent.parent))
    qc_dir = Path(job.output[0]).parent
    record["tables"] = {}
    if "minimac" in job.input.keys():
        # Rows are counted from the kept file, so the record reads no temporary
        # file of the Minimac step and can be written again without it.
        for p in map(Path, job.input.minimac):
            record["tables"][str(p.relative_to(qc_dir))] = file_facts(p, "table")
    for p in map(Path, job.input.tables):
        name = str(p.relative_to(qc_dir)) if p.is_relative_to(qc_dir) else p.name
        kind = "rows" if p.suffix in HEADERLESS_SUFFIXES or p.name in HEADERLESS_NAMES else "table"
        record["tables"][name] = file_facts(p, "csv" if p.suffix == ".csv" else kind)
    if "boundary" in job.input.keys():
        kinds = {".psam": "table", ".pvar": "vcf", ".pgen": "binary", ".txt": "rows"}
        record["outputs"] = {Path(p).name: file_facts(p, kinds[Path(p).suffix]) for p in job.input.boundary}
    if "facts" in job.input.keys():
        version, samples, sites, records, n_samples, n_records = Path(job.input.facts).read_text().splitlines()
        record["outputs"] = {"imputed_filtered.hg38.vcf.gz": {
            "bcftools_version": version, "panel_samples_sha256": samples,
            "site_axis_sha256": sites, "panel_records_sha256": records,
            "n_samples": int(n_samples), "n_records": int(n_records)}}
    if "wide" in job.input.keys():
        with open(job.input.wide) as stream:
            (facts,) = csv.DictReader(stream, delimiter="\t")
        record["outputs"]["imputed_wide.hg38.vcf.gz"] = {
            "file_sha256": facts["file_sha256"],
            **{k: int(facts[k]) for k in ("n_bytes", "n_samples", "n_records")},
        }
    Path(job.output[0]).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    (collect_identity if snakemake.params.mode == "identity" else finish)(snakemake)
