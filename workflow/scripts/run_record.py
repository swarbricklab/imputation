"""Fingerprint the inputs, tools, parameters and outputs of an imputation workflow."""
import gzip
import hashlib
import json
from pathlib import Path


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
    if kind in {"rows", "vcf", "table"}:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rb") as source:
            if kind == "table":
                next(source)
            facts["n_records" if kind == "vcf" else "n_rows"] = sum(
                1 for line in source if line.strip() and (kind != "vcf" or not line.startswith(b"#"))
            )
    return facts


def collect_identity(job):
    inputs = {role: file_facts(path, kind) for role, kind, path in
              zip(job.params.labels, job.params.kinds, job.input.files)}
    tools = {}
    for name, image in job.params.containers.items():
        if Path(image).is_file():
            tools[name] = {"container_sha256": file_facts(image, "binary")["file_sha256"]}
        else:
            tools[name] = {"container": image}
    basis = {"module": "imputation", "units_version": 1, "tools": tools,
             "parameters": job.params.settings, "inputs": inputs}
    record = dict(basis, run_id=identity(basis)[:16], workflow=job.params.workflow_name)
    Path(job.output.identity).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    Path(job.output.header).write_text("##reference=GRCh38\n##phasing=partial\n##imputation_run_id=" + record["run_id"] + "\n")


def finish(job):
    record = json.loads(Path(job.input.identity).read_text())
    record["git_commit"] = job.params.commit
    qc_dir = Path(job.output[0]).parent
    record["tables"] = {}
    for p in map(Path, job.input.tables):
        name = str(p.relative_to(qc_dir)) if p.is_relative_to(qc_dir) else p.name
        kind = "rows" if p.suffix in {".unmap", ".inds"} else "table"
        record["tables"][name] = file_facts(p, kind)
    if "boundary" in job.input.keys():
        kinds = {".psam": "table", ".pvar": "vcf", ".pgen": "binary", ".txt": "rows"}
        record["outputs"] = {Path(p).name: file_facts(p, kinds[Path(p).suffix]) for p in job.input.boundary}
    if "facts" in job.input.keys():
        version, samples, sites, records, n_samples, n_records = Path(job.input.facts).read_text().splitlines()
        record["outputs"] = {"imputed_filtered.hg38.vcf.gz": {
            "bcftools_version": version, "panel_samples_sha256": samples,
            "site_axis_sha256": sites, "panel_records_sha256": records,
            "n_samples": int(n_samples), "n_records": int(n_records)}}
    Path(job.output[0]).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    (collect_identity if snakemake.params.mode == "identity" else finish)(snakemake)
