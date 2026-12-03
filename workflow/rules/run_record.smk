# Shared by both workflows, after each workflow sets record_workflow.
import subprocess
from snakemake.common import is_local_file, parse_uri


def module_revision():
    root = Path(workflow.basedir).parent.resolve()
    try:
        checkout = subprocess.check_output(
            ["git", "-C", root, "rev-parse", "--show-toplevel"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        if Path(checkout).resolve() == root:
            return subprocess.check_output(
                ["git", "-C", root, "rev-parse", "HEAD"], text=True
            ).strip()
    except (FileNotFoundError, subprocess.CalledProcessError):
        pass
    return None


record_home = (final if record_workflow == "qc" else out_dir) / "qc"
record_inputs = {
    "input_vcf": (config["deps"]["input_vcf"], "vcf"),
    "id_map": (config["deps"]["id_map"], "rows"),
}
record_settings = dict(config["params"])
if record_workflow == "qc":
    record_inputs["input_psam"] = (config["deps"]["input_psam"], "table")
    for role, path in config["refs"]["1000g"].items():
        record_inputs["1000g_" + role] = (
            path,
            {"psam": "table", "pvar": "vcf"}.get(role, "binary"),
        )
    record_container_roles = ["bcftools_biocontainer", "plink", "r"]
else:
    record_settings.update(
        chromosomes=chromosomes,
        min_stats_samples=int(record_settings.get("min_stats_samples", 50)),
        het_remove_outliers=bool(record_settings.get("het_remove_outliers", False)),
    )
    for suffix, kind in (("psam", "table"), ("pvar", "vcf"), ("pgen", "binary")):
        record_inputs["post_qc_" + suffix] = (
            post_qc_plink / ("post_qc." + suffix),
            kind,
        )
    if config["deps"].get("reference_arrays"):
        if "kinship_table_floor" not in config["params"]:
            record_inputs["kinship_qc_record"] = (
                post_qc_plink / "qc/run.json",
                "binary",
            )
        record_inputs["reference_arrays"] = (config["deps"]["reference_arrays"], "rows")
        record_inputs["kinship_pairs"] = (
            config["deps"].get(
                "kinship_pairs", post_qc_plink / "qc/plink2/relatedness_check.kin0"
            ),
            "table",
        )
    record_inputs["unrelated_sample_ids"] = (
        post_qc_plink / "unrelated_sample_ids.txt",
        "rows",
    )
    kinds = {
        "vcf": "vcf",
        "bed": "rows",
        "int2chr": "rows",
        "chr2int": "rows",
        "hg38_chr_fai": "rows",
    }
    for role, path in config["refs"].items():
        if role not in ("impute", "phasing"):
            record_inputs["reference_" + role] = (path, kinds.get(role, "binary"))
    for chrom in chromosomes:
        record_inputs["phasing_chr" + str(chrom)] = (
            Path(config["refs"]["phasing"]) / ("chr" + str(chrom) + ".bcf"),
            "binary",
        )
        record_inputs["imputation_chr" + str(chrom)] = (
            Path(config["refs"]["impute"]) / ("chr" + str(chrom) + ".m3vcf.gz"),
            "binary",
        )
    record_container_roles = [
        "plink",
        "crossmap",
        "genotypeharmonizer",
        "plink_bcftools",
        "bcftools",
        "het",
        "eagle",
        "minimac4",
        "bcftools_biocontainer",
        "vcftools",
    ]


# Tools used in each role; one image can supply different tools to the two workflows.
probe_tools = {
    "bcftools_biocontainer": (
        ["bcftools"] if record_workflow == "qc" else ["bcftools", "bgzip"]
    ),
    "plink": ["plink", "plink2"] if record_workflow == "qc" else ["plink2"],
    "r": ["Rscript"],
    "crossmap": ["CrossMap", "plink2"],
    "genotypeharmonizer": ["GenotypeHarmonizer", "java"],
    "plink_bcftools": ["plink2", "bcftools", "bgzip"],
    "bcftools": ["bcftools", "bgzip"],
    "het": ["Rscript", "vcftools"],
    "eagle": ["eagle"],
    "minimac4": ["minimac4"],
    "vcftools": ["vcftools", "bgzip"],
}
local_images = {
    role: parse_uri(config["containers"][role]).uri_path
    for role in record_container_roles
    if workflow.use_singularity and is_local_file(config["containers"][role])
}
version_files = []
for role in record_container_roles:
    version_path = record_home / ".versions" / (role + ".tsv")
    version_files.append(version_path)

    rule:
        name:
            "record_versions_" + role
        input:
            script=Path(workflow.basedir) / "scripts/tool_versions.sh",
            image=[local_images[role]] if role in local_images else [],
        output:
            temp(version_path),
        container:
            config["containers"][role]
        params:
            tools=probe_tools[role],
            use_container=workflow.use_singularity,
        shell:
            "bash {input.script:q} {params.tools:q} > {output:q}"


rule input_run_identity:
    input:
        files=[value[0] for value in record_inputs.values()],
        versions=version_files,
        local_images=list(local_images.values()),
    output:
        identity=temp(record_home / ".run_inputs.json"),
        header=temp(record_home / ".run_header.txt"),
    params:
        mode="identity",
        containerized=workflow.use_singularity,
        local_images=local_images,
        workflow_name=record_workflow,
        labels=list(record_inputs),
        kinds=[value[1] for value in record_inputs.values()],
        settings=record_settings,
        containers={role: config["containers"][role] for role in record_container_roles},
    script:
        "../scripts/run_record.py"
