# Shared by both workflows, after each workflow sets record_workflow.
import subprocess
from snakemake.common import is_local_file, parse_uri


def module_revision():
    """The module's commit and whether a tracked file differs from it."""
    root = Path(workflow.basedir).parent.resolve()
    unread = {"git_commit": None, "git_dirty": None}
    try:
        checkout = subprocess.check_output(
            ["git", "-C", root, "rev-parse", "--show-toplevel"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except FileNotFoundError:
        return dict(unread, git_commit_status="git_unavailable")
    except subprocess.CalledProcessError:
        return dict(unread, git_commit_status="not_a_git_checkout")
    if Path(checkout).resolve() != root:
        return dict(unread, git_commit_status="not_a_git_checkout")
    changed = subprocess.check_output(
        ["git", "-C", root, "status", "--porcelain", "--untracked-files=no"], text=True
    )
    return {
        "git_commit": subprocess.check_output(
            ["git", "-C", root, "rev-parse", "HEAD"], text=True
        ).strip(),
        "git_commit_status": "read",
        "git_dirty": bool(changed.strip()),
    }


# The parameters the rules read, with the default each rule applies. They are
# written back into config["params"], so a rule and the run record read one
# value. Only these enter run_id; a key no rule reads is listed as ignored.
given_params = dict(config["params"])
if record_workflow == "qc":
    run_params = {
        key: given_params[key]
        for key in (
            "indiv_missingness_mind",
            "ld_prune",
            "king_cutoff",
            "king_table_cutoff",
            "king_duplicate_cutoff",
        )
    }
else:
    run_params = {
        key: given_params[key]
        for key in (
            "pre_maf",
            "snp_missing_pct",
            "snp_hwe",
            "chunk_length",
            "impute_format",
            "post_maf",
            "post_r2",
        )
    }
    run_params.update(
        chromosomes=chromosomes,
        min_stats_samples=int(given_params.get("min_stats_samples", 50)),
        het_remove_outliers=bool(given_params.get("het_remove_outliers", False)),
        phasing_batch=given_params.get("phasing_batch", "joint"),
        missingness_population=given_params.get("missingness_population", "ALL"),
        exclude_unobserved_allele=bool(
            given_params.get("exclude_unobserved_allele", True)
        ),
        min_r2_arrays=max(2, int(given_params.get("min_r2_arrays", 2))),
    )
    # minimac_imputation adds HDS for the joint batch.
    run_params["impute_format"] = ",".join(
        dict.fromkeys(
            run_params["impute_format"].split(",")
            + (["HDS"] if run_params["phasing_batch"] == "joint" else [])
        )
    )
    if config["deps"].get("reference_arrays"):
        run_params["kinship_cutoff"] = given_params.get("kinship_cutoff")
        run_params["kinship_table_floor"] = given_params.get("kinship_table_floor")
ignored_keys = sorted(set(given_params) - set(run_params))
config["params"].update(
    {key: value for key, value in run_params.items() if value is not None}
)


record_home = (final if record_workflow == "qc" else out_dir) / "qc"
record_inputs = {
    "input_vcf": (config["deps"]["input_vcf"], "vcf"),
    "id_map": (config["deps"]["id_map"], "rows"),
}
record_settings = dict(run_params)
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
            # Only the values phasing_populations reads from QC's record.
            record_inputs["kinship_qc_record"] = (
                post_qc_plink / "qc/run.json",
                "qc_kinship",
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
        # QC's record holds its module commit, so its time is not a reason to rerun.
        files=[
            ancient(path) if kind == "qc_kinship" else path
            for path, kind in record_inputs.values()
        ],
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
        ignored_keys=ignored_keys,
        containers={role: config["containers"][role] for role in record_container_roles},
    script:
        "../scripts/run_record.py"
