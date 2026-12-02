# Reports of the QC workflow, kept under <outs.post_qc_plink>/qc/<tool>/ with
# the tool's own file names: plink2's per-array missingness (.smiss) and its
# list of the arrays --mind removed, plink's sex statistic (.sexcheck), the
# principal-component scores of the arrays and of the 1000 Genomes reference
# from the ancestry projection, and KING's kinship table with its kept and
# left-out lists. Each is a file a tool writes anyway: this rule copies it
# before Snakemake deletes it as a temporary file, or, for the kinship files,
# into the folder a consumer tracks. Nothing here changes an output of the
# workflow. The rule runs only Python in the Snakemake environment, so it is
# local.

qc_reports = final / "qc"


localrules:
    keep_qc_reports,


rule keep_qc_reports:
    input:
        smiss=rules.calculate_missingness.output.smiss,
        psam=rules.indiv_missingness.output.psam,
        sexcheck=rules.check_sex.output.sexcheck,
        scores=rules.pca_project.output.projected_scores,
        scores_1000g=rules.pca_project.output.projected_1000g_scores,
        kin0=rules.relatedness_check.output.kin0,
        king_in=rules.relatedness_check.output.in_id,
        king_out=rules.relatedness_check.output.remove_id,
    output:
        smiss=qc_reports / "plink2/sample_missingness.smiss",
        mindrem=qc_reports / "plink2/indiv_missingness.mindrem.id",
        sexcheck=qc_reports / "plink/check_sex.sexcheck",
        scores=qc_reports / "plink2/final_subset_pruned_data_pcs.sscore",
        scores_1000g=qc_reports / "plink2/subset_pruned_1000g_pcs_projected.sscore",
        kin0=qc_reports / "plink2/relatedness_check.kin0",
        king_in=qc_reports / "plink2/relatedness_check.king.cutoff.in.id",
        king_out=qc_reports / "plink2/relatedness_check.king.cutoff.out.id",
    log:
        logs / "keep_qc_reports.log",
    params:
        # plink2 --mind writes this list beside its output only when it removes
        # an array; the kept file then holds plink2's header line alone
        optional=lambda w, input: {"mindrem": pfx(input.psam, ".psam") + ".mindrem.id"},
    script:
        "../scripts/keep_reports.py"


rule write_array_sex_qc:
    input:
        psam=config["deps"]["input_psam"],
        id_map=config["deps"]["id_map"],
        sexcheck=rules.keep_qc_reports.output.sexcheck,
        survivors=rules.indiv_missingness.output.psam,
    output:
        qc_reports / "arrays.imputation_qc.tsv",
    script:
        "../scripts/write_array_sex_qc.py"
