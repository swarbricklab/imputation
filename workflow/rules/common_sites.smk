rule phasing_populations:
    input:
        psam=post_qc_plink / "post_qc.psam",
        unrelated=post_qc_plink / "unrelated_sample_ids.txt",
        id_map=config["deps"]["id_map"],
        reference=(
            [config["deps"]["reference_arrays"]]
            if config["deps"].get("reference_arrays")
            else []
        ),
        pairs=(
            [
                config["deps"].get(
                    "kinship_pairs", post_qc_plink / "qc/plink2/relatedness_check.kin0"
                )
            ]
            if config["deps"].get("reference_arrays")
            else []
        ),
        # The cut-offs and the kinship digest are checked against QC's record.
        # The record also holds the module commit, so its time must not make
        # phasing stale; a changed kinship table still does.
        qc_record=(
            [ancient(post_qc_plink / "qc/run.json")]
            if config["deps"].get("reference_arrays")
            and "kinship_table_floor" not in config["params"]
            else []
        ),
    output:
        groups=out_dir / "qc/phasing_population_members.tsv",
        manifest=out_dir / "qc/phasing_populations.tsv",
    params:
        cutoff=config["params"].get("kinship_cutoff"),
        floor=config["params"].get("kinship_table_floor"),
    script:
        "../scripts/phasing_samples.py"


rule tag_common_sites:
    input:
        vcf=rules.combine_measured.output.vcf,
        groups=rules.phasing_populations.output.groups,
    output:
        temp(out_dir / "common_sites/tagged.vcf.gz"),
    group:
        "common_sites"
    container:
        config["containers"]["bcftools"]
    shell:
        """
        export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"
        bcftools view -m2 -M2 {input.vcf:q} -Ou | bcftools +fill-tags -Oz -o {output:q} -- -S {input.groups:q} -t AN,AC,NS,HWE
        """


rule score_common_sites:
    input:
        vcf=rules.tag_common_sites.output[0],
        manifest=rules.phasing_populations.output.manifest,
    output:
        vcf=temp(out_dir / "common_sites/qualified.vcf.gz"),
        ledger=out_dir / "qc/phasing_site_selection.tsv.gz",
        group_ledger=out_dir / "qc/phasing_reference_tests.tsv.gz",
    group:
        "common_sites"
    params:
        missing=config["params"]["snp_missing_pct"],
        hwe=config["params"]["snp_hwe"],
        minimum=config["params"].get("min_stats_samples", 50),
        denominator=config["params"].get("missingness_population", "ALL"),
        unobserved=int(config["params"].get("exclude_unobserved_allele", True)),
    script:
        "../scripts/select_common_sites.py"


rule select_common_sites:
    input:
        rules.score_common_sites.output.vcf,
    output:
        vcf=temp(out_dir / "common_sites/cohort.vcf.gz"),
        index=temp(out_dir / "common_sites/cohort.vcf.gz.csi"),
    group:
        "common_sites"
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools norm -d exact -Oz -o {output.vcf:q} {input:q}
        bcftools index {output.vcf:q}
        """


rule modeling_samples:
    input:
        psam=post_qc_plink / "post_qc.psam",
        mapping=config["deps"]["id_map"],
        passed=out_dir / "het/cohort_het_passed.txt",
    output:
        out_dir / "qc/modeling_samples.tsv",
    params:
        remove_outliers=config["params"].get("het_remove_outliers", False),
    script:
        "../scripts/modeling_samples.py"


rule haplotype_stats:
    input:
        vcf=out_dir / "minimac_imputed/cohort_chr{chr}.dose.vcf.gz",
        model_samples=rules.modeling_samples.output[0],
        groups=rules.phasing_populations.output.groups,
        manifest=rules.phasing_populations.output.manifest,
    output:
        tsv=out_dir / "qc/minimac4/chr{chr}.haplotype_stats.tsv.gz",
        header=out_dir / "qc/minimac4/chr{chr}.haplotype_stats.hdr",
    group:
        "haplotype_stats"
    params:
        minimum=max(2, int(config["params"].get("min_r2_arrays", 2))),
    script:
        "../scripts/haplotype_stats.py"


rule annotate_haplotype_stats:
    input:
        vcf=out_dir / "minimac_imputed/cohort_chr{chr}.dose.vcf.gz",
        stats=rules.haplotype_stats.output.tsv,
        header=rules.haplotype_stats.output.header,
    output:
        vcf=temp(out_dir / "minimac_annotated/cohort_chr{chr}.vcf.gz"),
    group:
        "haplotype_stats"
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        gzip -cd {input.stats:q} | bgzip -c >"$tmp/stats.tsv.gz"
        tabix -s1 -b2 -e2 "$tmp/stats.tsv.gz"
        # A table column without a line in the header stays in the table and is
        # skipped ("-") when the VCF is annotated.
        columns=$(tabix -H "$tmp/stats.tsv.gz" | awk -F '\\t' -v hdr={input.header:q} 'BEGIN{{while ((getline line < hdr) > 0) if (split(line, f, /[=,]/) > 2 && f[1] == "##INFO") keep[f[3]]=1}} {{s="CHROM,POS,REF,ALT"; for (i=5; i<=NF; i++) s=s "," (($i in keep) ? "INFO/" $i : "-"); print s}}')
        # annotate reads the Minimac file in one pass: only the table needs an index.
        # HDS has been read by haplotype_stats, and no later step reads it.
        bcftools annotate --threads $(({resources.threads} - 1)) -x FORMAT/HDS -a "$tmp/stats.tsv.gz" -h {input.header:q} -c "$columns" {input.vcf:q} -Oz -o {output.vcf:q}
        """
