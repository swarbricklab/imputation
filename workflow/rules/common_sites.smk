rule phasing_populations:
    input:
        psam=post_qc_plink / "post_qc.psam",
        unrelated=post_qc_plink / "unrelated_sample_ids.txt",
        id_map=config["deps"]["id_map"],
        reference=[config["deps"]["reference_arrays"]] if config["deps"].get("reference_arrays") else [],
        pairs=[config["deps"].get("kinship_pairs", post_qc_plink / "qc/plink2/relatedness_check.kin0")] if config["deps"].get("reference_arrays") else [],
    params:
        cutoff=config["params"].get("kinship_cutoff", 0.0884),
    output:
        groups=out_dir / "qc/phasing_population_members.tsv",
        manifest=out_dir / "qc/phasing_populations.tsv",
    script:
        "../scripts/phasing_samples.py"


rule select_common_sites:
    input:
        vcf=out_dir / "vcf_fixref_hg38/cohort_fixref_hg38.vcf.gz",
        groups=rules.phasing_populations.output.groups,
        manifest=rules.phasing_populations.output.manifest,
        script=Path(workflow.basedir) / "scripts/select_common_sites.py",
    output:
        vcf=temp(out_dir / "common_sites/cohort.vcf.gz"),
        index=temp(out_dir / "common_sites/cohort.vcf.gz.csi"),
        ledger=out_dir / "qc/phasing_site_selection.tsv.gz",
    params:
        missing=config["params"]["snp_missing_pct"],
        hwe=config["params"]["snp_hwe"],
        minimum=config["params"].get("min_stats_samples", 50),
        denominator=config["params"].get("missingness_population", "ALL"),
        unobserved=int(config["params"].get("exclude_unobserved_allele", True)),
    container:
        config["containers"]["bcftools"]
    shell:
        """
        export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"
        bcftools view -m2 -M2 {input.vcf:q} -Ou             | bcftools +fill-tags -Ov -- -S {input.groups:q} -t AN,AC,NS,HWE             | python3 {input.script:q} --manifest {input.manifest:q} --ledger {output.ledger:q}                 --missing {params.missing} --hwe {params.hwe} --minimum {params.minimum}                 --denominator {params.denominator:q} --unobserved {params.unobserved}             | bcftools norm -d exact -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        """


rule haplotype_stats:
    input:
        vcf=out_dir / "minimac_imputed/cohort_chr{chr}.dose.vcf.gz",
        groups=rules.phasing_populations.output.groups,
        manifest=rules.phasing_populations.output.manifest,
    output:
        tsv=out_dir / "qc/minimac4/chr{chr}.haplotype_stats.tsv.gz",
        header=out_dir / "qc/minimac4/chr{chr}.haplotype_stats.hdr",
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
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        gzip -cd {input.stats:q} | bgzip -c >"$tmp/stats.tsv.gz"
        tabix -s1 -b2 -e2 "$tmp/stats.tsv.gz"
        columns=$(gzip -cd {input.stats:q} | awk 'NR==1 {{s="CHROM,POS,REF,ALT"; for(i=5;i<=NF;i++)s=s ",INFO/" $i; print s}}')
        bcftools annotate -a "$tmp/stats.tsv.gz" -h {input.header:q} -c "$columns" {input.vcf:q} -Oz -o {output.vcf:q}
        """
