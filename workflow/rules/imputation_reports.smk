reports = out_dir / "qc"
collect = out_dir / "qc_collect"


rule keep_imputation_reports:
    input:
        het=rules.het.output.het,
        het_failed=rules.het.output.inds,
    output:
        het=reports / "vcftools/{ancestry}_het.het",
        het_failed=reports / "filter_het/{ancestry}_het_failed.inds",
    log:
        logs / "qc/keep_imputation_reports_{ancestry}.log",
    script:
        "../scripts/keep_reports.py"


rule keep_minimac_info:
    input:
        infos=lambda w: expand(
            out_dir / "minimac_imputed/{ancestry}_chr{chr}.info",
            ancestry=w.ancestry,
            chr=chromosomes,
        ),
    output:
        info=reports / "minimac4/{ancestry}.info.gz",
        n_sites=temp(collect / "{ancestry}/minimac_sites.txt"),
    log:
        logs / "qc/keep_minimac_info_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    params:
        n_files=lambda w, input: len(input.infos),
    shell:
        """
        exec 2>{log}
        first=1
        for info in {input.infos}; do
            if [[ $first == 1 ]]; then
                cat "$info"
                first=0
            else
                tail -n +2 "$info"
            fi
        done | bgzip -c >{output.info}
        echo $(($(cat {input.infos} | wc -l) - {params.n_files})) >{output.n_sites}
        """


rule actual_phasing_outcomes:
    input:
        offered=out_dir / "split_by_chr/cohort_chr_{chr}.vcf.gz",
        phased=out_dir / "eagle_prephasing/cohort_chr{chr}_phased.vcf.gz",
        match=rules.measured_chromosome.output.ledger,
    output:
        sites=reports / "chr{chr}.phasing_outcomes.tsv.gz",
        order=temp(collect / "chr{chr}.sample_order.txt"),
        counts=temp(collect / "chr{chr}.counts.tsv"),
    params:
        mode="chromosome",
    script:
        "../scripts/phasing_outcomes.py"


rule cohort_phasing_outcomes:
    input:
        orders=expand(rules.actual_phasing_outcomes.output.order, chr=chromosomes),
        counts=expand(rules.actual_phasing_outcomes.output.counts, chr=chromosomes),
        minimac=collect / "cohort/minimac_sites.txt",
        psam=post_qc_plink / "post_qc.psam",
        mapping=config["deps"]["id_map"],
        selection=out_dir / "qc/phasing_site_selection.tsv.gz",
    output:
        samples=reports / "arrays.imputation.phasing.tsv",
        funnel=reports / "site_funnel.imputation.tsv",
    params:
        mode="cohort",
    script:
        "../scripts/phasing_outcomes.py"
