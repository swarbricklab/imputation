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


