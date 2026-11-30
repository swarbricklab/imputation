# Reports of the imputation workflow, under <outs.results>/qc/.
#
# Files the tools already write are kept under qc/<tool>/ with the tool's own
# names: CrossMap's list of probe sets it could not lift, GenotypeHarmonizer's
# log of what it did to each probe set and its list of id updates, the
# heterozygosity rates of each array (vcftools --het) with the list of
# outliers that filter_het.R writes, and Minimac's per-site accuracy and
# frequency (.info), joined over the chromosomes of each ancestry group.
#
# Nothing here changes an output of the workflow. Each rule only reads files
# the steps write, before Snakemake deletes them as temporary files. The rule
# that runs only Python in the Snakemake environment is local; the one that
# runs bgzip runs in the bcftools image.

reports = out_dir / "qc"
collect = out_dir / "qc_collect"


localrules:
    keep_imputation_reports,


rule keep_imputation_reports:
    input:
        unmap=rules.crossmap.output.unmap,
        snp_log=rules.harmonize_hg38.log.snp_log,
        id_updates=rules.harmonize_hg38.output.updates,
        het=rules.het.output.het,
        het_failed=rules.het.output.inds,
    output:
        unmap=reports / "crossmap/{ancestry}_crossmap_output.bed.unmap",
        snp_log=reports / "genotypeharmonizer/{ancestry}_snpLog.log.gz",
        id_updates=reports / "genotypeharmonizer/{ancestry}_idUpdates.txt.gz",
        het=reports / "vcftools/{ancestry}_het.het",
        het_failed=reports / "filter_het/{ancestry}_het_failed.inds",
    log:
        logs / "qc/keep_imputation_reports_{ancestry}.log",
    script:
        "../scripts/keep_reports.py"


# Minimac writes one .info file per chromosome. They are joined per group in
# chromosome order under one header and compressed with bgzip, whose output
# holds no time stamp or name, so a rerun writes the same bytes.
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
