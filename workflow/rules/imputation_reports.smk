# Reports and counts of the imputation workflow, under <outs.results>/qc/.
#
# Tier 1 keeps files the tools already write, under qc/<tool>/ with the tool's
# own names: CrossMap's list of probe sets it could not lift, GenotypeHarmonizer's
# log of what it did to each probe set and its list of id updates, the
# heterozygosity rates of each array (vcftools --het) with the list of
# outliers that filter_het.R writes, and Minimac's per-site accuracy and
# frequency (.info), joined over the chromosomes of each ancestry group.
#
# Tier 2 counts what each step did, from the step's own files, and writes
# four tables (see the README, "QC reports"): the sites in and out of every
# step, the values each probe set met at the site filter with its fate there
# and at phasing, the probe sets each earlier step removed, and the sample
# order of the phasing files.
#
# Nothing here changes an output of the workflow. Each rule only reads files
# the steps write, before Snakemake deletes them as temporary files. Rules that
# run only Python in the Snakemake environment are local; the two that run a
# tool (bcftools, bgzip) run in the bcftools images.

reports = out_dir / "qc"
collect = out_dir / "qc_collect"


localrules:
    keep_imputation_reports,
    collect_group_qc,
    count_merged_steps,
    write_qc_tables,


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


# The values the site filter of filter_preimpute_vcf reads, for every record
# it reads, and the verdict of each of its three tests. The stream is the
# rule's own: the same input, the same statistics file of the unrelated
# arrays, transferred with the same bcftools annotate, in the same bcftools
# image. Each test is written as a soft filter, with the clause of the
# filter's keep expression, so a record fails a test here exactly when the
# filter would fail it. AC and AN are transferred beside HWE and MAF from the
# same statistics record, and NS (arrays with a call) is filled over every
# array of the group, so the missing share is (arrays - NS) / arrays.
# collect_group_qc checks that the records passing every test, less those
# the filter's later steps remove, are the filter's output.
rule qc_site_filter_values:
    input:
        harmonised=rules.plink_to_vcf.output.vcf,
        vcf=rules.filter_preimpute_vcf.input.vcf,
        index=rules.filter_preimpute_vcf.input.index,
        unrel_tagged_vcf=rules.filter_preimpute_vcf.output.unrel_tagged_vcf,
        unrel_tagged_index=rules.filter_preimpute_vcf.output.unrel_tagged_index,
        batch_samples=rules.filter_preimpute_vcf.output.batch_samples,
        stats_samples=rules.filter_preimpute_vcf.output.stats_samples,
        filtered_vcf=rules.filter_preimpute_vcf.output.filtered_vcf,
    output:
        harmonised_sites=temp(collect / "{ancestry}/harmonised_sites.tsv"),
        values=temp(collect / "{ancestry}/filter_values.tsv"),
        filtered_sites=temp(collect / "{ancestry}/filtered_sites.tsv"),
        group=temp(collect / "{ancestry}/filter_group.tsv"),
    log:
        logs / "qc/qc_site_filter_values_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    params:
        maf=config["params"]["pre_maf"],
        missing=config["params"]["snp_missing_pct"],
        hwe=config["params"]["snp_hwe"],
        min_stats=int(config["params"].get("min_stats_samples", 50)),
    shell:
        """
        export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"
        exec 2>{log}
        sites='%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n'
        bcftools query -f "$sites" {input.harmonised} >{output.harmonised_sites}
        bcftools query -f "$sites" {input.filtered_vcf} >{output.filtered_sites}

        # The branch filter_preimpute_vcf takes for this group
        n_arrays=$(wc -l <{input.batch_samples})
        n_stats=$(wc -l <{input.stats_samples})
        if [[ "$n_stats" -ge {params.min_stats} ]]; then
            status=computed
            bcftools annotate -a {input.unrel_tagged_vcf} \
                -c INFO/HWE,INFO/MAF,INFO/AC,INFO/AN {input.vcf} \
                | bcftools +fill-tags -- -t NS \
                | bcftools filter -m+ -s fail_hwe -i 'INFO/HWE > {params.hwe}' \
                | bcftools filter -m+ -s fail_missing -i 'F_MISSING < {params.missing}' \
                | bcftools filter -m+ -s fail_maf -i 'MAF[0] > {params.maf}' \
                | bcftools query \
                    -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/HWE\\t%INFO/MAF\\t%INFO/AC\\t%INFO/AN\\t%INFO/NS\\t%FILTER\\n' \
                    >{output.values}
        else
            status=too_few_unrelated_arrays
            bcftools +fill-tags {input.vcf} -- -t NS \
                | bcftools filter -m+ -s fail_missing -i 'F_MISSING < {params.missing}' \
                | bcftools query \
                    -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t.\\t.\\t.\\t.\\t%INFO/NS\\t%FILTER\\n' \
                    >{output.values}
        fi
        printf 'n_arrays\\t%s\\nn_unrelated_arrays\\t%s\\nunrelated_stats_status\\t%s\\n' \
            "$n_arrays" "$n_stats" "$status" >{output.group}
        """


rule collect_group_qc:
    input:
        post_qc_pvar=post_qc_plink / "post_qc.pvar",
        subset_pvar=rules.subset_plink_by_ancestry.output.pvar,
        crossmap_bim=rules.crossmap.output.bim,
        crossmap_unmap=rules.keep_imputation_reports.output.unmap,
        sorted_bim=rules.sort_bed.output.bim,
        harmonized_bim=rules.harmonize_hg38.output.bim,
        id_updates=rules.keep_imputation_reports.output.id_updates,
        snp_log=rules.keep_imputation_reports.output.snp_log,
        harmonised_sites=rules.qc_site_filter_values.output.harmonised_sites,
        harmonised_csi=rules.plink_to_vcf.output.index,
        filter_values=rules.qc_site_filter_values.output.values,
        filter_group=rules.qc_site_filter_values.output.group,
        filtered_sites=rules.qc_site_filter_values.output.filtered_sites,
        fixref_csi=rules.vcf_fixref_hg38.output.index,
        filtered_csi=rules.filter_preimpute_vcf.output.filtered_index,
        het_filtered_csi=rules.het_filter.output.index,
        split_vcfs=lambda w: expand(
            out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz",
            ancestry=w.ancestry,
            chr=chromosomes,
        ),
        split_csis=lambda w: expand(
            out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz.csi",
            ancestry=w.ancestry,
            chr=chromosomes,
        ),
        phased_vcfs=lambda w: expand(
            out_dir / "eagle_prephasing/{ancestry}_chr{chr}_phased.vcf.gz",
            ancestry=w.ancestry,
            chr=chromosomes,
        ),
        int2chr=config["refs"]["int2chr"],
        id_map=config["deps"]["id_map"],
    output:
        removed=temp(collect / "{ancestry}/removed.tsv"),
        probes=temp(collect / "{ancestry}/probes.tsv"),
        samples=temp(collect / "{ancestry}/samples.tsv"),
        funnel=temp(collect / "{ancestry}/funnel.tsv"),
    log:
        logs / "qc/collect_group_qc_{ancestry}.log",
    params:
        chromosomes=chromosomes,
    script:
        "../scripts/collect_group_qc.py"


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


rule count_merged_steps:
    input:
        restored_csi=rules.restore_vcf_header.output.idx,
        reinserted_csi=rules.reinsert_XY.output.index,
        maf_r2_csi=rules.filter_maf_r2.output.idx,
        exons_vcf=rules.filter_exons_indels.output.vcf,
        final_csi=rules.rename_chromosomes.output.index,
    output:
        temp(collect / "merged_steps.tsv"),
    log:
        logs / "qc/count_merged_steps.log",
    script:
        "../scripts/count_merged_steps.py"


rule write_qc_tables:
    input:
        funnel=expand(collect / "{ancestry}/funnel.tsv", ancestry=ancestry_subsets),
        minimac=expand(
            collect / "{ancestry}/minimac_sites.txt", ancestry=ancestry_subsets
        ),
        probes=expand(collect / "{ancestry}/probes.tsv", ancestry=ancestry_subsets),
        removed=expand(collect / "{ancestry}/removed.tsv", ancestry=ancestry_subsets),
        samples=expand(collect / "{ancestry}/samples.tsv", ancestry=ancestry_subsets),
        merged_steps=rules.count_merged_steps.output[0],
        dictionary=Path(workflow.basedir) / "schemas/qc_columns.tsv",
    output:
        site_funnel=reports / "site_funnel.imputation.tsv",
        probeset_groups=reports / "probeset_groups.imputation.tsv.gz",
        removed=reports / "probeset_groups.imputation.removed.tsv.gz",
        arrays_phasing=reports / "arrays.imputation.phasing.tsv",
    log:
        logs / "qc/write_qc_tables.log",
    script:
        "../scripts/write_qc_tables.py"
