rule het:
    input:
        vcf=rules.select_common_sites.output.vcf,
        psam=post_qc_plink / "post_qc.psam",
        group_script=Path(workflow.basedir) / "scripts/het_by_group.sh",
    output:
        tmp_vcf=temp(out_dir / "het/{ancestry}_filtered_temp.vcf"),
        inds=temp(out_dir / "het/{ancestry}_het_failed.inds"),
        het=temp(out_dir / "het/{ancestry}_het.het"),
        passed=temp(out_dir / "het/{ancestry}_het_passed.inds"),
        passed_list=temp(out_dir / "het/{ancestry}_het_passed.txt"),
    log:
        logs / "het/het_{ancestry}.log",
    container:
        config["containers"]["het"]
    params:
        # A path inside the checkout, the same at every invocation.
        # workflow.source_path() named a copy in a runtime cache whose folder
        # changes at every invocation, so Snakemake saw a changed parameter and
        # planned this rule, and every rule after it, again over finished
        # outputs
        script=str(Path(workflow.basedir) / "scripts/filter_het.R"),
        het_pfx=lambda w, output: pfx(output.het, ".het"),
    # conda:
    #     "../envs/het.yaml"
    shell:
        """
        gunzip -c {input.vcf} \
            | sed 's/^##fileformat=VCFv4.3/##fileformat=VCFv4.2/' \
                >{output.tmp_vcf} 2>{log}
        bash {input.group_script:q} {output.tmp_vcf:q} {input.psam:q} {params.script:q} \
            {output.het:q} {output.inds:q} {output.passed:q} {output.passed_list:q} 2>>{log:q}
        """


rule het_filter:
    input:
        passed_list=out_dir / "het/{ancestry}_het_passed.txt",
        vcf=rules.select_common_sites.output.vcf,
    output:
        vcf=temp(out_dir / "het_filter/{ancestry}_het_filtered.vcf.gz"),
        index=temp(out_dir / "het_filter/{ancestry}_het_filtered.vcf.gz.csi"),
    log:
        logs / "het_filter/het_filter_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    params:
        # Whether to REMOVE heterozygosity-rate outliers (>±3 SD within ancestry).
        # Default False: outliers are still computed and listed (rule `het`; the
        # rates are kept in qc/vcftools/<group>_het.het and the outliers in
        # qc/filter_het/<group>_het_failed.inds), but ALL samples are kept. Low
        # heterozygosity is expected for tumour-derived genotypes (LOH), so
        # dropping those samples discards good donors -- harmful for
        # demultiplexing. Set het_remove_outliers: true to
        # restore the original sceQTL-Gen removing behaviour (blood/normal cohorts).
        remove_outliers=bool(config["params"].get("het_remove_outliers", False)),
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        if [ "{params.remove_outliers}" = "True" ]; then
            bcftools view -S {input.passed_list} {input.vcf} -Oz -o {output.vcf} 2>{log}
        else
            bcftools view {input.vcf} -Oz -o {output.vcf} 2>{log}
        fi

        #Index the output file
        bcftools index {output.vcf} 2>>{log}
        """


# With outliers kept (the default) het_filter would only copy the common-site
# file, so phasing reads that file and does not wait for het and the copy.
phasing_input = (
    rules.het_filter.output
    if bool(config["params"].get("het_remove_outliers", False))
    else rules.select_common_sites.output
)


rule split_by_chr:
    input:
        filtered_vcf=phasing_input.vcf,
        filtered_index=phasing_input.index,
    output:
        vcf=temp(out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz"),
        index=temp(out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz.csi"),
    log:
        logs / "split_by_chr/split_{ancestry}_chr{chr}.log",
    group:
        "phasing"
    container:
        config["containers"]["bcftools"]
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        bcftools view -r {wildcards.chr} {input.filtered_vcf} -Oz -o {output.vcf} 2>{log}
        bcftools index {output.vcf} 2>>{log}
        """


rule eagle_prephasing:
    input:
        vcf=rules.split_by_chr.output.vcf,
        index=rules.split_by_chr.output.index,
        map_file=config["refs"]["genetic_map"],
        phasing_file=Path(config["refs"]["phasing"]) / "chr{chr}.bcf",
    output:
        vcf=temp(out_dir / "eagle_prephasing/{ancestry}_chr{chr}_phased.vcf.gz"),
    log:
        logs / "eagle/eagle_prephasing_{ancestry}_chr{chr}.log",
    group:
        "phasing"
    container:
        config["containers"]["eagle"]
    params:
        out_pfx=lambda w, output: pfx(output.vcf, ".vcf.gz"),
    # Container-only: the image holds Eagle's upstream release (containers/eagle),
    # as bioconda's eagle2 build runs on one thread whatever --numThreads asks.
    shell:
        """
        eagle --vcfTarget={input.vcf} \
            --vcfRef={input.phasing_file} \
            --geneticMapFile={input.map_file} \
            --chrom={wildcards.chr} \
            --outPrefix={params.out_pfx} \
            --numThreads={resources.threads} \
            >{log} 2>&1
        """


rule minimac_imputation:
    input:
        vcf=out_dir / "eagle_prephasing/{ancestry}_chr{chr}_phased.vcf.gz",
        impute_file=config["refs"]["impute"] + "/chr{chr}.m3vcf.gz",
    output:
        vcf=temp(out_dir / "minimac_imputed/{ancestry}_chr{chr}.dose.vcf.gz"),
        info=temp(out_dir / "minimac_imputed/{ancestry}_chr{chr}.info"),
    log:
        logs / "minimac/minimac_{ancestry}_chr{chr}.log",
    container:
        config["containers"]["minimac4"]
    params:
        # On PATH inside the image (Minimac4 1.0.2 is not on bioconda; container-only).
        minimac4="minimac4",
        chunk_length=config["params"]["chunk_length"],
        impute_format=",".join(
            dict.fromkeys(config["params"]["impute_format"].split(",") + ["HDS"])
        ),
        out_pfx=lambda w, output: pfx(output.vcf, ".dose.vcf.gz"),
    shell:
        """
        {params.minimac4} --refHaps {input.impute_file} \
            --haps {input.vcf} \
            --prefix {params.out_pfx} \
            --format {params.impute_format} \
            --noPhoneHome \
            --cpus {resources.threads} \
            --ChunkLengthMb {params.chunk_length} \
            >{log} 2>&1
        """


rule combine_vcfs_ancestry:
    input:
        vcfs=lambda wildcards: expand(
            out_dir / "minimac_annotated/cohort_chr{chr}.vcf.gz",
            ancestry=wildcards.ancestry,
            chr=chromosomes,
        ),
    output:
        combined=temp(
            out_dir / "vcf_merged_by_ancestries/{ancestry}_imputed_hg38.vcf.gz"
        ),
    log:
        logs / "combine_vcfs_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    resources:
        threads=workflow.default_resources.parsed.get("threads", 1),
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        # Compression workers are additional to the calling thread.
        workers=$(({resources.threads} > 0 ? {resources.threads} - 1 : 0))
        bcftools concat --threads "$workers" -Oz {input.vcfs} >{output.combined} 2>{log}
        """


rule restore_vcf_header:
    input:
        vcf=out_dir / "vcf_merged_by_ancestries/cohort_imputed_hg38.vcf.gz",
        id_map=config["deps"]["id_map"],
    output:
        reheadered=temp(out_dir / "restore_header/imputed_hg38.vcf.gz"),
        idx=temp(out_dir / "restore_header/imputed_hg38.vcf.gz.csi"),
    log:
        logs / "restore_vcf_header.log",
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        awk -F'\t' '{{print $2 "\t" $1}}' {input.id_map} \
            | bcftools reheader -s - {input.vcf} -o {output.reheadered} \
                2>{log}
        bcftools index --threads $(({resources.threads} - 1)) {output.reheadered} 2>>{log}
        """
