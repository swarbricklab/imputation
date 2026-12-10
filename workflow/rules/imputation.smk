rule subset_psam_by_ancestry:
    input:
        psam=post_qc_plink / "post_qc.psam",
    output:
        keep=temp(out_dir / "subset_ancestry/{ancestry}_individuals.psam"),
    log:
        logs / "subset_psam_by_ancestry/subset_{ancestry}.log",
    params:
        joint=int(joint_batch),
    shell:
        """
        # Keep the rows whose Provided_Ancestry column, found by its header
        # name, equals the group. A match anywhere in the row would also keep
        # an array of another group whose id contains the group's code. Like
        # the grep this replaces, it fails when no row matches
        awk -F'\t' -v joint={params.joint} -v group={wildcards.ancestry:q} '
            NR == 1 {{for (i = 1; i <= NF; i++) if ($i == "Provided_Ancestry") col = i; next}}
            col && (joint || $col == group) {{print; n++}}
            END {{exit (n == 0)}}
        ' {input.psam} >{output.keep} 2>{log}
        """


rule subset_plink_by_ancestry:
    input:
        keep=out_dir / "subset_ancestry/{ancestry}_individuals.psam",
        pgen=post_qc_plink / "post_qc.pgen",
        psam=post_qc_plink / "post_qc.psam",
        pvar=post_qc_plink / "post_qc.pvar",
    output:
        pgen=temp(out_dir / "subset_ancestry/{ancestry}_subset.pgen"),
        psam=temp(out_dir / "subset_ancestry/{ancestry}_subset.psam"),
        pvar=temp(out_dir / "subset_ancestry/{ancestry}_subset.pvar"),
    log:
        logs / "subset_plink_by_ancestry/subset_{ancestry}.log",
    container:
        config["containers"]["crossmap"]
    params:
        in_pfx=lambda w, input: pfx(input.pgen, ".pgen"),
        out_pfx=lambda w, output: pfx(output.pgen, ".pgen"),
    # conda:
    #     "../envs/crossmap.yaml"
    shell:
        """
        plink2 --threads {threads} \
            --pfile {params.in_pfx} \
            --keep {input.keep} \
            --max-alleles 2 \
            --make-pgen 'psam-cols=fid,parents,sex,phenos' \
            --out {params.out_pfx}
        mv {params.out_pfx}.log {log}
        """


# Converts BIM to BED and converts the BED file via CrossMap.
# Finds excluded SNPs and removes them from the original plink file.
# Then replaces the BIM with CrossMap's output.
rule crossmap:
    input:
        pgen=out_dir / "subset_ancestry/{ancestry}_subset.pgen",
        psam=out_dir / "subset_ancestry/{ancestry}_subset.psam",
        pvar=out_dir / "subset_ancestry/{ancestry}_subset.pvar",
    output:
        bed=temp(out_dir / "crossmapped/{ancestry}_crossmapped_plink.bed"),
        bim=temp(out_dir / "crossmapped/{ancestry}_crossmapped_plink.bim"),
        fam=temp(out_dir / "crossmapped/{ancestry}_crossmapped_plink.fam"),
        inbed=temp(out_dir / "crossmapped/{ancestry}_crossmap_input.bed"),
        outbed=temp(out_dir / "crossmapped/{ancestry}_crossmap_output.bed"),
        excluded_ids=temp(out_dir / "crossmapped/{ancestry}_excluded_ids.txt"),
        unmap=temp(out_dir / "crossmapped/{ancestry}_crossmap_output.bed.unmap"),
    # conda:
    #     "../envs/crossmap.yaml"
    log:
        logs / "crossmap/crossmap_{ancestry}.log",
    container:
        config["containers"]["crossmap"]
    params:
        chain_file=config["refs"]["chain"],
        in_pfx=lambda w, input: pfx(input.pgen, ".pgen"),
        out_pfx=lambda w, output: pfx(output.bed, ".bed"),
    shell:
        """
        awk 'BEGIN{{FS=OFS="\t"}}{{print $1,$2,$2+1,$3,$4,$5}}' {input.pvar} >{output.inbed}
        CrossMap.py bed {params.chain_file} {output.inbed} {output.outbed}
        awk '{{print $4}}' {output.outbed}.unmap >{output.excluded_ids}

        plink2 --pfile {params.in_pfx} \
            --exclude {output.excluded_ids} \
            --make-bed \
            --output-chr MT \
            --out {params.out_pfx}
        mv {params.out_pfx}.log {log}

        awk -F'\t' 'BEGIN {{OFS=FS}} {{print $1,$4,0,$2,$6,$5}}' {output.outbed} >{output.bim}
        """


rule sort_bed:
    input:
        bed=out_dir / "crossmapped/{ancestry}_crossmapped_plink.bed",
        bim=out_dir / "crossmapped/{ancestry}_crossmapped_plink.bim",
        fam=out_dir / "crossmapped/{ancestry}_crossmapped_plink.fam",
    output:
        bed=temp(out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.bed"),
        bim=temp(out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.bim"),
        fam=temp(out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.fam"),
    log:
        logs / "sort_bed/sort_bed_{ancestry}.log",
    container:
        config["containers"]["plink"]
    params:
        in_pfx=lambda w, input: pfx(input.bed, ".bed"),
        out_pfx=lambda w, output: pfx(output.bed, ".bed"),
    # conda:
    #     "../envs/plink.yaml"
    shell:
        """
        plink2 --bfile {params.in_pfx} \
            --make-bed \
            --max-alleles 2 \
            --output-chr MT \
            --out {params.out_pfx}
        mv {params.out_pfx}.log {log}
        """


rule harmonize_hg38:
    input:
        bed=out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.bed",
        bim=out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.bim",
        fam=out_dir / "crossmapped_sorted/{ancestry}_crossmapped_sorted.fam",
        vcf=config["refs"]["vcf"],
        index=config["refs"]["vcf"] + ".tbi",
    output:
        bed=temp(out_dir / "harmonize_hg38/{ancestry}.bed"),
        bim=temp(out_dir / "harmonize_hg38/{ancestry}.bim"),
        fam=temp(out_dir / "harmonize_hg38/{ancestry}.fam"),
        updates=temp(out_dir / "harmonize_hg38/{ancestry}_idUpdates.txt"),
    log:
        harmonizer=logs / "harmonize_hg38/harmonize_hg38_{ancestry}.log",
        snp_log=logs / "harmonize_hg38/snpLog_{ancestry}.log",
    container:
        config["containers"]["genotypeharmonizer"]
    params:
        # In-image path (GenotypeHarmonizer is not on bioconda; container-only).
        jar="/opt/GenotypeHarmonizer-1.4.23/GenotypeHarmonizer.jar",
        in_pfx=lambda w, input: pfx(input.bed, ".bed"),
        out_pfx=lambda w, output: pfx(output.bed, ".bed"),
    shell:
        """
        java -Xmx{resources.java_mem}g -jar {params.jar} --input {params.in_pfx} \
            --inputType PLINK_BED \
            --ref {input.vcf} \
            --refType VCF \
            --update-id \
            --output {params.out_pfx}
        mv $(dirname {output.bed})/{wildcards.ancestry}.log {log.harmonizer}
        mv $(dirname {output.bed})/{wildcards.ancestry}_snpLog.log {log.snp_log}
        """


rule plink_to_vcf:
    input:
        bed=out_dir / "harmonize_hg38/{ancestry}.bed",
        bim=out_dir / "harmonize_hg38/{ancestry}.bim",
        fam=out_dir / "harmonize_hg38/{ancestry}.fam",
    output:
        vcf=temp(out_dir / "harmonize_hg38/{ancestry}_harmonised_hg38.vcf.gz"),
        index=temp(out_dir / "harmonize_hg38/{ancestry}_harmonised_hg38.vcf.gz.csi"),
    log:
        logs / "plink_to_vcf_{ancestry}.log",
    container:
        config["containers"]["plink_bcftools"]
    params:
        in_pfx=lambda w, input: pfx(input.bed, ".bed"),
        out_pfx=lambda w, output: pfx(output.vcf, ".vcf.gz"),
    # conda:
    #     "../envs/plink-bcftools.yaml"
    shell:
        """
        plink2 --bfile {params.in_pfx} \
            --recode vcf id-paste=iid \
            --chr 1-22 \
            --out {params.out_pfx}

        mv {params.out_pfx}.log {log}

        bgzip {params.out_pfx}.vcf
        bcftools index {output.vcf}
        """


rule vcf_fixref_hg38:
    input:
        fasta=config["refs"]["hg38_int_fa"],
        vcf=config["refs"]["vcf"],
        index=config["refs"]["vcf"] + ".tbi",
        data_vcf=out_dir / "harmonize_hg38/{ancestry}_harmonised_hg38.vcf.gz",
    output:
        vcf=temp(out_dir / "vcf_fixref_hg38/{ancestry}_fixref_hg38.vcf.gz"),
        index=temp(out_dir / "vcf_fixref_hg38/{ancestry}_fixref_hg38.vcf.gz.csi"),
    log:
        logs / "vcf_fixref_hg38/fixref_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        # Every command writes its messages to the log, the statistics of
        # +fixref among them. Snakemake's bash runs with pipefail, so a failure
        # anywhere in the pipe fails the rule
        exec 2>{log}
        bcftools +fixref {input.data_vcf} -- -f {input.fasta} -i {input.vcf} \
            | bcftools norm --check-ref x -f {input.fasta} -Oz -o {output.vcf}
        bcftools index {output.vcf}
        """


# HWE and MAF are computed on the cohort's unrelated subset only, so that a
# donor's repeat arrays are not counted twice. The per-site values are then
# copied onto the all-samples VCF with bcftools annotate (matched on
# CHROM/POS/REF/ALT), so every sample goes through the same variant filter
# and related samples stay in the output. F_MISSING is not a tag but
# evaluated from the genotypes at filter time, deliberately over all samples:
# missingness measures probe quality, and every array is an independent
# observation of it.
# Small batches: with fewer than min_stats_samples unrelated samples in the
# batch (including none), the HWE and MAF tests are skipped and only the
# missingness filter is applied. Group statistics mean little at that size,
# and "MAF > pre_maf" then mostly removes sites the few samples happen not to
# vary at (in a single-sample batch, every homozygous site), leaving too few
# measured sites to impute from. See the README ("Related samples") for the
# reasoning behind the default of 50. The cost: a probe that only misbehaves
# in a small batch is not caught there.
# Caveat: a site whose only minor-allele carriers sit outside the unrelated
# subset has subset MAF 0 and is dropped for everyone. Harmless while every
# excluded sample is a same-donor duplicate, but a true relative pair would
# lose its private variants.
rule filter_preimpute_vcf:
    input:
        vcf=out_dir / "vcf_fixref_hg38/{ancestry}_fixref_hg38.vcf.gz",
        # bcftools annotate reads the target through a synced reader, so the
        # target index is needed too, not just the annotation file's
        index=out_dir / "vcf_fixref_hg38/{ancestry}_fixref_hg38.vcf.gz.csi",
        unrelated=post_qc_plink / "unrelated_sample_ids.txt",
    output:
        batch_samples=temp(
            out_dir / "filter_preimpute_vcf/{ancestry}_batch_samples.txt"
        ),
        stats_samples=temp(
            out_dir / "filter_preimpute_vcf/{ancestry}_stats_samples.txt"
        ),
        unrel_tagged_vcf=temp(
            out_dir / "filter_preimpute_vcf/{ancestry}_unrelated_tagged.vcf.gz"
        ),
        unrel_tagged_index=temp(
            out_dir / "filter_preimpute_vcf/{ancestry}_unrelated_tagged.vcf.gz.csi"
        ),
        filtered_vcf=temp(out_dir / "filter_preimpute_vcf/{ancestry}_filtered.vcf.gz"),
        filtered_index=temp(
            out_dir / "filter_preimpute_vcf/{ancestry}_filtered.vcf.gz.csi"
        ),
    log:
        logs / "filter_preimpute_vcf/filter_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    params:
        maf=config["params"]["pre_maf"],
        missing=config["params"]["snp_missing_pct"],
        hwe=config["params"]["snp_hwe"],
        min_stats=int(config["params"].get("min_stats_samples", 50)),
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"

        #Restrict the cohort-wide unrelated keep-list to this ancestry batch.
        #The list can be short or empty: KING keeps one array per donor
        #cohort-wide, but ancestry is assigned per array, so a donor's kept
        #array can sit in another batch
        bcftools query -l {input.vcf} >{output.batch_samples}
        awk 'NR==FNR {{keep[$1]; next}} ($1 in keep)' {input.unrelated} {output.batch_samples} >{output.stats_samples}
        n_stats=$(wc -l <{output.stats_samples})
        echo "$n_stats of $(wc -l <{output.batch_samples}) samples available for variant statistics" >{log}

        if [[ "$n_stats" -ge {params.min_stats} ]]; then
            #Add tags, computed over the unrelated subset only; the genotypes are
            #then dropped (-G) because annotate below only reads the INFO column
            bcftools view -S {output.stats_samples} {input.vcf} 2>>{log} \
                | bcftools +fill-tags 2>>{log} \
                | bcftools view -G -Oz -o {output.unrel_tagged_vcf} 2>>{log}
            bcftools index {output.unrel_tagged_vcf} 2>>{log}

            #Transfer the unrelated-subset statistics onto the all-samples VCF and
            #filter non-HWE, poorly called and rare variants
            source_cmd=(bcftools annotate -a {output.unrel_tagged_vcf} -c INFO/HWE,INFO/MAF {input.vcf})
            keep_expr='INFO/HWE > {params.hwe} & F_MISSING < {params.missing} & MAF[0] > {params.maf}'
        else
            #Too few unrelated samples for group statistics: missingness only.
            #Said loudly, because it changes which sites this batch keeps
            echo "WARNING: fewer than {params.min_stats} unrelated samples in this batch; HWE and MAF filters skipped, missingness filter still applied" >>{log}
            touch {output.unrel_tagged_vcf} {output.unrel_tagged_index}
            source_cmd=(bcftools view {input.vcf})
            keep_expr='F_MISSING < {params.missing}'
        fi

        #Apply the variant filter to all samples, then drop variants with
        #abnormal alleles and duplicates. Every command of the pipe writes its
        #messages to the log
        "${{source_cmd[@]}}" 2>>{log} \
            | bcftools filter -i "$keep_expr" 2>>{log} \
            | bcftools filter -e 'REF="N" | REF="I" | REF="D"' 2>>{log} \
            | bcftools filter -e "ALT='.'" 2>>{log} \
            | bcftools norm -d all 2>>{log} \
            | bcftools norm -m+any 2>>{log} \
            | bcftools view -m2 -M2 -Oz -o {output.filtered_vcf} 2>>{log}

        #Index the output file
        bcftools index {output.filtered_vcf} 2>>{log}
        """


rule het:
    input:
        vcf=(
            rules.select_common_sites.output.vcf
            if joint_batch
            else out_dir / "filter_preimpute_vcf/{ancestry}_filtered.vcf.gz"
        ),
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
        joint=int(joint_batch),
        het_pfx=lambda w, output: pfx(output.het, ".het"),
    # conda:
    #     "../envs/het.yaml"
    shell:
        """
        gunzip -c {input.vcf} \
            | sed 's/^##fileformat=VCFv4.3/##fileformat=VCFv4.2/' \
                >{output.tmp_vcf} 2>{log}
        if [[ {params.joint} == 1 ]]; then
            bash {input.group_script:q} {output.tmp_vcf:q} {input.psam:q} {params.script:q} \
                {output.het:q} {output.inds:q} {output.passed:q} {output.passed_list:q} 2>>{log:q}
        else
            vcftools --vcf {output.tmp_vcf:q} --het --out {params.het_pfx:q} 2>>{log:q}
            Rscript {params.script:q} {output.het:q} {output.inds:q} {output.passed:q} {output.passed_list:q} 2>>{log:q}
        fi
        """


rule het_filter:
    input:
        passed_list=out_dir / "het/{ancestry}_het_passed.txt",
        vcf=(
            rules.select_common_sites.output.vcf
            if joint_batch
            else out_dir / "filter_preimpute_vcf/{ancestry}_filtered.vcf.gz"
        ),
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


rule split_by_chr:
    input:
        filtered_vcf=out_dir / "het_filter/{ancestry}_het_filtered.vcf.gz",
        filtered_index=out_dir / "het_filter/{ancestry}_het_filtered.vcf.gz.csi",
    output:
        vcf=temp(out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz"),
        index=temp(out_dir / "split_by_chr/{ancestry}_chr_{chr}.vcf.gz.csi"),
    log:
        logs / "split_by_chr/split_{ancestry}_chr{chr}.log",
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
    container:
        config["containers"]["eagle"]
    params:
        out_pfx=lambda w, output: pfx(output.vcf, ".vcf.gz"),
    # conda:
    #     "../envs/eagle.yaml"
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
            dict.fromkeys(
                config["params"]["impute_format"].split(",")
                + (["HDS"] if joint_batch else [])
            )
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
            (
                out_dir / "minimac_annotated/cohort_chr{chr}.vcf.gz"
                if joint_batch
                else out_dir / "minimac_imputed/{ancestry}_chr{chr}.dose.vcf.gz"
            ),
            ancestry=wildcards.ancestry,
            chr=chromosomes,
        ),
    output:
        combined=temp(
            out_dir / "vcf_merged_by_ancestries/{ancestry}_imputed_hg38.vcf.gz"
        ),
        ind=temp(
            out_dir / "vcf_merged_by_ancestries/{ancestry}_imputed_hg38.vcf.gz.csi"
        ),
    log:
        logs / "combine_vcfs_{ancestry}.log",
    container:
        config["containers"]["bcftools"]
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        bcftools concat -Oz {input.vcfs} >{output.combined} 2>{log}
        bcftools index {output.combined} >>{log} 2>&1
        """


rule combine_vcfs_all:
    input:
        vcfs=expand(
            out_dir / "vcf_merged_by_ancestries/{ancestry}_imputed_hg38.vcf.gz",
            ancestry=ancestry_subsets,
        ),
        indices=expand(
            out_dir / "vcf_merged_by_ancestries/{ancestry}_imputed_hg38.vcf.gz.csi",
            ancestry=ancestry_subsets,
        ),
    output:
        combined=temp(out_dir / "vcf_all_merged/imputed_hg38.vcf.gz"),
        ind=temp(out_dir / "vcf_all_merged/imputed_hg38.vcf.gz.csi"),
    log:
        logs / "combine_vcfs_all.log",
    container:
        config["containers"]["bcftools"]
    params:
        n_groups=lambda w, input: len(input.vcfs),
    # conda:
    #     "../envs/bcftools.yaml"
    shell:
        """
        # bcftools merge stops when given one file. With one ancestry group,
        # that group's file already holds every array and is copied unchanged
        if [[ {params.n_groups} -gt 1 ]]; then
            bcftools merge -Oz {input.vcfs} >{output.combined} 2>{log}
        else
            cp {input.vcfs} {output.combined} 2>{log}
        fi
        bcftools index {output.combined} >>{log} 2>&1
        """


rule restore_vcf_header:
    input:
        vcf=out_dir / "vcf_all_merged/imputed_hg38.vcf.gz",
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
        bcftools index {output.reheadered} 2>>{log}
        """


# NOTE: The input VCF (pre-QC) may contain samples that were removed during
# upstream QC steps (e.g. individual missingness filtering via --mind in the
# plink_qc stage). We must subset the XY chromosomes to only post-QC samples
# so that reinsert_XY can merge them with the imputed autosomes without a
# sample mismatch.
# deps.input_vcf and its folder belong to the stage that wrote them, so this
# rule writes nothing there. The index that region reading needs is written to
# this workflow's folder, and the ##idx## suffix tells bcftools where it is.
rule get_preimpute_XY:
    input:
        preimpute=config["deps"]["input_vcf"],
        map=config["refs"]["chr2int"],
        psam=post_qc_plink / "post_qc.psam",
    output:
        input_idx=temp(out_dir / "preimpute_input.vcf.gz.csi"),
        pre_XY=temp(out_dir / "preimpute_XY.vcf.gz"),
        pre_XY_idx=temp(out_dir / "preimpute_XY.vcf.gz.csi"),
        samples=temp(out_dir / "post_qc_samples.txt"),
    log:
        logs / "preimpute_XY.log",
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        awk 'NR>1 {{print $2}}' {input.psam} >{output.samples} 2>{log}
        bcftools index -o {output.input_idx} {input.preimpute} 2>>{log}
        bcftools view -r chrX,chrY -S {output.samples} \
            {input.preimpute}##idx##{output.input_idx} 2>>{log} \
            | bcftools annotate --rename-chrs {input.map} 2>>{log} \
            | bcftools sort -Oz -o {output.pre_XY} 2>>{log}
        bcftools index {output.pre_XY} 2>>{log}
        """


rule reinsert_XY:
    input:
        xy=rules.get_preimpute_XY.output.pre_XY,
        xy_idx=rules.get_preimpute_XY.output.pre_XY_idx,
        auto=rules.restore_vcf_header.output.reheadered,
        auto_idx=rules.restore_vcf_header.output.idx,
    output:
        order=temp(out_dir / "sample_order.txt"),
        reordered_xy=temp(out_dir / "reordered_xy.vcf.gz"),
        vcf=temp(out_dir / "merged/imputed_hg38.vcf.gz"),
        index=temp(out_dir / "merged/imputed_hg38.vcf.gz.csi"),
    log:
        logs / "reinsert_XY.log",
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        # The autosome branch can drop samples that the XY branch does not (e.g.
        # the per-ancestry het filter), so the imputed autosomes are the source
        # of truth for the surviving sample set. Derive the order from them and
        # subset the XY records to match -- bcftools concat requires identical
        # sample sets in identical order across the two inputs.
        bcftools query -l {input.auto} >{output.order} 2>{log}
        bcftools view -S {output.order} --force-samples -o {output.reordered_xy} {input.xy} 2>>{log}
        bcftools concat {input.auto} {output.reordered_xy} -Oz -o {output.vcf} 2>>{log}
        bcftools index {output.vcf} 2>>{log}
        """


rule filter_maf_r2:
    input:
        vcf=rules.reinsert_XY.output.vcf,
    output:
        vcf=temp(out_dir / "filtered/imputed_filtered_maf_r2.hg38.vcf.gz"),
        idx=temp(out_dir / "filtered/imputed_filtered_maf_r2.hg38.vcf.gz.csi"),
    log:
        logs / "filter_maf_r2.log",
    container:
        config["containers"]["bcftools_biocontainer"]
    params:
        maf=config["params"]["post_maf"],
        post_r2=config["params"]["post_r2"],
    shell:
        """
        bcftools filter -i '(IMPUTED=1 && MAF >= {params.maf} && R2 > {params.post_r2}) || (IMPUTED=0)' \
            -Oz -o {output.vcf} \
            {input.vcf} \
            2>{log}
        bcftools index {output.vcf} 2>>{log}
        """


rule filter_exons_indels:
    input:
        vcf=rules.filter_maf_r2.output.vcf,
        bed=config["refs"]["bed"],
    output:
        vcf=temp(
            out_dir / "filter_exons_indels/imputed_filtered_maf_r2.hg38.recode.vcf.gz"
        ),
    log:
        logs / "filter_exons_indels/filter_exons_indels.log",
    container:
        config["containers"]["vcftools"]
    params:
        out_pfx=lambda w, output: pfx(output.vcf, ".recode.vcf.gz"),
    # conda:
    #     "../envs/vcftools.yaml"
    shell:
        """
        vcftools --gzvcf {input.vcf} \
            --max-alleles 2 \
            --remove-indels \
            --bed {input.bed} \
            --recode \
            --recode-INFO-all \
            --out {params.out_pfx} \
            2>{log}
        bgzip {params.out_pfx}.recode.vcf 2>>{log}
        """


rule rename_chromosomes:
    input:
        vcf=rules.filter_exons_indels.output.vcf,
        map=config["refs"]["int2chr"],
        fai=config["refs"]["hg38_chr_fai"],
        # ancient(): the identity job runs again whenever the record is
        # written again, and rewrites this file with the same run_id.
        provenance=ancient(rules.input_run_identity.output.header),
    output:
        vcf=out_dir / "imputed_filtered.hg38.vcf.gz",
        index=out_dir / "imputed_filtered.hg38.vcf.gz.csi",
    log:
        logs / "rename_chromosomes.log",
    container:
        config["containers"]["bcftools_biocontainer"]
    # bcftools sort + the chr-named --fai reheader give a naturally ordered VCF
    # (chr1..chr22,chrX), not the string-sorted chr1,chr10,.. of the retired .sif.
    # Strip ALL run-varying header metadata so reruns from identical inputs are
    # byte-identical: Minimac's ##filedate, bcftools' "; Date=..." stamps, and the
    # ##bcftools_*Command provenance lines (which embed per-run temp paths). See
    # docs/UPSTREAM_DIFFERENCES.md.
    # The file is written in one stream: reheader reads the renamed records from
    # the pipe, so no uncompressed copy of the whole file is written to the
    # output folder. Every command writes its messages to the log.
    shell:
        """
        exec 2>{log}
        bcftools annotate --rename-chrs {input.map} {input.vcf} \
            | bcftools view \
            | grep -v "##contig=<ID=" \
            | bcftools reheader --fai {input.fai} \
            | bcftools sort \
            | sed -e 's/; Date=.*//g' -e '/^##filedate/d' -e '/^##bcftools_/d' \
            | awk -v header={input.provenance:q} '/^##(reference|phasing|imputation_run_id)=/ {{next}} /^#CHROM/ {{while ((getline h < header) > 0) print h; close(header)}} {{print}}' \
            | bgzip -c \
                >{output.vcf}
        bcftools index {output.vcf}
        """
