rule exon_intervals:
    input:
        config["refs"]["bed"],
    output:
        bed=temp(out_dir / "wide/exons.bed.gz"),
        index=temp(out_dir / "wide/exons.bed.gz.tbi"),
        header=temp(out_dir / "wide/exon.hdr"),
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        awk 'BEGIN{{OFS="\\t"}} !/^#/ && NF>=3 {{c=$1; sub(/^chr/,"",c); if(c=="M" || c=="MT") c="chrM"; print c,$2,$3}}' {input:q} | LC_ALL=C sort -k1,1 -k2,2n -k3,3n | awk 'BEGIN{{OFS="\\t"}} NR==1 {{c=$1;s=$2;e=$3;next}} $1==c && $2<=e {{if($3>e)e=$3;next}} {{print c,s,e,1;c=$1;s=$2;e=$3}} END{{if(NR)print c,s,e,1}}' | bgzip -c >{output.bed:q}
        tabix -p bed {output.bed:q}
        echo '##INFO=<ID=EXON,Number=1,Type=Integer,Description="Overlaps the configured exon intervals">' >{output.header:q}
        """


rule wide_imputation_parent:
    input:
        modeled=rules.restore_vcf_header.output.reheadered,
        model_index=rules.restore_vcf_header.output.idx,
        chr2int=config["refs"]["chr2int"],
        script=Path(workflow.basedir) / "scripts/wide_parent.sh",
        measured=config["deps"]["input_vcf"],
        measure_idx=rules.measured_header.output.index,
        samples=rules.modeling_samples.output[0],
        measured_gt=Path(workflow.basedir) / "scripts/measured_genotypes.awk",
        measured_only=Path(workflow.basedir) / "scripts/mark_measured_only.awk",
        exon=rules.exon_intervals.output.bed,
        exon_idx=rules.exon_intervals.output.index,
        exon_header=rules.exon_intervals.output.header,
        map=config["refs"]["int2chr"],
        # ancient(): the identity job runs again whenever the record is
        # written again, and rewrites this file with the same run_id.
        provenance=ancient(rules.input_run_identity.output.header),
    output:
        vcf=out_dir / "imputed_wide.hg38.vcf.gz",
        index=out_dir / "imputed_wide.hg38.vcf.gz.csi",
        identity=out_dir / "qc/wide_output.tsv",
    container:
        config["containers"]["bcftools_biocontainer"]
    threads: 4
    resources:
        # The PBS profile maps resources.threads to ncpus.
        threads=lambda wildcards, threads: threads,
    params:
        regions=",".join(
            ["chr" + str(chrom) for chrom in chromosomes] + ["chrX", "chrY", "chrM"]
        ),
    shell:
        """
        bash {input.script:q} {input.modeled:q} {input.measured:q} {input.measure_idx:q} {input.samples:q} {params.regions:q} \
            {input.chr2int:q} {input.map:q} {input.exon:q} {input.exon_header:q} {input.provenance:q} \
            {output.vcf:q} {output.index:q} {output.identity:q} {threads}
        """


rule exon_view:
    input:
        vcf=rules.wide_imputation_parent.output.vcf,
        index=rules.wide_imputation_parent.output.index,
    output:
        vcf=out_dir / "imputed_filtered.hg38.vcf.gz",
        index=out_dir / "imputed_filtered.hg38.vcf.gz.csi",
    container:
        config["containers"]["bcftools_biocontainer"]
    threads: 4
    resources:
        # The PBS profile maps resources.threads to ncpus.
        threads=lambda wildcards, threads: threads,
    params:
        compression_workers=lambda wildcards, threads: threads - 1,
        maf=config["params"]["post_maf"],
        r2=config["params"]["post_r2"],
    shell:
        """
        bcftools view --no-version --threads {params.compression_workers} -m2 -M2 -v snps -i 'EXON=1 && (MEASURED=1 || IMPUTED=0 || (MAF >= {params.maf} && R2 > {params.r2}))' {input.vcf:q} -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        """
