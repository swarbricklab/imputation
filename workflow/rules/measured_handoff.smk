rule measured_header:
    input:
        vcf=config["deps"]["input_vcf"],
    output:
        header=temp(out_dir / "measured/header.txt"),
        index=temp(out_dir / "measured/input.csi"),
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools query -l {input.vcf:q} >{output.header:q}
        bcftools index -o {output.index:q} {input.vcf:q}
        """


rule measured_samples:
    input:
        header=rules.measured_header.output.header,
        psam=post_qc_plink / "post_qc.psam",
        id_map=config["deps"]["id_map"],
    output:
        samples=out_dir / "qc/measured_samples.txt",
    params:
        mode="samples",
    script:
        "../scripts/measure_handoff.py"


rule prepare_measured_chromosome:
    input:
        vcf=config["deps"]["input_vcf"],
        index=rules.measured_header.output.index,
        samples=rules.measured_samples.output.samples,
        id_map=config["deps"]["id_map"],
        ref=Path(config["refs"]["phasing"]) / "chr{chr}.bcf",
        map=config["refs"]["chr2int"],
    output:
        selected=temp(out_dir / "measured/chr{chr}.raw.bcf"),
        selected_iid=temp(out_dir / "measured/chr{chr}.iid.bcf"),
        positions=temp(out_dir / "measured/chr{chr}.positions.tsv"),
        alleles=temp(out_dir / "measured/chr{chr}.ref.tsv"),
        vcf=temp(out_dir / "measured/chr{chr}.input.vcf.gz"),
    group:
        "measured"
    container:
        config["containers"]["bcftools"]
    # Phasing reads the calls alone: any other FORMAT field of the measured
    # file, such as genotyping's GQ, stays out of Eagle's input and reaches
    # the wide file through wide_parent.sh.
    shell:
        """
        bcftools view -S {input.samples:q} -r chr{wildcards.chr} {input.vcf:q}##idx##{input.index:q} -Ou | bcftools annotate -x ^FORMAT/GT --rename-chrs {input.map:q} -Ob -o {output.selected:q}
        bcftools reheader -s {input.id_map:q} {output.selected:q} -o {output.selected_iid:q}
        bcftools query -f '%CHROM\\t%POS\\n' {output.selected_iid:q} | sort -u >{output.positions:q}
        if test -s {output.positions:q}; then
            bcftools view -T {output.positions:q} {input.ref:q} -G -Ou | bcftools query -f '%POS\\t%REF\\t%ALT\\n' >{output.alleles:q}
        else
            touch {output.alleles:q}
        fi
        bcftools view {output.selected_iid:q} -Oz -o {output.vcf:q}
        """


rule measured_chromosome:
    input:
        vcf=rules.prepare_measured_chromosome.output.vcf,
        alleles=rules.prepare_measured_chromosome.output.alleles,
    output:
        vcf=temp(out_dir / "measured/chr{chr}.vcf"),
        ledger=out_dir / "qc/chr{chr}.phasing_allele_match.tsv.gz",
    group:
        "measured"
    params:
        mode="match",
    script:
        "../scripts/measure_handoff.py"


rule combine_measured:
    input:
        vcfs=expand(out_dir / "measured/chr{chr}.vcf", chr=chromosomes),
        genome=config["refs"]["hg38_int_fa"],
        genome_index=config["refs"]["hg38_int_fa"] + ".fai",
    output:
        vcf=temp(out_dir / "measured/cohort.vcf.gz"),
    group:
        "common_sites"
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools concat {input.vcfs:q} -Ou | bcftools norm -N -c e -f {input.genome:q} -Oz -o {output.vcf:q}
        """
