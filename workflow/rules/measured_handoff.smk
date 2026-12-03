rule measured_samples:
    input:
        vcf=config["deps"]["input_vcf"],
        psam=post_qc_plink / "post_qc.psam",
        id_map=config["deps"]["id_map"],
        script=Path(workflow.basedir) / "scripts/measure_handoff.py",
    output:
        header=temp(out_dir / "measured/header.txt"),
        samples=out_dir / "qc/measured_samples.txt",
        index=temp(out_dir / "measured/input.csi"),
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools query -l {input.vcf:q} >{output.header:q}
        python3 {input.script:q} samples {input.id_map:q} {input.psam:q} {output.header:q} {output.samples:q}
        bcftools index -o {output.index:q} {input.vcf:q}
        """


rule measured_chromosome:
    input:
        vcf=config["deps"]["input_vcf"],
        index=rules.measured_samples.output.index,
        samples=rules.measured_samples.output.samples,
        id_map=config["deps"]["id_map"],
        ref=config["refs"]["phasing"] + "chr{chr}.bcf",
        map=config["refs"]["chr2int"],
        script=Path(workflow.basedir) / "scripts/measure_handoff.py",
    output:
        selected=temp(out_dir / "measured/chr{chr}.raw.bcf"),
        selected_iid=temp(out_dir / "measured/chr{chr}.iid.bcf"),
        positions=temp(out_dir / "measured/chr{chr}.positions.tsv"),
        alleles=temp(out_dir / "measured/chr{chr}.ref.tsv"),
        vcf=temp(out_dir / "measured/chr{chr}.vcf.gz"),
        ledger=out_dir / "qc/chr{chr}.phasing_allele_match.tsv.gz",
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools view -S {input.samples:q} -r chr{wildcards.chr} {input.vcf:q}##idx##{input.index:q} -Ou             | bcftools annotate --rename-chrs {input.map:q} -Ob -o {output.selected:q}
        bcftools reheader -s {input.id_map:q} {output.selected:q} -o {output.selected_iid:q}
        bcftools query -f '%CHROM\\t%POS\\n' {output.selected_iid:q} | sort -u >{output.positions:q}
        if test -s {output.positions:q}; then
            bcftools view -T {output.positions:q} {input.ref:q} -G -Ou                 | bcftools query -f '%POS\\t%REF\\t%ALT\\n' >{output.alleles:q}
        else
            touch {output.alleles:q}
        fi
        bcftools view {output.selected_iid:q}             | python3 {input.script:q} match {output.alleles:q} {output.ledger:q}             | bcftools view -Oz -o {output.vcf:q}
        """


rule combine_measured:
    input:
        expand(out_dir / "measured/chr{chr}.vcf.gz", chr=chromosomes),
    output:
        vcf=temp(out_dir / "measured/cohort.vcf.gz"),
    container:
        config["containers"]["bcftools"]
    shell:
        "bcftools concat {input:q} -Oz -o {output.vcf:q}"
