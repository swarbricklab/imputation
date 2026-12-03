rule fingerprint_final_vcf:
    input:
        vcf=rules.exon_view.output.vcf,
        index=rules.exon_view.output.index,
    output:
        temp(record_home / ".final_vcf_facts.txt"),
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        exec >{output:q}
        bcftools --version | sed -n '1p'
        bcftools query -l {input.vcf:q} | sha256sum | cut -d' ' -f1
        bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' {input.vcf:q} | sha256sum | cut -d' ' -f1
        bcftools view -H {input.vcf:q} | sha256sum | cut -d' ' -f1
        bcftools query -l {input.vcf:q} | wc -l
        bcftools index -n {input.vcf:q}
        """


rule write_run_record:
    input:
        identity=rules.input_run_identity.output.identity,
        tables=[
            *imputation_tables,
            *expand(rules.keep_imputation_reports.output, ancestry=ancestry_subsets),
        ],
        facts=rules.fingerprint_final_vcf.output[0],
        wide=rules.wide_imputation_parent.output.identity,
        minimac=expand(rules.keep_minimac_info.output.info, ancestry=ancestry_subsets),
        counts=expand(rules.keep_minimac_info.output.n_sites, ancestry=ancestry_subsets),
    output:
        record_home / "run.json",
    params:
        mode="finish",
        groups=ancestry_subsets,
        commit=module_revision(),
    script:
        "../scripts/run_record.py"
