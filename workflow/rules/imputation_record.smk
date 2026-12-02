rule fingerprint_final_vcf:
    input:
        vcf=rules.rename_chromosomes.output.vcf,
        index=rules.rename_chromosomes.output.index,
    output:
        temp(record_home / ".final_vcf_facts.txt"),
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        {{
                            bcftools --version | sed -n '1p'
                            bcftools query -l {input.vcf:q} | sha256sum | cut -d' ' -f1
                            bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' {input.vcf:q} | sha256sum | cut -d' ' -f1
                            bcftools view -H {input.vcf:q} | sha256sum | cut -d' ' -f1
                            bcftools query -l {input.vcf:q} | wc -l
                            bcftools index -n {input.vcf:q}
                        }} >{output:q}
        """


rule write_run_record:
    input:
        identity=rules.input_run_identity.output.identity,
        tables=[
            *rules.write_qc_tables.output,
            *expand(rules.keep_imputation_reports.output, ancestry=ancestry_subsets),
            *expand(rules.keep_minimac_info.output.info, ancestry=ancestry_subsets),
        ],
        facts=rules.fingerprint_final_vcf.output[0],
    output:
        record_home / "run.json",
    params:
        mode="finish",
        commit=module_revision(),
    script:
        "../scripts/run_record.py"
