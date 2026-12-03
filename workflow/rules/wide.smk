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
        awk 'BEGIN{{OFS="\\t"}} !/^#/ && NF>=3 {{c=$1; if(c !~ /^chr/) c="chr" c; print c,$2,$3}}' {input:q}             | LC_ALL=C sort -k1,1 -k2,2n -k3,3n             | awk 'BEGIN{{OFS="\\t"}} NR==1 {{c=$1;s=$2;e=$3;next}} $1==c && $2<=e {{if($3>e)e=$3;next}} {{print c,s,e,1;c=$1;s=$2;e=$3}} END{{if(NR)print c,s,e,1}}'             | bgzip -c >{output.bed:q}
        tabix -p bed {output.bed:q}
        echo '##INFO=<ID=EXON,Number=1,Type=Integer,Description="Overlaps the configured exon intervals">' >{output.header:q}
        """


rule wide_imputation_parent:
    input:
        modeled=rules.restore_vcf_header.output.reheadered,
        measured=config["deps"]["input_vcf"],
        measure_idx=rules.measured_header.output.index,
        samples=rules.measured_samples.output.samples,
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
    params:
        regions=",".join(["chr" + str(chrom) for chrom in chromosomes] + ["chrX", "chrY", "chrM"]),
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        tmp=$(mktemp -d "$(dirname {output.vcf:q})/wide.XXXXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        bcftools query -l {input.modeled:q} >"$tmp/order"
        LC_ALL=C sort "$tmp/order" >"$tmp/modeled.sorted"
        LC_ALL=C sort {input.samples:q} >"$tmp/expected.sorted"
        cmp "$tmp/modeled.sorted" "$tmp/expected.sorted"

        bcftools annotate --rename-chrs {input.map:q} -x FORMAT/HDS {input.modeled:q} -Oz -o "$tmp/model.vcf.gz"
        bcftools index "$tmp/model.vcf.gz"

        bcftools view -S "$tmp/order" -r {params.regions:q} {input.measured:q}##idx##{input.measure_idx:q} -Oz -o "$tmp/raw.vcf.gz"
        bcftools index "$tmp/raw.vcf.gz"
        bcftools isec -c none -n=1 -w1 "$tmp/raw.vcf.gz" "$tmp/model.vcf.gz" -Oz -o "$tmp/raw_only.vcf.gz"
        echo '##INFO=<ID=MEASURED_ONLY,Number=0,Type=Flag,Description="Source is the measured hg38 VCF. No exact modeled allele record">' > "$tmp/source.hdr"
        bcftools view "$tmp/raw_only.vcf.gz"             | awk 'BEGIN{{FS=OFS="\\t"}} /^#/ {{print;next}} {{$8=($8=="." ? "MEASURED_ONLY" : $8 ";MEASURED_ONLY");print}}'             | awk -v hdr="$tmp/source.hdr" '/^#CHROM/{{getline h < hdr;print h}} {{print}}'             | bcftools view -Oz -o "$tmp/measured.vcf.gz"
        bcftools index "$tmp/measured.vcf.gz"
        bcftools concat -a "$tmp/model.vcf.gz" "$tmp/measured.vcf.gz" -Ou             | bcftools annotate -a {input.exon:q} -h {input.exon_header:q} -c CHROM,FROM,TO,INFO/EXON -Ou             | bcftools view             | awk -v hdr={input.provenance:q} '/^##(reference=|phasing=|imputation_run_id=|bcftools_|filedate=)/ {{next}} /^#CHROM/ {{while((getline h < hdr)>0)print h}} {{print}}'             | bgzip -c >{output.vcf:q}
        bcftools index {output.vcf:q}
        hash=$(sha256sum {output.vcf:q} | cut -d' ' -f1)
        printf 'file_sha256\tn_bytes\tn_samples\tn_records\n%s\t%s\t%s\t%s\n' "$hash" "$(stat -c %s {output.vcf:q})" "$(wc -l < "$tmp/order")" "$(bcftools index -n {output.vcf:q})" >{output.identity:q}
        """


rule exon_view:
    input:
        vcf=rules.wide_imputation_parent.output.vcf,
        index=rules.wide_imputation_parent.output.index,
    output:
        vcf=out_dir / "imputed_filtered.hg38.vcf.gz",
        index=out_dir / "imputed_filtered.hg38.vcf.gz.csi",
    params:
        maf=config["params"]["post_maf"],
        r2=config["params"]["post_r2"],
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        bcftools view --no-version -m2 -M2 -v snps -i 'EXON=1 && (IMPUTED=0 || (MAF >= {params.maf} && R2 > {params.r2}))'             {input.vcf:q} -Oz -o {output.vcf:q}
        bcftools index {output.vcf:q}
        """
