rule exon_intervals:
    input:
        bed=config["refs"]["bed"],
        map=config["refs"]["int2chr"],
    output:
        bed=temp(out_dir / "wide/exons.bed.gz"),
        index=temp(out_dir / "wide/exons.bed.gz.tbi"),
        chr_bed=temp(out_dir / "wide/exons.chr.bed.gz"),
        chr_index=temp(out_dir / "wide/exons.chr.bed.gz.tbi"),
        header=temp(out_dir / "wide/exon.hdr"),
    container:
        config["containers"]["bcftools_biocontainer"]
    shell:
        """
        awk 'BEGIN{{OFS="\\t"}} !/^#/ && NF>=3 {{c=$1; sub(/^chr/,"",c); if(c=="M" || c=="MT") c="chrM"; print c,$2,$3}}' {input.bed:q} | LC_ALL=C sort -k1,1 -k2,2n -k3,3n | awk 'BEGIN{{OFS="\\t"}} NR==1 {{c=$1;s=$2;e=$3;next}} $1==c && $2<=e {{if($3>e)e=$3;next}} {{print c,s,e,1;c=$1;s=$2;e=$3}} END{{if(NR)print c,s,e,1}}' | bgzip -c >{output.bed:q}
        tabix -p bed {output.bed:q}
        # The same intervals under the wide file's contig names, for exon_view to
        # read by index.
        bgzip -dc {output.bed:q} | awk 'BEGIN{{OFS="\\t"}} NR==FNR {{name[$1]=$2; next}} $1 in name {{$1=name[$1]}} {{print}}' {input.map:q} - | bgzip -c >{output.chr_bed:q}
        tabix -p bed {output.chr_bed:q}
        echo '##INFO=<ID=EXON,Number=1,Type=Integer,Description="Overlaps the configured exon intervals">' >{output.header:q}
        """


rule wide_imputation_parent:
    input:
        modeled=expand(rules.annotate_haplotype_stats.output.vcf, chr=chromosomes),
        id_map=config["deps"]["id_map"],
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
    threads: 16
    resources:
        # The PBS profile maps resources.threads to ncpus.
        threads=lambda wildcards, threads: threads,
    params:
        regions=",".join(
            ["chr" + str(chrom) for chrom in chromosomes] + ["chrX", "chrY", "chrM"]
        ),
    shell:
        """
        bash {input.script:q} {input.id_map:q} {input.measured:q} {input.measure_idx:q} {input.samples:q} {params.regions:q} \
            {input.chr2int:q} {input.map:q} {input.exon:q} {input.exon_header:q} {input.provenance:q} \
            {output.vcf:q} {output.index:q} {output.identity:q} {threads} {input.modeled:q}
        """


rule exon_view:
    input:
        vcf=rules.wide_imputation_parent.output.vcf,
        index=rules.wide_imputation_parent.output.index,
        regions=rules.exon_intervals.output.chr_bed,
        regions_index=rules.exon_intervals.output.chr_index,
        fai=config["refs"]["hg38_chr_fai"],
        provenance=rules.input_run_identity.output.header,
    output:
        vcf=out_dir / "imputed_filtered.hg38.vcf.gz",
        index=out_dir / "imputed_filtered.hg38.vcf.gz.csi",
    group:
        "final_vcf"
    container:
        config["containers"]["bcftools_biocontainer"]
    threads: 4
    resources:
        # The PBS profile maps resources.threads to ncpus.
        threads=lambda wildcards, threads: threads,
    params:
        maf=config["params"]["post_maf"],
        r2=config["params"]["post_r2"],
    # Among exonic biallelic SNPs the view keeps, by class of record:
    # typed records (the probe entered phasing; Minimac writes no IMPUTED), at
    # any MAF and R2, since a probe measured them (GT is Minimac's call at the
    # site, and the probe's own call is in MGT); imputed records that pass
    # both floors, including one a withheld probe also measured; and
    # measured-only records on chrX, which no model covers. Measured-only
    # records on autosomes, chrY and chrM stay in the wide file.
    # The view is written in the contig order and with the contig lines of
    # refs.hg38_chr_fai, as the file of this name was before the wide parent.
    # The view takes its ##imputation_run_id from the run that writes it. The
    # wide file reads the same header file as ancient(), so its own line names
    # the run that wrote the wide file: after a change of post_maf, post_r2 or
    # refs.hg38_chr_fai alone, the view is written again and the wide file is not.
    shell:
        """
        tmp=$(mktemp -d "$(dirname {output.vcf:q})/.exon-view.XXXXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        # Reader threads slow bcftools' jump to each exon interval, so the threads
        # compress the view in a second bcftools instead.
        bcftools view --no-version -R {input.regions:q} -m2 -M2 -v snps \
            -i 'EXON=1 && ((IMPUTED=0 && MEASURED_ONLY=0) || (IMPUTED=1 && MAF >= {params.maf} && R2 > {params.r2}) || (MEASURED_ONLY=1 && CHROM=="chrX"))' \
            {input.vcf:q} -Ou | bcftools view --no-version --threads $(({threads} - 1)) -Oz -o "$tmp/view.vcf.gz"
        bcftools view --no-version -h "$tmp/view.vcf.gz" | grep -v '^##contig=' \
            | awk -v hdr={input.provenance:q} '/^##(reference|phasing|imputation_run_id)=/ {{next}} /^#CHROM/ {{while ((getline h < hdr) > 0) print h}} {{print}}' >"$tmp/header"
        bcftools reheader -h "$tmp/header" --fai {input.fai:q} -o "$tmp/ordered.vcf.gz" "$tmp/view.vcf.gz"
        # Sort adds a command line with its temporary path; the reheader drops it.
        bcftools view --no-version -h "$tmp/ordered.vcf.gz" >"$tmp/header"
        bcftools sort -T "$tmp/sort.XXXXXX" -Oz -o "$tmp/sorted.vcf.gz" "$tmp/ordered.vcf.gz"
        bcftools reheader -h "$tmp/header" -o {output.vcf:q} "$tmp/sorted.vcf.gz"
        bcftools index {output.vcf:q}
        """
