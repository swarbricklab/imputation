#!/bin/bash
# Touch empty placeholder inputs so `snakemake -n` can build both DAGs (QC +
# imputation) in CI without any real data. Mirrors config/test_{qc,imputation}.yaml.
set -eu
mk() { mkdir -p "$(dirname "$1")"; [[ -e "$1" ]] || : >"$1"; }

# --- QC leaf inputs ---
mk .tests/integration/data/test.hg19.vcf.gz
mk .tests/integration/data/test.psam
mk .tests/integration/data/id_map.tsv
mk resources/1000g/all_phase3_filtered.pgen
mk resources/1000g/all_phase3_filtered.pvar
mk resources/1000g/all_phase3_filtered.psam

# --- imputation leaf inputs ---
mk .tests/integration/data/test.hg38.vcf.gz
mk .tests/integration/results/post_qc/post_qc.psam
mk .tests/integration/results/post_qc/unrelated_sample_ids.txt
mk resources/genomes/hg38/ref_genome_QC/Homo_sapiens.GRCh38.dna.primary_assembly.fa
mk resources/genomes/hg38/ref_genome_QC/Homo_sapiens.GRCh38.dna.primary_assembly.fa.fai
mk resources/genomes/GRCh38_chr.fai
mk resources/genomes/hg38/phasing/genetic_map/genetic_map_hg38_withX.txt.gz
mk resources/genomes/chr_map/int2chr.txt
mk resources/genomes/chr_map/chr2int.txt
mk resources/bed/hg38exonsUCSC.bed
for c in $(seq 1 22); do
  mk "resources/genomes/hg38/phasing/phasing_reference/chr${c}.bcf"
  mk "resources/reference/hg38/imputation/chr${c}.m3vcf.gz"
done
echo "placeholders touched"
