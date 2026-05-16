#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(pwd)"
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS_DIR="${PIPELINE_DIR}/scripts"
RESULTS_DIR="${PROJECT_DIR}/results"

ANNOTATION="${PROJECT_DIR}/human_gene_annotation.tsv.gz"
GENOME="${PROJECT_DIR}/hg38.fa.gz"
TMP_DIR="$(mktemp -d)"
WORK_GENOME="${TMP_DIR}/hg38.fa"
PROMOTER_FASTA="${TMP_DIR}/promoters_500bp.fa"
GENOME_SIZES="${TMP_DIR}/hg38.genome.sizes"
GENE_SYMBOLS="${TMP_DIR}/nrf1_gene_symbols.txt"
GO_TABLE="${TMP_DIR}/go_enrichment_bp.tsv"
GO_PLOT="${TMP_DIR}/go_enrichment_dotplot.png"
MOTIF='GCGC..GCGC'

mkdir -p "${RESULTS_DIR}"
trap 'rm -rf "${TMP_DIR}"' EXIT

for command_name in python3 bedtools samtools Rscript; do
  if ! command -v "${command_name}" >/dev/null 2>&1; then
    echo "Missing required command: ${command_name}" >&2
    exit 1
  fi
done

if [[ ! -f "${ANNOTATION}" ]]; then
  echo "Missing annotation file: ${ANNOTATION}" >&2
  exit 1
fi

if [[ ! -f "${GENOME}" ]]; then
  echo "Missing genome FASTA: ${GENOME}" >&2
  exit 1
fi

echo "1/6 Convert annotation to one-base TSS BED"
python3 "${SCRIPTS_DIR}/01_annotation_to_tss_bed.py" \
  --annotation "${ANNOTATION}" \
  --out-bed "${RESULTS_DIR}/tss.bed" \
  --drop-nonstandard

echo "2/6 Index genome and make genome sizes"
echo "Using temporary decompressed genome at ${WORK_GENOME}"
gzip -dc "${GENOME}" > "${WORK_GENOME}"
samtools faidx "${WORK_GENOME}"
cut -f1,2 "${WORK_GENOME}.fai" > "${GENOME_SIZES}"

echo "3/6 Build strand-aware 500 bp upstream promoter BED"
bedtools slop \
  -s \
  -l 500 \
  -r 0 \
  -i "${RESULTS_DIR}/tss.bed" \
  -g "${GENOME_SIZES}" \
  > "${RESULTS_DIR}/promoters_500bp.bed"

echo "4/6 Extract promoter FASTA"
bedtools getfasta \
  -fi "${WORK_GENOME}" \
  -bed "${RESULTS_DIR}/promoters_500bp.bed" \
  -s \
  -nameOnly \
  -fo "${PROMOTER_FASTA}"

echo "5/6 Search NRF1-like motif"
python3 "${SCRIPTS_DIR}/03_scan_motif_to_gff.py" \
  --fasta "${PROMOTER_FASTA}" \
  --motif "${MOTIF}" \
  --out-gff "${RESULTS_DIR}/nrf1_dreg_hits.gff"

python3 "${SCRIPTS_DIR}/02_dreg_gff_hits_to_genes.py" \
  --dreg-gff "${RESULTS_DIR}/nrf1_dreg_hits.gff" \
  --out-tsv "${RESULTS_DIR}/nrf1_dreg_hit_genes.tsv" \
  --out-genes "${GENE_SYMBOLS}"

echo "6/6 Run GO Biological Process enrichment"
Rscript "${SCRIPTS_DIR}/03_go_enrichment_clusterprofiler.R" \
  "${GENE_SYMBOLS}" \
  "${GO_TABLE}" \
  "${GO_PLOT}"

echo "Done. Results are in ${RESULTS_DIR}"
