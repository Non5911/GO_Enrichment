#!/usr/bin/env bash
# extend_promoters.sh
# -------------------
# Extend each TSS in tss.bed by 500 bp in the UPSTREAM direction
# (strand-aware) to define promoter windows.
#
# Dependencies: bedtools (install via: mamba install bioconda::bedtools)
#
# Usage:
#   bash extend_promoters.sh <genome_fai> [tss_bed] [output_bed]
#
# Arguments:
#   genome_fai   Path to hg38.fa.fai  (samtools faidx hg38.fa generates this)
#   tss_bed      Input BED of TSS positions  (default: tss.bed)
#   output_bed   Output extended BED         (default: promoters_500bp.bed)
#
# Example:
#   bash extend_promoters.sh /data/hg38.fa.fai tss.bed promoters_500bp.bed

set -euo pipefail

# ── arguments ──────────────────────────────────────────────────────────────
GENOME_FAI="${1:?Usage: bash extend_promoters.sh <genome.fa.fai> [tss.bed] [output.bed]}"
INPUT_BED="${2:-tss.bed}"
OUTPUT_BED="${3:-promoters_500bp.bed}"

# ── sanity checks ──────────────────────────────────────────────────────────
if ! command -v bedtools &>/dev/null; then
    echo "[ERROR] bedtools not found. Install with: mamba install bioconda::bedtools"
    exit 1
fi

if [[ ! -f "${GENOME_FAI}" ]]; then
    echo "[ERROR] Genome index not found: ${GENOME_FAI}"
    echo "        Generate it with: samtools faidx hg38.fa"
    exit 1
fi

if [[ ! -f "${INPUT_BED}" ]]; then
    echo "[ERROR] Input BED not found: ${INPUT_BED}"
    echo "        Run tsv_to_bed.py first to generate it."
    exit 1
fi

# ── build a chromosome sizes file from the .fai index ──────────────────────
# .fai format: chrom  length  offset  bases_per_line  bytes_per_line
CHROM_SIZES=$(mktemp /tmp/chrom_sizes.XXXXXX.txt)
cut -f1,2 "${GENOME_FAI}" > "${CHROM_SIZES}"
echo "[extend_promoters] Chromosome sizes loaded from ${GENOME_FAI}"

# ── bedtools slop ───────────────────────────────────────────────────────────
# -l 500  : extend 500 bp upstream  (left for + strand)
# -r 0    : no extension downstream
# -s      : strand-aware (flips -l/-r for minus-strand features)
bedtools slop \
    -i  "${INPUT_BED}" \
    -g  "${CHROM_SIZES}" \
    -l  500 \
    -r  0 \
    -s  \
    > "${OUTPUT_BED}"

# ── cleanup ────────────────────────────────────────────────────────────────
rm -f "${CHROM_SIZES}"

# ── report ─────────────────────────────────────────────────────────────────
TOTAL=$(wc -l < "${OUTPUT_BED}")
echo "[extend_promoters] Done."
echo "  Input  : ${INPUT_BED}"
echo "  Output : ${OUTPUT_BED}  (${TOTAL} regions)"
echo ""
echo "  Preview (first 4 lines):"
head -4 "${OUTPUT_BED}" | column -t
