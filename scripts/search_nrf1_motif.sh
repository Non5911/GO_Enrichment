#!/usr/bin/env bash
# search_nrf1_motif.sh
# --------------------
# Search for the NRF1 transcription factor recognition sequence
#     GCGC..GCGC   (dot = any nucleotide, 2 wildcards)
# in the promoter FASTA sequences extracted around each TSS.
#
# Pipeline:
#   1. bedtools getfasta  -> extract promoter sequences from hg38
#   2. EMBOSS dreg        -> regex search for the NRF1 motif
#   3. Parse dreg output  -> gene list with hits
#
# Dependencies:
#   bedtools  (mamba install bioconda::bedtools)
#   EMBOSS    (mamba install bioconda::emboss)
#
# Usage:
#   bash search_nrf1_motif.sh <hg38.fa> [promoters_500bp.bed] [output_prefix]
#
# Example:
#   bash search_nrf1_motif.sh /data/hg38.fa promoters_500bp.bed nrf1

set -euo pipefail

# ── arguments ──────────────────────────────────────────────────────────────
GENOME_FA="${1:?Usage: bash search_nrf1_motif.sh <hg38.fa> [promoters.bed] [output_prefix]}"
PROMOTER_BED="${2:-promoters_500bp.bed}"
PREFIX="${3:-nrf1}"

# ── NRF1 motif (EMBOSS regex syntax) ───────────────────────────────────────
# GCGC..GCGC  where . = any single nucleotide
NRF1_REGEX="GCGC..GCGC"

# ── check tools ────────────────────────────────────────────────────────────
for tool in bedtools dreg; do
    if ! command -v "$tool" &>/dev/null; then
        echo "[ERROR] '$tool' not found. Install: mamba install bioconda::emboss bioconda::bedtools"
        exit 1
    fi
done

[[ -f "${GENOME_FA}"    ]] || { echo "[ERROR] Genome FASTA not found: ${GENOME_FA}";      exit 1; }
[[ -f "${PROMOTER_BED}" ]] || { echo "[ERROR] Promoter BED not found: ${PROMOTER_BED}";   exit 1; }

# ── Step 1: extract promoter sequences ─────────────────────────────────────
PROMOTER_FA="${PREFIX}_promoters.fa"
echo "[search_nrf1] Extracting promoter sequences with bedtools getfasta..."

bedtools getfasta \
    -fi  "${GENOME_FA}" \
    -bed "${PROMOTER_BED}" \
    -s \
    -name \
    -fo  "${PROMOTER_FA}"

echo "[search_nrf1] Promoter FASTA written -> ${PROMOTER_FA}"

# ── Step 2: run EMBOSS dreg ─────────────────────────────────────────────────
DREG_OUT="${PREFIX}_dreg_hits.txt"
echo "[search_nrf1] Running dreg with motif: ${NRF1_REGEX} ..."

# dreg writes a report for each hit sequence; -stdout sends it to stdout
dreg \
    -sequence  "${PROMOTER_FA}" \
    -pattern   "${NRF1_REGEX}" \
    -outfile   "${DREG_OUT}" \
    -stdout    N

echo "[search_nrf1] dreg output written -> ${DREG_OUT}"

# ── Step 3: parse dreg output -> unique gene list ───────────────────────────
GENE_LIST="${PREFIX}_hit_genes.txt"

echo "[search_nrf1] Parsing dreg output for gene names..."

# dreg report lines that contain a hit look like:
#   Sequence: chr1@11869-11870|DDX11L2
# We extract the gene name after the pipe character.
grep -oP '(?<=\|)[^\s]+' "${DREG_OUT}" | sort -u > "${GENE_LIST}"

NHITS=$(wc -l < "${GENE_LIST}")
echo "[search_nrf1] Unique genes with NRF1 motif hit: ${NHITS}"
echo "[search_nrf1] Gene list written -> ${GENE_LIST}"
echo ""
echo "  First 10 genes:"
head -10 "${GENE_LIST}"
