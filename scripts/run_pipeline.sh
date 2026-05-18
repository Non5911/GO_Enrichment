#!/usr/bin/env bash
# run_pipeline.sh
# ---------------
# Master script that runs the full GO enrichment pipeline end-to-end.
#
# Steps:
#   1. TSV -> BED (tsv_to_bed.py)
#   2. Extend TSS by 500 bp upstream (bedtools slop)
#   3. Search NRF1 motif in promoters (EMBOSS dreg)
#   4. GO / KEGG enrichment analysis (clusterProfiler in R)
#
# Prerequisites (in the go_enrichment conda env):
#   mamba install bioconda::emboss bioconda::bedtools bioconda::samtools
#   R packages: clusterProfiler, org.Hs.eg.db, enrichplot, ggplot2
#
# Usage:
#   bash run_pipeline.sh <hg38.fa> <human_gene_annotation.tsv.gz>
#
# Example:
#   bash run_pipeline.sh /data/hg38.fa human_gene_annotation.tsv.gz

set -euo pipefail

GENOME_FA="${1:?[ERROR] Provide path to hg38.fa as argument 1}"
ANNOT_TSV="${2:?[ERROR] Provide path to human_gene_annotation.tsv.gz as argument 2}"

echo "============================================================"
echo "  GO Enrichment Pipeline – NRF1 Motif"
echo "============================================================"
echo ""

# ── Step 1: Convert annotation TSV to TSS BED ───────────────────────────────
echo ">>> Step 1: Generating TSS BED file from annotation TSV..."
python tsv_to_bed.py --input "${ANNOT_TSV}" --output tss.bed
echo ""

# ── Step 2: Index genome and extend TSS ─────────────────────────────────────
echo ">>> Step 2: Indexing genome and extending TSS by 500 bp upstream..."

if [[ ! -f "${GENOME_FA}.fai" ]]; then
    echo "[run_pipeline] Generating FASTA index (samtools faidx)..."
    samtools faidx "${GENOME_FA}"
fi

bash extend_promoters.sh "${GENOME_FA}.fai" tss.bed promoters_500bp.bed
echo ""

# ── Step 3: Search for NRF1 motif ───────────────────────────────────────────
echo ">>> Step 3: Searching for NRF1 motif (GCGC..GCGC) with EMBOSS dreg..."
bash search_nrf1_motif.sh "${GENOME_FA}" promoters_500bp.bed nrf1
echo ""

# ── Step 4: GO enrichment in R ───────────────────────────────────────────────
echo ">>> Step 4: Running GO and KEGG enrichment analysis in R..."
Rscript go_enrichment.R nrf1_hit_genes.txt
echo ""

echo "============================================================"
echo "  Pipeline complete!"
echo "  Key outputs:"
echo "    tss.bed               - TSS positions"
echo "    promoters_500bp.bed   - 500 bp upstream windows"
echo "    nrf1_hit_genes.txt    - genes with NRF1 motif in promoter"
echo "    go_bp_results.csv     - GO Biological Process results"
echo "    go_mf_results.csv     - GO Molecular Function results"
echo "    kegg_results.csv      - KEGG pathway results"
echo "    *.png                 - enrichment plots"
echo "============================================================"
