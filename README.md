# NRF1 Motif Search & GO Enrichment Analysis

**Computational Biology Assignment**  
**Student:** Chirag | Roll No: 24114027  
**Topic:** Transcription Factor Motif Search + Gene Ontology Enrichment

---

## Overview

This project identifies human genes that have the **NRF1 transcription factor recognition sequence** (`GCGC..GCGC`) in their promoter regions, then performs **GO and KEGG enrichment analysis** to understand their biological functions.

NRF1 (Nuclear Respiratory Factor 1) is a well-known transcription factor that regulates genes involved in **mitochondrial biogenesis** and energy metabolism.

---

## Pipeline

```
human_gene_annotation.tsv.gz
        │
        ▼ Step 1: tsv_to_bed.py
      tss.bed  (TSS positions for all human genes)
        │
        ▼ Step 2: extend_promoters.sh  (bedtools slop)
  promoters_500bp.bed  (500 bp upstream of each TSS)
        │
        ▼ Step 3: search_nrf1_motif.sh  (EMBOSS dreg)
  nrf1_hit_genes.txt  (genes with GCGC..GCGC in promoter)
        │
        ▼ Step 4: go_enrichment.R  (clusterProfiler)
  GO-BP / GO-MF / KEGG plots + CSV results
```

---

## Repository Structure

```
NRF1-GO-Enrichment/
├── scripts/
│   ├── tsv_to_bed.py          # Step 1: Convert annotation TSV to TSS BED
│   ├── extend_promoters.sh    # Step 2: Extend TSS by 500 bp upstream
│   ├── search_nrf1_motif.sh   # Step 3: Search NRF1 motif with EMBOSS dreg
│   ├── go_enrichment.R        # Step 4: GO and KEGG enrichment analysis
│   └── run_pipeline.sh        # Master script — runs all 4 steps
├── data/
│   └── human_gene_annotation.tsv.gz   # Input: Ensembl gene annotation
├── results/
│   ├── go_bp_dotplot.png      # GO Biological Process dotplot
│   ├── go_mf_dotplot.png      # GO Molecular Function dotplot
│   ├── go_bp_emapplot.png     # GO BP enrichment map
│   └── kegg_dotplot.png       # KEGG pathway dotplot
└── README.md
```

---

## Setup

### 1. Install Miniforge
```bash
# Download from: https://github.com/conda-forge/miniforge
bash Miniforge3-Linux-x86_64.sh
```

### 2. Create and activate environment
```bash
mamba create -n go_enrichment python=3.12
mamba activate go_enrichment
```

### 3. Install dependencies
```bash
# Bioinformatics tools
mamba install bioconda::emboss bioconda::bedtools bioconda::samtools

# R packages (run inside R)
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"))
install.packages("ggplot2")
```

### 4. Download hg38 genome
```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz
```

> **Windows users:** Install WSL first, then run everything inside WSL.

---

## Running the Pipeline

```bash
mamba activate go_enrichment
bash scripts/run_pipeline.sh /path/to/hg38.fa data/human_gene_annotation.tsv.gz
```

Or run each step individually:

```bash
# Step 1: TSS BED
python scripts/tsv_to_bed.py \
    --input data/human_gene_annotation.tsv.gz \
    --output tss.bed

# Step 2: Extend promoters 500 bp upstream
bash scripts/extend_promoters.sh hg38.fa.fai tss.bed promoters_500bp.bed

# Step 3: Search NRF1 motif
bash scripts/search_nrf1_motif.sh hg38.fa promoters_500bp.bed nrf1

# Step 4: GO enrichment
Rscript scripts/go_enrichment.R nrf1_hit_genes.txt
```

---

## NRF1 Motif

```
GCGC..GCGC
```
Where `.` = any single nucleotide (2 wildcards). This is the recognition sequence for **NRF1 (Nuclear Respiratory Factor 1)**.

---

## Results Summary

### GO Biological Process
Top enriched terms confirm NRF1's known role:
- **Mitochondrion organization** (highest GeneRatio)
- Oxidative phosphorylation
- Electron transport chain
- Cellular/aerobic respiration
- ATP synthesis

### GO Molecular Function
- Electron transfer activity
- Transmembrane transporter activity
- DNA helicase activity

### KEGG Pathways
- Pathways of neurodegeneration
- Parkinson / Alzheimer / Huntington disease
- Oxidative phosphorylation
- Mitophagy

> These results are consistent with NRF1's well-established role in regulating mitochondrial function and energy metabolism.

---

## Output Files

| File | Description |
|---|---|
| `tss.bed` | TSS positions for all human genes |
| `promoters_500bp.bed` | 500 bp promoter windows |
| `nrf1_hit_genes.txt` | Genes with NRF1 motif in promoter |
| `go_bp_results.csv` | GO Biological Process enrichment table |
| `go_mf_results.csv` | GO Molecular Function enrichment table |
| `kegg_results.csv` | KEGG pathway enrichment table |
| `results/*.png` | Enrichment plots |

---

## References

- [NRF1 Transcription Factor (Nature)](https://www.nature.com/articles/nbt0308-303)
- [clusterProfiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html)
- [EMBOSS dreg](https://anaconda.org/bioconda/emboss)
- [bedtools slop](https://bedtools.readthedocs.io/en/latest/content/tools/slop.html)
- [Human TF database](https://www.sciencedirect.com/science/article/pii/S0092867418301065)
