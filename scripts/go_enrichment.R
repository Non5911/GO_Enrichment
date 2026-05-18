suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(enrichplot)
})

args <- commandArgs(trailingOnly = TRUE)
gene_file <- if (length(args) > 0) args[1] else "nrf1_hit_genes.txt"

genes_raw <- readLines(gene_file)
genes_raw <- trimws(genes_raw[nzchar(genes_raw)])
cat(sprintf("[go_enrichment] Genes loaded: %d\n", length(genes_raw)))

gene_df <- bitr(genes_raw, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
cat(sprintf("[go_enrichment] Successfully mapped: %d / %d genes\n", nrow(gene_df), length(genes_raw)))
entrez_ids <- gene_df$ENTREZID

cat("[go_enrichment] Running GO Biological Process enrichment...\n")
ego_BP <- enrichGO(gene=entrez_ids, OrgDb=org.Hs.eg.db, ont="BP",
                   pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
cat(sprintf("[go_enrichment] Significant GO-BP terms: %d\n", nrow(ego_BP)))

cat("[go_enrichment] Running GO Molecular Function enrichment...\n")
ego_MF <- enrichGO(gene=entrez_ids, OrgDb=org.Hs.eg.db, ont="MF",
                   pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
cat(sprintf("[go_enrichment] Significant GO-MF terms: %d\n", nrow(ego_MF)))

cat("[go_enrichment] Running KEGG pathway enrichment...\n")
kk <- enrichKEGG(gene=entrez_ids, organism="hsa", pvalueCutoff=0.05)
cat(sprintf("[go_enrichment] Significant KEGG pathways: %d\n", nrow(kk)))

write.csv(as.data.frame(ego_BP), "go_bp_results.csv", row.names=FALSE)
write.csv(as.data.frame(ego_MF), "go_mf_results.csv", row.names=FALSE)
write.csv(as.data.frame(kk),     "kegg_results.csv",  row.names=FALSE)
cat("[go_enrichment] Results tables written\n")

p1 <- dotplot(ego_BP, showCategory=20, title="GO Biological Process - NRF1 target genes")
ggsave("go_bp_dotplot.png", p1, width=10, height=8, dpi=150)
cat("[go_enrichment] Plot saved -> go_bp_dotplot.png\n")

p2 <- dotplot(ego_MF, showCategory=15, title="GO Molecular Function - NRF1 target genes")
ggsave("go_mf_dotplot.png", p2, width=10, height=7, dpi=150)
cat("[go_enrichment] Plot saved -> go_mf_dotplot.png\n")

p3 <- dotplot(kk, showCategory=15, title="KEGG Pathways - NRF1 target genes")
ggsave("kegg_dotplot.png", p3, width=10, height=7, dpi=150)
cat("[go_enrichment] Plot saved -> kegg_dotplot.png\n")

ego_BP2 <- pairwise_termsim(ego_BP)
p4 <- emapplot(ego_BP2, showCategory=20)
ggsave("go_bp_emapplot.png", p4, width=11, height=9, dpi=150)
cat("[go_enrichment] Plot saved -> go_bp_emapplot.png\n")

cat("\n[go_enrichment] Analysis complete.\n")
