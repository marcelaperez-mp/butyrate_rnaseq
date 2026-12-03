
source("scripts/03_enrichment.R")
library(pheatmap)

# ---- Leave-one-out: drop sample 960 ----
cd8_g     <- cd8_f[, colnames(cd8_f) != "960"]
coldata_g <- coldata_f[colnames(cd8_g), ]
dds_g <- make_dds(cd8_g, coldata_g)
res_g <- results(dds_g, contrast = list(c("butyrate_butyrate_vs_water",
                                          "butyratebutyrate.therapyanti_PD1")))
print(summary(res_g))

ranks_g <- as.data.frame(res_g) %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::filter(!is.na(stat)) %>%
  dplyr::arrange(dplyr::desc(stat))
gene_list_g <- setNames(ranks_g$stat, ranks_g$gene)

set.seed(123)
gsea_g <- gseGO(gene_list_g, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                ont = "BP", pvalueCutoff = 0.05)
write.csv(as.data.frame(gsea_g), "results/GSEA_GO_leave_out_960.csv", row.names = FALSE)

res_full <- as.data.frame(res_but_pd1)
res_loo  <- as.data.frame(res_g)
common <- intersect(rownames(res_full), rownames(res_loo))
r_loo <- cor(res_full[common, "log2FoldChange"], res_loo[common, "log2FoldChange"],
             use = "complete.obs")
writeLines(paste("log2FC correlation, full vs. leave-out-960:", round(r_loo, 3)),
           "results/leave_one_out_correlation.txt")

# ---- Heatmap 1: top 40 genes ----
annot <- as.data.frame(colData(vsd)[, c("butyrate", "therapy")])
top_genes <- res_df %>% dplyr::filter(padj < 0.05) %>%
  dplyr::slice_min(padj, n = 40) %>% dplyr::pull(gene)
pheatmap(assay(vsd)[top_genes, ], scale = "row", annotation_col = annot,
         fontsize_row = 7, clustering_method = "ward.D2",
         main = "Top 40 genes: butyrate vs water (anti-PD-1)",
         filename = "figures/heatmap_top_genes.png", width = 9, height = 9)

# ---- Heatmap 2: cell-cycle genes from top GO terms ----
ego_up_df <- as.data.frame(ego_up)
cc_genes <- intersect(unique(unlist(strsplit(ego_up_df$geneID[1:3], "/"))), rownames(vsd))
pheatmap(assay(vsd)[cc_genes, ], scale = "row", annotation_col = annot,
         fontsize_row = 8, main = "Cell-cycle genes (up with butyrate)",
         filename = "figures/heatmap_cell_cycle.png", width = 9, height = 7)

# ---- Record versions ----
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

