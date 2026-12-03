
source("scripts/02_deseq2.R")
library(clusterProfiler)
library(org.Mm.eg.db)
library(msigdbr)
set.seed(123)   # GSEA uses permutations

up   <- res_df %>% dplyr::filter(padj < 0.05, log2FoldChange > 0) %>% dplyr::pull(gene)
down <- res_df %>% dplyr::filter(padj < 0.05, log2FoldChange < 0) %>% dplyr::pull(gene)

# ---- GO over-representation ----
ego_up   <- enrichGO(up,   universe = res_df$gene, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                     ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1)
ego_down <- enrichGO(down, universe = res_df$gene, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                     ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1)

write.csv(as.data.frame(ego_up),   "results/GO_up.csv",   row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/GO_down.csv", row.names = FALSE)

ggsave("figures/go_up.png",
       dotplot(ego_up, showCategory = 15, title = "GO BP: up with butyrate"),
       width = 9, height = 7, dpi = 300)
ggsave("figures/go_down.png",
       dotplot(ego_down, showCategory = 15, title = "GO BP: down with butyrate"),
       width = 10, height = 8, dpi = 300)

# ---- GSEA (GO BP) ----
ranks <- res_df %>% dplyr::filter(!is.na(stat)) %>% dplyr::arrange(dplyr::desc(stat))
gene_list <- setNames(ranks$stat, ranks$gene)

gsea_go <- gseGO(gene_list, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                 ont = "BP", pvalueCutoff = 0.05)
write.csv(as.data.frame(gsea_go), "results/GSEA_GO_full.csv", row.names = FALSE)

gsea_simple <- clusterProfiler::simplify(gsea_go, cutoff = 0.7, by = "p.adjust", select_fun = min)
ggsave("figures/gsea_go_simplified.png",
       dotplot(gsea_simple, showCategory = 8, split = ".sign", font.size = 9) +
         facet_grid(. ~ .sign),
       width = 11, height = 8, dpi = 300)

# ---- GSEA (Hallmark) ----
hallmark <- msigdbr(species = "Mus musculus", category = "H") %>%
  dplyr::select(gs_name, gene_symbol)   # if deprecated, use collection = "H"
gsea_h <- GSEA(gene_list, TERM2GENE = hallmark, pvalueCutoff = 0.05)
write.csv(as.data.frame(gsea_h), "results/GSEA_hallmark.csv", row.names = FALSE)
ggsave("figures/gsea_hallmark.png",
       dotplot(gsea_h, showCategory = 15, split = ".sign") + facet_grid(. ~ .sign),
       width = 9, height = 8, dpi = 300)

