
source("scripts/01_load_data.R")
library(DESeq2)
library(ggplot2)

make_dds <- function(counts, coldata) {
  dds <- DESeqDataSetFromMatrix(as.matrix(counts), coldata,
                                design = ~ butyrate + therapy + butyrate:therapy)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  DESeq(dds)
}

# ---- QC before exclusion ----
dds_all <- make_dds(cd8, coldata)
vsd_all <- vst(dds_all, blind = TRUE)
ggsave("figures/pca_before_qc.png",
       plotPCA(vsd_all, intgroup = c("butyrate", "therapy")), width = 7, height = 5, dpi = 300)
write.csv(data.frame(sample = names(colSums(counts(dds_all))),
                     reads  = colSums(counts(dds_all))),
          "results/library_sizes.csv", row.names = FALSE)

# ---- Exclude sample 372 (484K reads vs ~8M median; PC1 outlier) ----
cd8_f     <- cd8[, colnames(cd8) != "372"]
coldata_f <- coldata[colnames(cd8_f), ]
stopifnot(identical(rownames(coldata_f), colnames(cd8_f)))

dds <- make_dds(cd8_f, coldata_f)
vsd <- vst(dds, blind = TRUE)
ggsave("figures/pca_after_qc.png",
       plotPCA(vsd, intgroup = c("butyrate", "therapy")), width = 7, height = 5, dpi = 300)

# ---- Contrasts ----
rn <- resultsNames(dds)
print(rn)
res_but_iso   <- results(dds, name = "butyrate_butyrate_vs_water")
res_pd1_water <- results(dds, name = "therapy_anti_PD1_vs_isotype")
res_int       <- results(dds, name = "butyratebutyrate.therapyanti_PD1")
res_but_pd1   <- results(dds, contrast = list(c("butyrate_butyrate_vs_water",
                                                "butyratebutyrate.therapyanti_PD1")))
for (r in list(res_but_iso, res_pd1_water, res_but_pd1, res_int)) print(summary(r))

res_df <- as.data.frame(res_but_pd1) %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::filter(!is.na(padj)) %>%
  dplyr::arrange(padj)

write.csv(res_df, "results/butyrate_vs_water_antiPD1.csv", row.names = FALSE)
write.csv(as.data.frame(res_pd1_water) %>% tibble::rownames_to_column("gene"),
          "results/antiPD1_vs_isotype_water.csv", row.names = FALSE)

# ---- Volcano ----
library(EnhancedVolcano)
p_volcano <- EnhancedVolcano(res_df, lab = res_df$gene,
                             x = "log2FoldChange", y = "padj",
                             pCutoff = 0.05, FCcutoff = 1,
                             title = "Butyrate vs water (anti-PD-1 mice)", subtitle = NULL,
                             drawConnectors = TRUE, max.overlaps = 15,
                             labSize = 3.5, pointSize = 1.5, xlim = c(-5, 5))
ggsave("figures/volcano_butyrate_antiPD1.png", p_volcano, width = 8, height = 6, dpi = 300)

