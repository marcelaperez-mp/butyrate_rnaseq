
library(tidyverse)
library(GEOquery)
options(timeout = 300)

# ---- Counts (CD8) ----
raw <- read.table("data/GSE311754_Counts_CD8.csv.gz",
                  sep = ";", header = FALSE, skip = 1, stringsAsFactors = FALSE)
sample_ids <- strsplit(readLines("data/GSE311754_Counts_CD8.csv.gz", n = 1), ";")[[1]]

cd8 <- raw[, -1]
rownames(cd8) <- raw[, 1]
colnames(cd8) <- sample_ids
cd8 <- round(cd8)   # some values were non-integer

# ---- Metadata ----
gse  <- getGEO("GSE311754", GSEMatrix = TRUE)
meta <- pData(phenoData(gse[[1]]))
cd8_meta <- meta %>% dplyr::filter(description.1 == "Counts_CD8.csv")

coldata <- data.frame(
  sample_id = sub(" .*", "", sub("^Library name: 8-", "", cd8_meta$description)),
  gsm       = rownames(cd8_meta),
  group_raw = cd8_meta$`treatment:ch1`,
  stringsAsFactors = FALSE
)
coldata$butyrate <- factor(ifelse(grepl("^butyrate", coldata$group_raw), "butyrate", "water"),
                           levels = c("water", "butyrate"))
coldata$therapy  <- factor(ifelse(grepl("anti-PD-1", coldata$group_raw), "anti_PD1", "isotype"),
                           levels = c("isotype", "anti_PD1"))
rownames(coldata) <- coldata$sample_id

stopifnot(all(colnames(cd8) %in% rownames(coldata)))
coldata <- coldata[colnames(cd8), ]
stopifnot(identical(rownames(coldata), colnames(cd8)))
print(table(coldata$butyrate, coldata$therapy))

