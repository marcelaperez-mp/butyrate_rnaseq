# Butyrate and anti-PD-1 in tumor-infiltrating CD8+ T cells: bulk RNA-seq reanalysis

Differential expression and pathway analysis of public mouse RNA-seq data
(GEO: [GSE311754](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311754))
in R using DESeq2 and clusterProfiler.

## Background
Butyrate, a short-chain fatty acid produced by gut bacteria, has been
reported to improve anti-PD-1 efficacy in tumor-bearing mice. This project
reanalyzes the CD8+ T cell count matrix from the dataset to ask which
transcriptional programs butyrate is associated with. I did not generate
the data; this is an independent reanalysis of publicly deposited counts.

## Data
- Source: GEO GSE311754, `GSE311754_Counts_CD8.csv.gz` (raw counts, gene symbols)
- Model: B16-OVA melanoma in mice; 2x2 design (water/butyrate x isotype/anti-PD-1)
- 18 CD8+ T cell samples; 17 after QC. Group sizes: 4 / 4 / 4 / 5

## Methods
1. Loaded the semicolon-delimited counts, rounded non-integer values, and
   matched samples to GEO metadata
2. QC: library sizes and PCA on variance-stabilized counts
3. DESeq2 with design `~ butyrate + therapy + butyrate:therapy`
4. Kept genes with >=10 counts in >=4 samples (~12.5k genes tested)
5. Thresholds: padj < 0.1 for DESeq2 summary counts; padj < 0.05 for
   enrichment input; volcano plot also uses |log2FC| > 1
6. GO Biological Process over-representation, GO GSEA, and Hallmark GSEA
   (clusterProfiler, msigdbr), ranking genes by the Wald statistic
7. Leave-one-out sensitivity analysis for sample 960

## Key findings
- Anti-PD-1 had the strongest effect (1,497 genes at padj < 0.1 vs.
  isotype in water-treated mice); therapy drove PC1 in the PCA.
- Under anti-PD-1, butyrate was associated with higher expression of
  cell-cycle, DNA replication, and chromosome segregation programs
  (E2F targets, G2M checkpoint, mitotic spindle in Hallmark) and lower
  expression of T cell activation/differentiation, cell adhesion, and
  inflammatory signaling (TNFa/NF-kB, IL6/JAK/STAT3, IL2/STAT5,
  interferon-gamma).
- The proliferation signal was robust to removing sample 960: pathway
  enrichment kept its direction and significance, and gene-level log2FC
  correlated at r = 0.95 with the full analysis. Individual-gene hit
  counts were less stable (142 up / 294 down at padj < 0.1 with all
  samples vs. 51 / 186 without 960), partly due to reduced power.
- The metabolic changes mentioned in the dataset summary were not
  recovered: oxidative phosphorylation, glycolysis, mTORC1 signaling,
  and fatty acid metabolism were not significant in Hallmark GSEA.

## Figures
![PCA after QC](figures/pca_after_qc.png)
![Volcano](figures/volcano_butyrate_antiPD1.png)
![Hallmark GSEA](figures/gsea_hallmark.png)
![Cell-cycle heatmap](figures/heatmap_cell_cycle.png)

## QC decisions
- **Sample 372 excluded:** ~484K reads vs. a median of ~8M, and it was the
  only extreme PC1 outlier (it drove 68% of PC1 variance; PC1 fell to 34%
  after removal).
- **Sample 960 retained** (normal library size, ~10.6M reads) but flagged
  as the strongest butyrate + anti-PD-1 sample; see the leave-one-out
  result above.

## Limitations
- 4-5 replicates per group, so low power
- Bulk RNA-seq cannot separate cell-state shifts from changes in cell mix
- Results are associations, not causal claims
- Some Hallmark sets (estrogen, myogenesis, EMT) are not T cell biology;
  they likely reflect shared genes and were not interpreted
- Count values were non-integer for some genes and were rounded
- No published paper was available to compare against at the time of analysis

## Reproducing
1. Download `GSE311754_Counts_CD8.csv.gz` from GEO into `data/`
2. Install: DESeq2, clusterProfiler, org.Mm.eg.db, GEOquery, tidyverse,
   pheatmap, EnhancedVolcano, msigdbr
3. In R, from the project folder: `source("scripts/04_robustness_and_heatmaps.R")`
   (takes a few minutes; package versions are in `results/sessionInfo.txt`)