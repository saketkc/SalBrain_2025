# Heatmap of genes varying along the mediolateral score, grouped into ten gene modules (Fig. 4D).
source("scripts/utils.R")
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(dendsort)
  library(dendextend)
})
dir.create("plots", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

# Published object: score increases from lateral/ventral (0) to medial (1)
object <- readRDS("objects/sal.full.spatial.rds")

# Genes varying along the score (tradeSeq start-vs-end test, p < 0.01), variable and with |logFC| > 0.5
varying <- GetVaryingGenes2(object = object, col.name = "maturation.score.smooth")$startRes.shortlist
gene.attributes <- object@assays$SCT@SCTModel.list[[1]]@feature.attributes
variable.genes <- rownames(gene.attributes)[gene.attributes$residual_variance > 1]
genes <- varying %>%
  filter(gene %in% variable.genes, abs(logFClineage1) > 0.5) %>%
  pull(gene)

# Smooth expression along the score (spline, df = 5)
object <- GetResidual(object, features = genes)
expression <- GetAssayData(object, assay = "SCT", slot = "data")[genes, ]
expression <- expression[rowMeans(expression) > 0, ]
smoothed <- t(apply(expression, 1, SmoothSpline, time.data = object$maturation.score.smooth, df = 5))
colnames(smoothed) <- colnames(expression)

# Gene modules: Ward clustering of the scaled curves, cut into ten
gene.dist <- dist(t(scale(t(smoothed))), method = "manhattan")
gene.tree <- hclust(gene.dist, method = "ward.D")
modules <- cutree(gene.tree, k = 10)
gene.dend <- seriate_dendrogram(as.dendrogram(gene.tree), gene.dist, method = "GW")
gene.order <- as.hclust(dendsort(as.dendrogram(as.hclust(gene.dend))))$order

module.levels <- c("M4", "M2", "M9", "M5", "M6", "M8", "M3", "M7", "M1", "M10")
gene.modules <- data.frame(Gene = rownames(smoothed)[gene.order]) %>%
  mutate(GeneModule = factor(paste0("M", modules[Gene]), levels = module.levels)) %>%
  arrange(GeneModule)
write_tsv(gene.modules, "tables/mediolateral_gene_modules.tsv")

cells <- Cells(object)[order(object$maturation.score)]
scaled <- t(scale(t(smoothed[gene.modules$Gene, cells])))

module.colors <- c(
  M1 = "#ec756d", M2 = "#ebcb2e", M3 = "#b79f0b", M4 = "#7293c8", M5 = "#3ca73f",
  M6 = "#9ec22f", M7 = "#cc3a1b", M8 = "#4cabdc", M9 = "#cc8778", M10 = "#4784a2"
)
ward.colors <- c(
  C1 = "#83c3b8", C2 = "#009fda", C3 = "#3e69ac", C4 = "#e46b6b", C5 = "#e3c148",
  C6 = "#b7d174", C7 = "#68b041", C8 = "#cc3a1b", C9 = "#4cabdc", C10 = "#3ca73f"
)
region.colors <- c(AMY = "#CCBB44", VP = "#C77CFF", DP = "#00A9FF", MP = "#F8766D")
highlight.genes <- c(
  "NHLH1", "FEZF2", "EMX2", "LHX2", "SOX8", "FOXO6", "EMX1", # medial/dorsal
  "NR2F2", "NR2F1", "EPHA3", "TBR1", "EBF4", "PBX3", "SFRP2", "DBX1", # lateral/ventral
  "WNT8B", "SLIT2", "DMRT3", "MEIS2", "SP8", "SFRP1", "IGFBPL1"
)
highlight.genes <- intersect(highlight.genes, gene.modules$Gene)

pdf("plots/mediolateral_heatmap.pdf")
draw(
  Heatmap(
    scaled,
    name = "Scaled expression",
    use_raster = TRUE,
    col = colorRamp2(seq(-2.5, 4, length.out = 11), rev(brewer.pal(11, "RdBu"))),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = FALSE, show_column_names = FALSE,
    row_split = gene.modules$GeneModule,
    left_annotation = rowAnnotation(`Gene module` = gene.modules$GeneModule, col = list(`Gene module` = module.colors)),
    top_annotation = HeatmapAnnotation(
      Ward.cluster = paste0("C", object@meta.data[cells, "hclusters_wardD2"]),
      region = as.character(object@meta.data[cells, "final_annotation"]),
      col = list(Ward.cluster = ward.colors, region = region.colors)
    )
  ) + rowAnnotation(link = anno_mark(
    at = match(highlight.genes, gene.modules$Gene), labels = highlight.genes,
    labels_gp = gpar(fontsize = 10), padding = unit(1, "mm")
  ))
)
dev.off()
