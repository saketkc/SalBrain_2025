# Salamander vs mouse comparison of temporal (maturation-score) gene programs in
# dorsal pallium progenitors.
# Inputs are produced by scripts/salamander_temporal.R and scripts/mouse_temporal.R.
source("scripts/utils.R")
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(GeneOverlap)
  library(eulerr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})
dir.create("plots", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)
set.seed(42)

sal.stage.colors <- c("#882255", "#CC6677", "#DDCC77", "#999933", "#117733", "#44AA99", "#88CCEE", "#332288")
names(sal.stage.colors) <- c("30", "33", "36", "41", "46", "50", "53", "55")
mouse.stage.colors <- c("#882255", "#CC6677", "#44AA99", "#88CCEE", "#332288")
names(mouse.stage.colors) <- c("E11", "E12", "E13", "E14", "E15")
genes.to.highlight <- c("IGF2BP1", "DMRTA1", "CCND1", "NEUROG2", "BCL11A", "NFIA", "HMGN3", "NCAM1", "ID2", "NFIX", "FABP7", "ZBTB20")
LOGFC.CUTOFF <- 0.5

# Heatmap of scaled RNA expression, cells ordered by maturation score.
TemporalHeatmap <- function(object, features, stage.colors, features.to.highlight = NULL) {
  object <- ScaleData(object, features = features, verbose = FALSE)
  metadata <- object@meta.data[, c("maturation.score", "Stage"), drop = FALSE] %>% arrange(maturation.score, Stage)
  data <- GetAssayData(object, assay = "RNA", slot = "scale.data")[features, rownames(metadata)]
  data <- as.matrix(MinMax(data, min = -2.5, max = 2.5))

  col.anno <- HeatmapAnnotation(
    df = metadata,
    col = list(
      Stage = stage.colors,
      maturation.score = colorRamp2(seq(0, 1, length.out = 9), brewer.pal(9, "Blues"))
    ),
    annotation_legend_param = list(direction = "horizontal")
  )
  p <- Heatmap(
    data,
    name = "Scaled expression",
    col = colorRamp2(seq(-2.5, 2.5, length.out = 50), PurpleAndYellow()),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_names = is.null(features.to.highlight),
    row_names_gp = gpar(fontsize = 5),
    top_annotation = col.anno,
    use_raster = FALSE,
    heatmap_legend_param = list(at = seq(-2.5, 2.5, length.out = 11), direction = "horizontal")
  )
  if (!is.null(features.to.highlight)) {
    features.to.highlight <- intersect(features.to.highlight, rownames(data))
    p <- p + rowAnnotation(link = anno_mark(
      at = match(features.to.highlight, rownames(data)),
      labels = features.to.highlight,
      labels_gp = gpar(fontsize = 10), padding = unit(1, "mm")
    ))
  }
  draw(p, merge_legend = TRUE, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
}

# Expression of each feature along the maturation score, salamander (top) and mouse (bottom)
TrendPlots <- function(features, method) {
  plots <- list()
  for (species in c("Salamanders", "Mouse")) {
    obj <- if (species == "Salamanders") sal else mouse
    Idents(obj) <- "all"
    for (feature in features) {
      plots[[paste(species, feature)]] <- FeatureScatter(obj, feature1 = "maturation.score", feature2 = paste0("sct_", feature)) +
        geom_smooth(method = method) + scale_color_manual(values = "black") + NoLegend() + ylab(feature) + ggtitle(species)
    }
  }
  wrap_plots(plots, nrow = 2)
}

GOPlot <- function(up.genes, down.genes, universe) {
  enrich <- function(genes) enrichGO(gene = genes, keyType = "SYMBOL", ont = "BP", universe = universe, OrgDb = org.Hs.eg.db)
  (dotplot(enrich(up.genes)) + ggtitle("Upregulated")) | (dotplot(enrich(down.genes)) + ggtitle("Downregulated"))
}

sal <- readRDS("objects/SalDP_temporal_scored.rds")
mouse <- readRDS("objects/MouseDP_temporal_scored.rds")

# Genes detected (modelled by SCTransform) in both species form the background universe
master.common.genes <- intersect(
  rownames(sal@assays$SCT@SCTModel.list[[1]]@feature.attributes),
  rownames(mouse@assays$SCT@SCTModel.list[[1]]@feature.attributes)
)
writeLines(master.common.genes, "tables/sal_mouse_common_genes.txt")

# Markers of maturation-score tertiles (early / mid / late) in each species
TertileMarkers <- function(object) {
  object$maturation.score.quantile <- Hmisc::cut2(object$maturation.score, g = 3)
  levels(object$maturation.score.quantile) <- c("Q1", "Q2", "Q3")
  DefaultAssay(object) <- "RNA"
  object <- NormalizeData(object)
  Idents(object) <- "maturation.score.quantile"
  markers <- FindAllMarkers(object, logfc.threshold = 0.1, only.pos = TRUE)
  list(object = object, markers = markers %>% filter(avg_log2FC > 0.1, pct.1 > 0.25))
}
sal.out <- TertileMarkers(sal)
mouse.out <- TertileMarkers(mouse)
sal <- sal.out$object
mouse <- mouse.out$object
common.markers <- intersect(unique(sal.out$markers$gene), unique(mouse.out$markers$gene))

# Genes varying along the maturation score (tradeSeq start-vs-end test, p < 0.01)
varying.sal <- GetVaryingGenes2(object = sal, col.name = "maturation.score", genes.to.test = common.markers)$startRes.shortlist
varying.mouse <- GetVaryingGenes2(object = mouse, col.name = "maturation.score", genes.to.test = common.markers)$startRes.shortlist
write_csv(varying.sal, "tables/salamander_varying_genes.csv")
write_csv(varying.mouse, "tables/mouse_varying_genes.csv")

# Strongly varying genes: |logFC| > 0.5 within each species
strong.sal <- varying.sal %>% filter(abs(logFClineage1) > LOGFC.CUTOFF)
strong.mouse <- varying.mouse %>% filter(abs(logFClineage1) > LOGFC.CUTOFF)
write_csv(strong.sal, "tables/salamander_varying_genes_strong.csv")
write_csv(strong.mouse, "tables/mouse_varying_genes_strong.csv")

# Conserved temporal genes: |logFC| > 0.5 in the same direction in both species
conserved <- bind_rows(varying.sal, varying.mouse) %>%
  group_by(gene) %>%
  summarise(
    n_pos = sum(logFClineage1 > LOGFC.CUTOFF),
    n_neg = sum(logFClineage1 < -LOGFC.CUTOFF),
    avglogfc = mean(logFClineage1)
  ) %>%
  filter(gene %in% master.common.genes, n_pos == 2 | n_neg == 2) %>%
  arrange(avglogfc)
write_tsv(conserved, "tables/sal_mouse_conserved_temporal_genes.tsv")
conserved.up <- conserved %>%
  filter(n_pos == 2) %>%
  pull(gene)
conserved.down <- conserved %>%
  filter(n_neg == 2) %>%
  pull(gene)

# Mouse has many more cells: downsample each tertile to the salamander total for display
Idents(mouse) <- "maturation.score.quantile"
mouse.sampled <- subset(mouse, downsample = ncol(sal))

pdf("plots/salamander_varying_genes_heatmap.pdf", width = 8, height = 11)
TemporalHeatmap(sal, varying.sal$gene[order(varying.sal$logFClineage1)], sal.stage.colors)
dev.off()

pdf("plots/mouse_varying_genes_heatmap.pdf", width = 8, height = 11)
TemporalHeatmap(mouse.sampled, varying.mouse$gene, mouse.stage.colors)
dev.off()

pdf("plots/salamander_conserved_genes_heatmap.pdf", width = 5, height = 5)
TemporalHeatmap(sal, conserved$gene, sal.stage.colors, features.to.highlight = genes.to.highlight)
dev.off()

pdf("plots/mouse_conserved_genes_heatmap.pdf", width = 5, height = 5)
TemporalHeatmap(mouse.sampled, conserved$gene, mouse.stage.colors, features.to.highlight = genes.to.highlight)
dev.off()

# Overlap of strongly varying genes between species (Fisher's exact test against the common-gene universe)
print(testGeneOverlap(newGeneOverlap(
  listA = strong.sal$gene, listB = strong.mouse$gene,
  genome.size = length(master.common.genes)
)))

pdf("plots/sal_mouse_varying_genes_venn.pdf", width = 8, height = 8)
plot(euler(list(Salamanders = strong.sal$gene, Mouse = strong.mouse$gene)),
  fills = c("lightblue", "lightcoral"), alpha = 0.7, labels = list(font = 2),
  edges = list(col = "black", lwd = 2), quantities = TRUE
)
dev.off()

# Direction-aware overlap: salamander up/down vs mouse up/down
gom.self <- newGOM(
  gsetA = list(`Sal-Up` = strong.sal %>% filter(logFClineage1 > 0) %>% pull(gene), `Sal-Down` = strong.sal %>% filter(logFClineage1 < 0) %>% pull(gene)),
  gsetB = list(`Mouse-Up` = strong.mouse %>% filter(logFClineage1 > 0) %>% pull(gene), `Mouse-Down` = strong.mouse %>% filter(logFClineage1 < 0) %>% pull(gene)),
  genome.size = length(master.common.genes)
)
pdf("plots/sal_mouse_up_down_overlap_heatmap.pdf", width = 8, height = 8)
drawHeatmap(gom.self, what = "odds.ratio")
dev.off()

# Overlap of conserved genes with early/late apical progenitor genes from Telley et al. 2019
telley <- read_csv("data/Telley2019_temporal_genes.csv", show_col_types = FALSE) %>%
  mutate(gene = toupper(`Gene symbol`)) %>%
  filter(gene %in% master.common.genes)
gom.telley <- newGOM(
  gsetA = list(OurIncreasing = conserved.up, OurDecreasing = conserved.down),
  gsetB = list(Early = telley %>% filter(Specificity == "Early") %>% pull(gene), Late = telley %>% filter(Specificity == "Late") %>% pull(gene)),
  genome.size = length(master.common.genes)
)
pdf("plots/sal_mouse_conserved_vs_Telley_overlap.pdf")
drawHeatmap(gom.telley)
dev.off()

TrendPlots(intersect(conserved$gene, telley$gene), method = "glm") + plot_annotation(title = "Conserved genes shared with Telley et al. 2019")
ggsave("plots/sal_mouse_Telley_genes_trends.pdf", width = 12, height = 8.5)

# Example conserved genes along the maturation score and by stage
example.genes <- c("ZBTB20", "NFIA", "NFIX")
TrendPlots(example.genes, method = "loess")
ggsave("plots/sal_mouse_example_genes_trends.pdf", width = 11.5, height = 6)

stage.plots <- list()
for (species in c("Salamanders", "Mouse")) {
  obj <- if (species == "Salamanders") sal else mouse
  Idents(obj) <- "Stage"
  cols <- if (species == "Salamanders") sal.stage.colors else mouse.stage.colors
  for (feature in example.genes) {
    stage.plots[[paste(species, feature)]] <- VlnPlot(obj, features = feature, cols = cols) + NoLegend() + ggtitle(paste(species, feature))
  }
}
wrap_plots(stage.plots, nrow = 2)
ggsave("plots/sal_mouse_example_genes_by_stage.pdf", width = 11.5, height = 6)

# GO enrichment (biological process) against the common-gene universe
GOPlot(conserved.up, conserved.down, master.common.genes)
ggsave("plots/sal_mouse_conserved_genes_GO.pdf", width = 11, height = 5)
GOPlot(strong.sal %>% filter(logFClineage1 > 0) %>% pull(gene), strong.sal %>% filter(logFClineage1 < 0) %>% pull(gene), master.common.genes)
ggsave("plots/salamander_varying_genes_GO.pdf", width = 11, height = 5)
GOPlot(strong.mouse %>% filter(logFClineage1 > 0) %>% pull(gene), strong.mouse %>% filter(logFClineage1 < 0) %>% pull(gene), master.common.genes)
ggsave("plots/mouse_varying_genes_GO.pdf", width = 11, height = 5)
