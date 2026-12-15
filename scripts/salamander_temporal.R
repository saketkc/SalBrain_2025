# Temporal (maturation) scoring of salamander dorsal pallium (DP) progenitors.
# A principal curve is fit through the NFIX-aligned PCA space; the position of each
# cell along the curve is its maturation score.
source("scripts/utils.R")
dir.create("plots", showWarnings = FALSE)

sal.stage.colors <- c("#882255", "#CC6677", "#DDCC77", "#999933", "#117733", "#44AA99", "#88CCEE", "#332288")
names(sal.stage.colors) <- c("30", "33", "36", "41", "46", "50", "53", "55")

# DP progenitors = Ward clusters 7 and 10 of the spatially clustered salamander progenitors
sal.full <- readRDS("objects/sal.full.spatial.rds")
Idents(sal.full) <- "hclusters_wardD2"
object <- subset(sal.full, idents = c("7", "10"))
object$Stage <- as.character(object$Stage)
# Stages 30 and 33 are excluded (as in the published analysis)
object <- subset(object, Stage %in% c("36", "41", "46", "50", "53", "55"))

DefaultAssay(object) <- "RNA"
object <- DietSeurat(object = object, assays = "RNA")
# The published run used an earlier build of sal.full.spatial.rds whose gene set lacked
# 30 genes present in the current build; restrict to the 13,135 genes it contained.
object <- subset(object, features = intersect(readLines("data/salamander_DP_genes.txt"), rownames(object)))
object <- KeepExpressedGenes(object)

# Regress technical covariates only; Stage is deliberately NOT regressed
object <- SCTransform(
  object = object,
  vst.flavor = "v2",
  vars.to.regress = c("G2M.Score", "S.Score", "nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo")
) %>% RunPCA()
object <- ProcessObject(object = object, pca.var.thresh = 1, align_PCs_to_gene = "NFIX")

p.learncurve <- LearnPrinCurve(
  object = object,
  reduction.name = "alignedPCA",
  dimnames.to.use = colnames(object@reductions$alignedPCA@cell.embeddings),
  pricu.f = 0.75,
  stretch = 2
)
meta.data <- p.learncurve$meta.data

# Orient the score so it increases with developmental stage
if (cor(meta.data$maturation.score, as.numeric(meta.data$Stage)) < 0) {
  meta.data$maturation.score <- 1 - meta.data$maturation.score
}

ggplot(meta.data, aes(Stage, maturation.score, color = Stage)) +
  ggbeeswarm::geom_quasirandom(size = 1) +
  scale_color_manual(values = sal.stage.colors) +
  stat_summary(geom = "crossbar", color = "red", fun = mean, fun.min = mean, fun.max = mean, fatten = .8, width = 0.8) +
  xlab("Stage") +
  ylab("Maturation score") +
  theme(legend.position = "none")
ggsave("plots/salamander_maturation_score.pdf", width = 8, height = 4)

p1 <- p.learncurve$plot + theme(legend.position = "right", legend.direction = "vertical")
p2 <- DimPlot(object, reduction = "alignedPCA", group.by = "Stage", cols = sal.stage.colors, label = TRUE) + ggtitle("")
p2 | p1
ggsave("plots/salamander_maturation_score_pca_curve.pdf", width = 11, height = 4)

object <- AddMetaData(object = object, metadata = meta.data[, "maturation.score", drop = FALSE])
saveRDS(object = object, "objects/SalDP_temporal_scored.rds")
