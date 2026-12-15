# Temporal (maturation) scoring of mouse dorsal pallium apical progenitors (Di Bella et al. 2021, E11-E15).
# Same procedure as scripts/salamander_temporal.R.
source("scripts/utils.R")
dir.create("plots", showWarnings = FALSE)

mouse.stage.colors <- c("#882255", "#CC6677", "#44AA99", "#88CCEE", "#332288")
names(mouse.stage.colors) <- c("E11", "E12", "E13", "E14", "E15")

object <- readRDS("objects/DiBella2021_apicalprogenitors_revlognorm.rds")
DefaultAssay(object) <- "RNA"
object$Stage <- object$dibella_meta_orig_ident
object <- DietSeurat(object = object, assays = "RNA")
object <- subset(object, Stage %in% names(mouse.stage.colors))
object <- KeepExpressedGenes(object)

# Regress technical covariates only; Stage is deliberately NOT regressed
object <- SCTransform(
  object = object,
  vst.flavor = "v2",
  vars.to.regress = c("G2M.Score", "S.Score", "nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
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
stage.num <- as.numeric(gsub("E", "", meta.data$Stage))
if (cor(meta.data$maturation.score, stage.num) < 0) {
  meta.data$maturation.score <- 1 - meta.data$maturation.score
}

ggplot(meta.data, aes(Stage, maturation.score, color = Stage)) +
  ggbeeswarm::geom_quasirandom(size = 1) +
  scale_color_manual(values = mouse.stage.colors) +
  stat_summary(geom = "crossbar", color = "red", fun = mean, fun.min = mean, fun.max = mean, fatten = .8, width = 0.8) +
  xlab("Stage") +
  ylab("Maturation score") +
  theme(legend.position = "none")
ggsave("plots/mouse_maturation_score.pdf", width = 8, height = 4)

p1 <- p.learncurve$plot + theme(legend.position = "right", legend.direction = "vertical")
p2 <- DimPlot(object, reduction = "alignedPCA", group.by = "Stage", cols = mouse.stage.colors, label = TRUE) + ggtitle("")
p2 | p1
ggsave("plots/mouse_maturation_score_pca_curve.pdf", width = 11, height = 4)

object <- AddMetaData(object = object, metadata = meta.data[, "maturation.score", drop = FALSE])
saveRDS(object = object, "objects/MouseDP_temporal_scored.rds")
