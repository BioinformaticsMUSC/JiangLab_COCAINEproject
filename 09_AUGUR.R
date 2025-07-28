suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(SingleCellExperiment)
  library(scater)
  library(BiocParallel)
  library(ggpubr)
  library(speckle)
  library(magrittr)
  library(broom)
  library(muscat)
  library(Seurat)
  library(clustree)
  library(leiden)
  library(data.table)
  library(cowplot)
  library(CellChat)
  library(BiocSingular)
  library(ComplexHeatmap)
  library(Augur)
})

setwd("/Users/SuganyaSubramanian/Douglas_Human_PBMC")

seurat <- readRDS("output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds")

dir.create("Augur")

seurat$DEAbb <- seurat$Genotype

seurat@meta.data$DEAbb[seurat@meta.data$Genotype == 'Coc'] <- 'BCoc'
seurat@meta.data$DEAbb[seurat@meta.data$Genotype == 'Ctrl'] <- 'ACtrl'

augur1 = calculate_auc(seurat,
                       cell_type_col = "Cell", 
                       label_col = "DEAbb",
                       classifier = "rf", #logistic reg rather than random forest (rf)
                       n_threads = 10)

save(augur1,file = "Augur/Augur_CtrlvsCoc.RData")

pdf("Augur/01_UMAP.pdf", width = 3, height = 3)
plot_umap(augur1, seurat, mode = "rank",
          palette = c("white","red"),cell_type_col = "Cell")
dev.off()

pdf("Augur/02_Lollipop.pdf", width = 3, height = 3)
plot_lollipop(augur1)
dev.off()

p1 <- plot_umap(augur1, seurat, mode = "rank",
                palette = c("white","red"),cell_type_col = "Cell")
p2 <- DimPlot(object = seurat, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
p3 <- plot_lollipop(augur1)

pdf("Augur/03_Augur_Final_Result.pdf", width = 15, height = 5)
plot_grid(p2, p1, p3, ncol =3)
dev.off()