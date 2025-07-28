suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(emmeans)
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
  library(scDblFinder)
  library(BiocSingular)
  library(dbplyr)
  library(Azimuth)
})

setwd("Douglas_Human_PBMC")

load("output_sct_Integrated/08_Final_Cellscoring_Res05.RData")

############ FIND MARKERS #############

Idents(seuObj_nodb_withHar) <- "SCT_snn_res.0.6"
seuObj_nodb_withHar$seurat_clusters <- seuObj_nodb_withHar$SCT_snn_res.0.6

pdf("output_sct_Integrated/12_UMAP_Final_Res06.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE,cols = c("#F39C12","#8E44AD"), 
              raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

save(seuObj_nodb_withHar, file ="output_sct_Integrated/08_Final_Cellscoring_Res06.RData")

all_markers_clustID <- presto::wilcoxauc(seuObj_nodb_withHar, 'seurat_clusters', assay = 'data')
all_markers_clustID$group <- paste("Cluster",all_markers_clustID$group,sep="_")

all_markers.Sign <- all_markers_clustID %>%
  dplyr::filter(padj < 0.05, logFC > 0)

openxlsx::write.xlsx(all_markers.Sign, 
                     file = "output_sct_Integrated/Res06_PrestoByCluster_Filteredmarkers_padjLT05_logfcGT0.xlsx", 
                     colNames = TRUE,
                     rowNames = FALSE, 
                     borders = "columns",
                     sheetName="Markers")

top10 <- presto::top_markers(all_markers.Sign,n = 10,auc_min = 0.5, pval_max = 0.05)

openxlsx::write.xlsx(top10, 
                     file = "output_sct_Integrated/Res06_PrestoByCluster_Top10.xlsx", 
                     colNames = TRUE,
                     rowNames = FALSE, 
                     borders = "columns",
                     sheetName="Markers")

# The RunAzimuth function can take a Seurat object as input
seuObj_nodb_withHar <- RunAzimuth(seuObj_nodb_withHar, reference = "pbmcref")
head(seuObj_nodb_withHar)

pdf("output_sct_Integrated/16_UMAP_AziPrediction.pdf", width = 12, height = 10)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by="predicted.celltype.l1",
              label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by="predicted.celltype.l2",
              label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p3 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by="predicted.celltype.l3",
              label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p4 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap",
              label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
plot_grid(p1, p2,p3,p4,ncol = 2)
dev.off()