suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(dplyr)
  library(Matrix)
  library(tidyverse)
  library(ggplot2)
  library(sctransform)
  library(ggrastr)
  library(clustree)
  library(cowplot)
  library(ggpubr)
  library(future)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(EnsDb.Hsapiens.v86)
  library(scDblFinder)
  library(DropletQC)
})

setwd("Douglas_Human_PBMC")

load("output_sct_Integrated/04_SeuratObj_SCT_30pcs_05res_Slimmed.RData")

source("Utils.R")

tmp<-seuObject_integrated_slim
tmp <- ScaleData(tmp)

#Convert into Single Cell Experiment object
sce <- as.SingleCellExperiment(tmp)

### find doublets relaxed parameter
# Doubleting by genotype
sce0 <- scDblFinder(sce,
                    samples="Genotype",
                    #BPPARAM=MulticoreParam(3),
                    nfeatures = 3000,
                    dims = 30,
                    dbr.sd = 0,
                    multiSampleMode="split")

table(sce0$scDblFinder.class)
#singlet doublet 
#5688     149 

table(sce0$scDblFinder.class,sce0$Genotype)
#Coc Ctrl
#singlet 2679 3009
#doublet   67   82

### find doublets stringent parameter
sce1 <- scDblFinder(sce,
                    samples="Genotype",
                    #BPPARAM=MulticoreParam(3),
                    nfeatures = 3000,
                    dims = 30,
                    dbr.sd = 1,
                    multiSampleMode="split")

table(sce1$scDblFinder.class)
#singlet doublet 
#5659     178

table(sce1$scDblFinder.class,sce1$Genotype)
#Coc Ctrl
#singlet 2704 2955
#doublet   42  136

#using strigent threshold
# add in the new column "Doublets" to make if it doublet or singlet
seuObject_integrated_slim@meta.data$Doublets <- sce1$scDblFinder.class

save(seuObject_integrated_slim, file = "output_sct_Integrated/05_SeuObj_withDoublets.RData")

df <- seuObject_integrated_slim@meta.data %>% as.data.frame()
tmp <- table(df$Doublets,df$Genotype) %>% as.data.frame()

pdf("output_sct_Integrated/09_GeneExp_Singlet-Doublet.pdf", width = 4, height = 6)
ggplot(tmp,aes(x=Var2, y=Freq, fill=Var1)) + 
  geom_bar(stat="identity") +
  scale_fill_manual(values=c("orange2", "green3")) +
  geom_text(aes(label=Freq), vjust=3.0,size=3.5) +
  ggtitle("Singlet/Doublet by Genotype") +
  xlab("Sample") +
  ylab("No. of Cells") +
  theme(legend.position="none")
dev.off()

#Subset only singlets (remove Doublets)
seuObject_slim_nodoub <- subset(seuObject_integrated_slim, subset = Doublets == "singlet")

seuObject_slim_nodoub <- processing_seurat_sctransform(seuObject_slim_nodoub, 
                                                       vars_to_regress = c("nUMI","pMito","pRibo"), 
                                                       npcs = 30, 
                                                       res = c(0.3,0.4,0.5,0.6,0.7,0.8))

DefaultAssay(seuObject_slim_nodoub) <- "RNA"
seuObject_slim_nodoub <- NormalizeData(object = seuObject_slim_nodoub, 
                                       normalization.method = "LogNormalize", 
                                       scale.factor = 10000)

save(seuObject_slim_nodoub, file = "output_sct_Integrated/06_SeuratObj_SCT_30pcs_08res_NoDoublet_Reclustered.RData")

pdf("output_sct_Integrated/10_UMAP_NoDoublet_res03.pdf", width = 10, height = 6)
p1 <- DimPlot(object = seuObject_slim_nodoub, group.by = "SCT_snn_res.0.3",reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObject_slim_nodoub, reduction = "umap", label = FALSE, pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

library(harmony)
seuObj_nodb_withHar <- RunHarmony(seuObject_slim_nodoub, assay.use="RNA", group.by.vars = c("Genotype"))
seuObj_nodb_withHar <- RunUMAP(seuObj_nodb_withHar, reduction = "harmony", dims = 1:30)
seuObj_nodb_withHar <- FindNeighbors(seuObj_nodb_withHar, reduction = "harmony", dims = 1:30) 
seuObj_nodb_withHar <- FindClusters(seuObj_nodb_withHar, resolution = c(0.3,0.4,0.5,0.6,0.7,0.8), 
                                    algorithm = 1, n.iter = 1000,graph.name = "SCT_snn")

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res03.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.3',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res04.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.4',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res05.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.5',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res06.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.6',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res07.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.7',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/11_UMAP_NoDoublets_Reclustered_AfterHarmony_Res08.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", group.by = 'SCT_snn_res.0.8',label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE, raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()


Idents(seuObj_nodb_withHar) <- "SCT_snn_res.0.5"
seuObj_nodb_withHar$seurat_clusters <- seuObj_nodb_withHar$SCT_snn_res.0.5

pdf("output_sct_Integrated/12_UMAP_Final_Res05.pdf", width = 13, height = 6)
p1 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = TRUE, raster=FALSE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObj_nodb_withHar, reduction = "umap", label = FALSE,cols = c("#F39C12","#8E44AD"), 
              raster=FALSE,pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

save(seuObj_nodb_withHar, file = "output_sct_Integrated/07_seuObj_30pcs_05res_NoDoublet_Reclustered_withHarmony.RData")


color <- c("#F39C12","#8E44AD")

prop_cell <-  seuObj_nodb_withHar@meta.data %>%
  as.data.frame() %>%
  arrange(seurat_clusters) %>%
  group_by(seurat_clusters,Genotype) %>% 
  summarise(cnt = n()) %>% 
  group_by(seurat_clusters) %>%  
  mutate(percent = 100*round(cnt/sum(cnt), 2)) %>% 
  group_by(seurat_clusters) %>%
  ggbarplot("seurat_clusters", "percent",
            fill = "Genotype", color = "Genotype", palette = color,
            label = TRUE,lab.pos = "in", lab.col = "white") +
  scale_y_continuous(labels = scales::dollar_format(suffix = "%", prefix = "")) +
  rotate_x_text(angle = 45) +
  theme(legend.position="bottom") +
  xlab("")

ggsave("output_sct_Integrated/13_CellProportion_By_Genotype.pdf", plot = prop_cell, width = 25, height = 15, units = "in", dpi = 150)

pdf("output_sct_Integrated/14_UMAP_Nodoublets_SplitBy_Genotype.pdf", width = 10, height = 5)
DimPlot(seuObj_nodb_withHar,raster=FALSE,split.by = "Genotype") + 
  theme(legend.position="none")
dev.off()
