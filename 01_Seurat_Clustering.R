suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(tidyverse)
  library(ggplot2)
  library(sctransform)
  library(hdf5r) #install.packages("hdf5r")
  library(ggrastr)
  library(clustree)
  library(cowplot)
  library(DropletQC)
})

setwd("Douglas_Human_PBMC")

Coc <- Read10X_h5("cellbender_out/Coc_filtered.h5", use.names = TRUE, unique.features = TRUE)
Ctrl <- Read10X_h5("cellbender_out/Ctrl_filtered.h5", use.names = TRUE, unique.features = TRUE)


Coc_obj <- CreateSeuratObject(counts = Coc,min.features = 100)
Coc_obj #20030 features across 2781 samples within 1 assay


Ctrl_obj <- CreateSeuratObject(counts = Ctrl,min.features = 100)
Ctrl_obj #20030 features across 3154 samples within 1 assay


##### Merge all ########
seuObject <- merge(Coc_obj,
                   y = c(Ctrl_obj),
                   add.cell.ids = c("Coc","Ctrl"),
                   project = "Shikhar_TIL_BC")

########## Mito column ##########

seuObject[["pMito"]] <- PercentageFeatureSet(seuObject, pattern = "^MT-")
seuObject[["pRibo"]] <- PercentageFeatureSet(seuObject, pattern = "^RP[SL]")

seuObject@meta.data <- seuObject@meta.data %>%
  rownames_to_column("Cell") %>%
  mutate(Genotype = sapply(X = strsplit(colnames(seuObject), split = "_"), FUN = "[", 1)) %>%
  dplyr::rename(nUMI = nCount_RNA, nGene = nFeature_RNA) %>%
  column_to_rownames("Cell")

head(seuObject@meta.data)

seuObject
#An object of class Seurat 
#21862 features across 12467 samples within 1 assay 
#Active assay: RNA (21862 features, 0 variable features)

##########STEP6############# Save Seurat data

dir.create("output_sct_Integrated")

save(seuObject,file="output_sct_Integrated/01_SeuratObj_Unfilt.RData")
#Coc - #F39C12
#Ctrl - #8E44AD

##########STEP7#############check data with plots
#QC plot 1
pdf("output_sct_Integrated/01_Quality_Control_plots.pdf", width=8,height=4)
feats <- c("nUMI", "nGene", "pMito")
VlnPlot(seuObject, group.by = "Genotype", raster=FALSE, cols = c('#F39C12','#8E44AD'),
        features = feats, pt.size = 0, ncol = 4)+ 
  NoLegend()
dev.off()

#QC plot 2
pdf("output_sct_Integrated/02_Quality_Control_Scatter.pdf", width=5,height=4)
FeatureScatter(seuObject, "nUMI", "nGene", group.by = "Genotype", pt.size = 0)
dev.off()

#QC plot 3
# Visualize the correlation between genes detected and number of UMIs. D
# Determine whether strong presence of cells with low numbers of genes/UMIs
scatter <- seuObject@meta.data %>% 
  ggplot(aes(x=nUMI, y=nGene, color=pMito)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 500) +
  geom_hline(yintercept = 250) +
  facet_wrap(~Genotype)
ggsave("output_sct_Integrated/03_GeneXUMI.pdf", plot = scatter, width = 6, height = 4, units = "in", dpi = 150)

##-------------------------------------------------------
## DATA FILTERING - Step 9
##-------------------------------------------------------

#####################
## Remove MT genes ##
#####################
mito_filtered <- seuObject@assays$RNA@counts[-grep("^MT-",rownames(seuObject@assays$RNA@counts)),]

# Initialize the Seurat object with the raw (non-normalized data).
seuObject_final <- seuObject[!grepl("^MT-",rownames(seuObject)),]

seuObject_final
#An object of class Seurat 
#20017 features across 5935 samples within 1 assay
#Active assay: RNA (20017 features, 0 variable features)
#2 layers present: counts.1, counts.2

save(seuObject_final,file="output_sct_Integrated/02_SeuratObj_final.RData")

seuObject_filt <- subset(x = seuObject_final, 
                         subset = nUMI < 50000 & pMito < 15)

table(seuObject_filt$Genotype)
#Coc Ctrl 
#2746 3091

pdf("output_sct_Integrated/01a_Quality_Control_plots_Genotype_afterfilt.pdf", width=8,height=4)
feats <- c("nUMI", "nGene", "pMito")
VlnPlot(seuObject_filt, group.by = "Genotype", raster=FALSE,cols = c('#F39C12','#8E44AD'),
        features = feats, pt.size = 0, ncol = 4)+ 
  NoLegend()
dev.off()

save(seuObject_filt,file="output_sct_Integrated/02_SeuratObj_QCFilt_numi50k_pmito15.RData")

#Cell Count per Sample Barplot
df <- table(seuObject_filt$Genotype) %>% as.data.frame()
df

pdf("output_sct_Integrated/04a_CellCountbySample_filt.pdf",width = 4,height = 5)
ggplot(df,aes(x=Var1, y=Freq, fill=Var1)) + 
  geom_bar(stat="identity") +
  scale_fill_manual(values=c("#F39C12","#8E44AD")) +
  geom_text(aes(label=Freq), vjust=-0.3, size=3.5) +
  ggtitle("Cell Counts by Sample") +
  xlab("Sample") +
  ylab("nCells") + #ylim(0,15000) +
  theme(legend.position="none")
dev.off()

df <- table(seuObject_final$Genotype) %>% as.data.frame()
df

pdf("output_sct_Integrated/04_CellCountbySample_unfilt.pdf",width = 4,height = 5)
ggplot(df,aes(x=Var1, y=Freq, fill=Var1)) + 
  geom_bar(stat="identity") +
  scale_fill_manual(values=c("#F39C12","#8E44AD")) +
  geom_text(aes(label=Freq), vjust=-0.3, size=3.5) +
  ggtitle("Cell Counts by Sample") +
  xlab("Sample") +
  ylab("nCells") + 
  theme(legend.position="none")
dev.off()


##-------------------------------------------------------
## DATA INTEGRATION
##-------------------------------------------------------
options(future.globals.maxSize = 8000 * 1024^2)

seuObject_filt <- NormalizeData(seuObject_filt)
seuObject_filt <- FindVariableFeatures(seuObject_filt)
seuObject_filt <- ScaleData(seuObject_filt)
seuObject_filt <- RunPCA(seuObject_filt)

seuObject_integrated <- IntegrateLayers(object = seuObject_filt, 
                                   method = CCAIntegration, 
                                   orig.reduction = "pca", 
                                   new.reduction = "integrated.cca",
                                   verbose = FALSE)
# re-join layers after integration
seuObject_integrated[["RNA"]] <- JoinLayers(seuObject_integrated[["RNA"]])

seuObject_integratedd <- ScaleData(seuObject_integratedd, 
                                  features = NULL,
                                  vars.to.regress = c("nUMI", "pMito"))

seuObject_integratedd <- RunPCA(object = seuObject_integratedd, 
                               features=NULL, 
                               weight.by.var = TRUE, 
                               ndims.print = 1:5, 
                               nfeatures.print = 30, 
                               npcs = 30,#50
                               reduction.name = "pca")

seuObject_integratedd <- FindNeighbors(object = seuObject_integratedd,
                                      reduction = "pca",
                                      dims = 1:30,
                                      nn.eps = 0.5)

seuObject_integratedd <- FindClusters(object = seuObject_integratedd,
                                     resolution = c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8),
                                     algorithm = 1,
                                     n.iter = 1000)

pdf("output_sct_Integrated/05_Clustree-Data_Integrated.pdf", width = 15, height = 6)
clustree(seuObject_integratedd@meta.data, prefix = "integrated_snn_res.", node_colour = "sc3_stability")
dev.off()

# Select the RNA counts slot to be the default assay
DefaultAssay(seuObject_integratedd) <- "RNA"

Idents(object = seuObject_integratedd) <- "integrated_snn_res.0.5"

seuObject_integratedd <- RunUMAP(object = seuObject_integratedd,
                                reduction = "pca",
                                dims = 1:30)

seuObject_integratedd <- NormalizeData(object = seuObject_integratedd,
                                      normalization.method = "LogNormalize",
                                      scale.factor = 10000)

save(seuObject_integratedd, file = "output_sct_Integrated/03_SeuratObj_SCT_30pcs_05res.RData")

pdf("output_sct_Integrated/06_UMAP_Integrated.pdf", width = 10, height = 6)
p1 <- DimPlot(object = seuObject_integratedd, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuObject_integratedd, reduction = "umap", label = FALSE, pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_sct_Integrated/07_UMAP_Integrated_splitby.pdf", width = 10, height = 6)
DimPlot(object = seuObject_integratedd, reduction = "umap", label = FALSE, pt.size = 0.5, split.by = "Genotype")
dev.off()

seuObject_integratedd_slim <- DietSeurat(seuObject_integratedd, 
                                        counts = TRUE, 
                                        data = TRUE, 
                                        scale.data = FALSE,
                                        assays="RNA",
                                        dimreducs = c("pca","umap"))
seuObject_integratedd_slim[["RNA"]] <- JoinLayers(seuObject_integratedd_slim[["RNA"]])

save(seuObject_integratedd_slim, file = "output_sct_Integrated/04_SeuratObj_SCT_30pcs_05res_Slimmed.RData")
