setwd("Douglas_Human_PBMC")

dir.create('output_Relabel')

###2. Load Labels data
Idents(seuObj_nodb_withHar) <- "seurat_clusters"
Labels <- read.table("output_sct_Integrated/Labels_clusters.txt",header=T,sep="\t")

#Step2: Get labels
current.cluster.ids <- Labels$seurat_clusters
new.cluster.ids <- as.character(Labels$Cell)

current.cluster.ids
new.cluster.ids

##Step 3: Rename cluster with new Labels
seuObj_nodb_withHar@active.ident <- plyr::mapvalues(x = seuObj_nodb_withHar@active.ident, 
                                                    from = current.cluster.ids, 
                                                    to = new.cluster.ids)


### Add New column - Cell with corresponding Labels
seuObj_nodb_withHar@meta.data$Cell <- seuObj_nodb_withHar@active.ident

seuObj_nodb_withHar@meta.data <- seuObj_nodb_withHar@meta.data %>% 
  mutate(Cell_Class = case_when(grepl("CD4", Cell) ~ "CD4T",
                                grepl("CD8", Cell) ~ "CD8T",
                                grepl("NK", Cell) ~ "NK",
                                grepl("Platelets", Cell) ~ "Platelets",
                                grepl("RBC", Cell) ~ "RBC",
                                grepl("BC", Cell) ~ "BC",
                                grepl("DC", Cell) ~ "DC",
                                grepl("Mono", Cell) ~ "Mono",
                                grepl("Undef", Cell) ~ "Undef",
                                .default = "Others"))

##Save new Seurat data
save(seuObj_nodb_withHar,file = "output_Relabel/01_SeuObj_Res06_labelled.RData")

##Removing RBC cell cluster and reclustering
dir.create('output_Relabel_noRBC')
seuPBMC <- subset(seuObj_nodb_withHar, subset = Cell %in% c('RBC'), invert=TRUE)
table(seuPBMC$Cell)
library(harmony)

seuPBMC <- RunHarmony(seuPBMC, assay.use="RNA", group.by.vars = c("Genotype"))
seuPBMC <- RunUMAP(seuPBMC, reduction = "harmony", dims = 1:30)
seuPBMC <- FindNeighbors(seuPBMC, reduction = "harmony", dims = 1:30) 
seuPBMC <- FindClusters(seuPBMC, resolution = c(0.3,0.4,0.5,0.6,0.7,0.8), 
                        algorithm = 1, n.iter = 1000,graph.name = "SCT_snn")

save(seuPBMC,file = "output_Relabel_noRBC/01_SeuObj_Res06_labelled_noRBC.RData")

Idents(seuPBMC) <- "Cell"
pdf("output_Relabel_noRBC/01_UMAP_Labelled.pdf", width = 7, height = 6)
DimPlot(object = seuPBMC, raster=FALSE,
        reduction = "umap", label = TRUE, pt.size = 0.5) + 
  theme(legend.position="none") #+ xlim(-15,10)
dev.off()

pdf("output_Relabel_noRBC/01a_UMAP_Labelled_CellClass.pdf", width = 7, height = 6)
DimPlot(object = seuPBMC, raster=FALSE,group.by = "Cell_Class",
        reduction = "umap", label = TRUE, pt.size = 0.5) + 
  theme(legend.position="none") #+ xlim(-15,10)
dev.off()

pdf("output_Relabel_noRBC/02_UMAP_Labelled_Groupby_Genotype.pdf", width = 12, height = 6)
p1 <- DimPlot(object = seuPBMC, raster=FALSE, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
p2 <- DimPlot(object = seuPBMC, raster=FALSE, cols = c("#F39C12","#8E44AD"),
              reduction = "umap", label = FALSE, pt.size = 0.5, group.by="Genotype")
plot_grid(p1, p2)
dev.off()

pdf("output_Relabel_noRBC/03_UMAP_Labelled_withclusters.pdf", width = 13, height = 6)
p2 <- DimPlot(object = seuPBMC, group.by = "seurat_clusters",raster=FALSE, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
p1 <- DimPlot(object = seuPBMC, raster=FALSE, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
plot_grid(p1, p2)
dev.off()

pdf("output_Relabel_noRBC/04a_UMAP_Labelled_Splitby_Genotype.pdf", width = 13, height = 6)
DimPlot(object = seuPBMC, raster=FALSE, reduction = "umap", 
        label = TRUE,ncol = 3, pt.size = 0.5,split.by = "Genotype") + theme(legend.position="none")
dev.off()

order <- c('BC_Naïve','BC',
           'CD4+_Naïve','CD4+_Mem','CD4+_Treg',
           'CD8+_Naïve','CD8+_Teff',
           'NK','CD14+Mono','CD16+Mono','DC','Platelets',
           'Undef')

Idents(seuPBMC) <- factor(Idents(seuPBMC), levels = order) # reorder the factor based on cell type
seuPBMC$Cell <- factor(seuPBMC$Cell, levels = order) # reorder the factor based on cell type


markers <- c('IL4R',"MS4A1","CD19","CD79A",
             'CD4','LTB','IL7R','TNFRSF4',
             'IKZF2',"IL2RA","FOXP3",
             'CD8A','LEF1','GNLY','NKG7',
             'KLRF1','PRF1',
             'CD14','LYZ',
             'FCGR3A','MS4A7',
             'CST3','FCER1A',
             'PPBP', 'NRGN','PF4',
             'HBB','ALAS2','HBA2',
             'PABPC1','EEF1A1')

pdf("output_Relabel_noRBC/05a_DotPlot_Cell_Markers.pdf", width = 10, height = 5)
DotPlot(seuPBMC, features = markers) + rotate_x_text(angle = 45)
dev.off()

cc_order <- c('BC','CD4T','CD8T','NK','Mono','DC','Platelets','Undef')
seuPBMC$Cell_Class <- factor(seuPBMC$Cell_Class, levels = cc_order) # recc_order the factor based on cell type

ccmarkers <- c("MS4A1","CD19",
               'CD4','IL7R',
               'CD8A','GNLY',
               'KLRF1','PRF1',
               'CD14',
               'FCGR3A',
               'FCER1A','CST3',
               'PPBP', 'NRGN','PABPC1','EEF1A1')

pdf("output_Relabel_noRBC/05b_DotPlot_CellClass_Markers.pdf", width = 8, height = 5)
DotPlot(seuPBMC, features = ccmarkers,group.by = 'Cell_Class') + rotate_x_text(angle = 45)
dev.off()

color <- c("#F39C12","#8E44AD")

prop_cell <-  seuPBMC@meta.data %>%
  as.data.frame() %>%
  dplyr::arrange(Cell) %>%
  dplyr::group_by(Cell,Genotype) %>% 
  dplyr::summarise(cnt = n()) %>% 
  dplyr::group_by(Cell) %>%  
  dplyr::mutate(percent = 100*round(cnt/sum(cnt), 2)) %>% 
  dplyr::group_by(Cell) %>%
  ggbarplot("Cell", "percent",
            fill = "Genotype", color = "Genotype", palette = color,
            label = TRUE,lab.pos = "in", lab.col = "white") +
  scale_y_continuous(labels = scales::dollar_format(suffix = "%", prefix = "")) +
  rotate_x_text(angle = 45) +
  theme(legend.position="bottom") +
  xlab("")

ggsave("output_Relabel_noRBC/06_CellProportion_By_Genotype.pdf", plot = prop_cell, width = 10, height = 8, units = "in", dpi = 150)

pdf("output_Relabel_noRBC/07_QC_Plot_Cell.pdf", width=15,height=5)
feats <- c("nUMI", "nGene", "pMito")
VlnPlot(seuPBMC,raster=FALSE,features = feats, pt.size = 0, ncol = 3)+ 
  NoLegend()
dev.off()

seuPBMC_slim <- DietSeurat(seuPBMC,
                           counts = TRUE, 
                            data = TRUE, 
                            scale.data = FALSE,
                            assays="RNA",
                            dimreducs = c("pca","umap"))

saveRDS(seuPBMC_slim, file ="output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds")




