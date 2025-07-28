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
  library(CellChat)
  library(BiocSingular)
  library(ComplexHeatmap)
})

setwd("Douglas_Human_PBMC")

seurat <- readRDS("output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds")

dir.create("output_CellChat")

Ctrl_subset <- subset(seurat, subset = Genotype == "Ctrl")
table(Ctrl_subset$Genotype) #2900

Coc_subset <- subset(seurat, subset = Genotype == "Coc")
table(Coc_subset$Genotype) #2080

data.input.Ctrl <- Ctrl_subset[["RNA"]]$data # normalized data matrix seu ver 4 Ctrl_subset[["RNA"]]@data
# For Seurat version >= “5.0.0”, get the normalized data via `Ctrl_subset[["RNA"]]$data`
labels.Ctrl <- Idents(Ctrl_subset)
meta.Ctrl <- data.frame(labels = labels.Ctrl, row.names = names(labels.Ctrl)) # create a dataframe of the cell labels

data.input.Coc <- Coc_subset[["RNA"]]$data # normalized data matrix
# For Seurat version >= “5.0.0”, get the normalized data via `Ctrl_subset[["RNA"]]$data`
labels.Coc <- Idents(Coc_subset)
meta.Coc <- data.frame(labels = labels.Coc, row.names = names(labels.Coc)) # create a dataframe of the cell labels


# Fix the levels 
Idents(Ctrl_subset) <- droplevels(Idents(Ctrl_subset))
Ctrl_subset@meta.data$Cell <- droplevels(Ctrl_subset@meta.data$Cell)

Idents(Coc_subset) <- droplevels(Idents(Coc_subset))
Coc_subset@meta.data$Cell <- droplevels(Coc_subset@meta.data$Cell)

# Create cellchat data
Ctrl_subset_cc <- createCellChat(object=Ctrl_subset,group.by = "Cell")
Coc_subset_cc <- createCellChat(object=Coc_subset,group.by = "Cell")

Ctrl_subset_cc <- addMeta(Ctrl_subset_cc, meta = meta.Ctrl)
Ctrl_subset_cc <- setIdent(Ctrl_subset_cc, ident.use = "labels") # set "labels" as default cell identity
levels(Ctrl_subset_cc@idents) # show factor levels of the cell labels
groupSize.Ctrl <- as.numeric(table(Ctrl_subset_cc@idents)) # number of cells in each cell group

Coc_subset_cc <- addMeta(Coc_subset_cc, meta = meta.Coc)
Coc_subset_cc <- setIdent(Coc_subset_cc, ident.use = "labels") # set "labels" as default cell identity
levels(Coc_subset_cc@idents) # show factor levels of the cell labels
groupSize.Coc <- as.numeric(table(Coc_subset_cc@idents)) # number of cells in each cell group


# Add Mouse DB
CellChatDB <- CellChatDB.human#CellChatDB.mouse #
#showDatabaseCategory(CellChatDB)
#Check Database structure
#dplyr::glimpse(CellChatDB$interaction)

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
Ctrl_subset_cc@DB <- CellChatDB.use
Coc_subset_cc@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
Ctrl_subset_cc <- subsetData(Ctrl_subset_cc)
Ctrl_subset_cc@data.signaling

Coc_subset_cc <- subsetData(Coc_subset_cc)
Coc_subset_cc@data.signaling

options(future.globals.maxSize = 8000 * 1024^2)

# Function CellChat
processing_cellchat <- function(object) {
  object %>% 
    subsetData() %>% 
    identifyOverExpressedGenes() %>%
    identifyOverExpressedInteractions() %>%
    #projectData(PPI.mouse) %>%  
    computeCommunProb(type = "triMean") %>%
    filterCommunication(min.cells = 20) %>%
    computeCommunProbPathway(thresh = 0.05) %>%
    aggregateNet() %>%
    netAnalysis_computeCentrality(slot.name = "netP")
}

# Run the analysis for each data
Ctrl_subset_cc <- processing_cellchat(Ctrl_subset_cc)
Coc_subset_cc <- processing_cellchat(Coc_subset_cc)

# Save the data
save(Ctrl_subset_cc, Coc_subset_cc, file = "output_CellChat/CellChat_InputData.RData")

list <- list(Ctrl = Ctrl_subset_cc, Coc = Coc_subset_cc)

merge <- mergeCellChat(list, add.names = names(list))

#Compare the total number of interactions and interaction strength
#To answer on question on whether the cell-cell communication is enhanced or 
#not, CellChat compares the the total number of interactions and interaction 
#strength of the inferred cell-cell communication networks from different 
#biological conditions.

pdf("output_CellChat/00_CellChat_Compare_Interaction_Strength.pdf", width = 6, height = 5)
compareInteractions(merge, show.legend = F)#, group = c(1,2)
dev.off()

pathway <- union(list[[1]]@netP$pathways, list[[2]]@netP$pathways)#, list[[3]]@netP$pathways)

groupSize <- as.numeric(table(list[[1]]@idents))
par(mfrow = c(1,2), xpd=TRUE)

pdf("output_CellChat/01_netvisual_circle_Ctrl.pdf", width = 10, height = 6)
netVisual_circle(list[[1]]@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
#netVisual_circle(Em_cc@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()

groupSize <- as.numeric(table(list[[2]]@idents))
par(mfrow = c(1,2), xpd=TRUE)

pdf("output_CellChat/01_netvisual_circle_Coc.pdf", width = 15, height = 15)
netVisual_circle(list[[2]]@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
#netVisual_circle(Em_cc@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()

pdf("output_CellChat/02_netvisual_aggregate_Ctrl.pdf", width = 15, height = 15)
netVisual_aggregate(list[[1]], signaling = list[[1]]@netP$pathways, layout = "chord")
dev.off()

pdf("output_CellChat/02_netvisual_aggregate_Coc.pdf", width = 15, height = 15)
netVisual_aggregate(list[[2]], signaling = list[[2]]@netP$pathways, layout = "chord")
dev.off()


ht1 = netAnalysis_signalingRole_heatmap(list[[1]], pattern = "incoming", signaling = pathway, title = names(list)[1], width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(list[[2]], pattern = "incoming", signaling = pathway, title = names(list)[2], width = 6, height = 10)

pdf("output_CellChat/03_Heatmaps_Incoming.pdf", width = 8, height = 6)
draw(ht1 + ht2,ht_gap = unit(1.5, "cm"), newpage = FALSE)
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(list[[1]], pattern = "outgoing", signaling = pathway, title = names(list)[1], width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(list[[2]], pattern = "outgoing", signaling = pathway, title = names(list)[2], width = 6, height = 10)

pdf("output_CellChat/03_Heatmaps_Outgoing.pdf", width = 8, height = 6)
draw(ht1 + ht2, ht_gap = unit(1.5, "cm"), newpage = FALSE)
dev.off()

gg = list()
gg[[1]] <- netAnalysis_signalingRole_scatter(list[[1]],title = "ScatterPlot_Ctrl")
gg[[2]] <- netAnalysis_signalingRole_scatter(list[[2]],title = "ScatterPlot_Coc")

pdf("output_CellChat/07_Scatter.pdf", width = 15, height = 6)
patchwork::wrap_plots(plots = gg)
dev.off()

levels(list[[1]]@idents)


#### for loop to print netvisual bubble ####
for(i in 1:nlevels(list[[1]]@idents)){
  #print(i)
  nm = levels(list[[1]]@idents)[i]
  nm = gsub("/","_",nm)
  print(nm)
  
  #print(nm)
  path <- paste0("output_CellChat/Ctrl_",i,"_ligand-receptor_",nm,".pdf",sep="")
  #print(path)
  p1 <- netVisual_bubble(list[[1]], sources.use = i, targets.use = c(1:length(levels(list[[1]]@idents))), remove.isolate = FALSE)
  #print(p1)
  pdf(file = path, width = 6, height = 6)
  print(p1)
  dev.off()
}

levels(list[[2]]@idents)

#### for loop to print netvisual bubble ####
for(i in 1:nlevels(list[[2]]@idents)){
  #print(i)
  nm = levels(list[[2]]@idents)[i]
  nm = gsub("/","_",nm)
  print(nm)
  path <- paste0("output_CellChat/Coc_",i,"_ligand-receptor_",nm,".pdf",sep="")
  #print(path)
  p1 <- netVisual_bubble(list[[2]], sources.use = i, targets.use = c(1:length(levels(list[[2]]@idents))), remove.isolate = FALSE)
  #print(p1)
  pdf(file = path, width = 6, height = 6)
  print(p1)
  dev.off()
}

#pathways.show <- c("IL16") 
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 
vertex.receiver = seq(1,4) # a numeric vector. 
#netVisual_aggregate(list[[2]], signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
par(mfrow=c(1,1))
pdf("output_CellChat/08_Coc_Incom_IL16.pdf", width = 5, height = 5)
netVisual_aggregate(list[[2]], signaling = c("IL16"), layout = "circle")
dev.off()

pdf("output_CellChat/08_Ctrl_Incom_IL16.pdf", width = 5, height = 5)
netVisual_aggregate(list[[1]], signaling = c("IL16"), layout = "circle")
dev.off()

# Heatmap
par(mfrow=c(1,1))
pdf("output_CellChat/09_Coc_Incom_IL16_Heatmap.pdf", width = 5, height = 5)
netVisual_heatmap(list[[2]], signaling = c("IL16"), color.heatmap = "Reds")
dev.off()

par(mfrow=c(1,1))
pdf("output_CellChat/09_Ctl_Incom_IL16_Heatmap.pdf", width = 5, height = 5)
netVisual_heatmap(list[[1]], signaling = c("IL16"), color.heatmap = "Reds")
dev.off()

par(mfrow=c(1,1))
pdf("output_CellChat/10_Coc_Incom_CXCL.pdf", width = 5, height = 5)
netVisual_aggregate(list[[2]], signaling = c("CXCL"), layout = "circle")
dev.off()

pdf("output_CellChat/10_Ctrl_Incom_CXCL.pdf", width = 5, height = 5)
netVisual_aggregate(list[[1]], signaling = c("CXCL"), layout = "circle")
dev.off()

par(mfrow=c(1,1))
pdf("output_CellChat/11_Coc_Incom_CXCL_Heatmap.pdf", width = 5, height = 5)
netVisual_heatmap(list[[2]], signaling = c("CXCL"), color.heatmap = "Reds")
dev.off()

par(mfrow=c(1,1))
pdf("output_CellChat/11_Ctl_Incom_CXCL_Heatmap.pdf", width = 5, height = 5)
netVisual_heatmap(list[[1]], signaling = c("CXCL"), color.heatmap = "Reds")
dev.off()


#> Do heatmap based on a single object

pairLR.IL16 <- extractEnrichedLR(list[[2]], signaling = c("IL16"), geneLR.return = FALSE)
LR.show <- pairLR.IL16[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
pdf("output_CellChat/12_Coc_LR_IL16.pdf", width = 5, height = 5)
netVisual_individual(list[[2]], signaling = c("IL16"),  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
dev.off()


pairLR.IL16 <- extractEnrichedLR(list[[1]], signaling = c("IL16"), geneLR.return = FALSE)
LR.show <- pairLR.IL16[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
pdf("output_CellChat/12_Ctrl_LR_IL16.pdf", width = 5, height = 5)
netVisual_individual(list[[1]], signaling = c("IL16"),  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
dev.off()
pairLR.CXCL <- extractEnrichedLR(list[[2]], signaling = c("CXCL"), geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
pdf("output_CellChat/13_Coc_LR_CXCL.pdf", width = 5, height = 5)
netVisual_individual(list[[2]], signaling = c("CXCL"),  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
dev.off()


pairLR.CXCL <- extractEnrichedLR(list[[1]], signaling = c("CXCL"), geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
pdf("output_CellChat/13_Ctrl_LR_CXCL.pdf", width = 5, height = 5)
netVisual_individual(list[[1]], signaling = c("CXCL"),  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
dev.off()

library(Seurat)
library(CellChat)
library(tidyverse)
library(pheatmap)
library(viridis)

df <- Coc_subset_cc@net$count %>% as.data.frame()
df1 <- df[,c(1,2,4,5,7,9,10,12)] # select car3.astro and endo
pdf("output_CellChat/14_Coc_Interaction.pdf",width=4,height=3)
pheatmap::pheatmap(log2(df1+1)%>%t(),color=inferno(100),cluster_cols=F,cluster_rows=F)
dev.off()

df <- Ctrl_subset_cc@net$count %>% as.data.frame()
df1 <- df[,c(1,2,4,5,7,9,10,12)] # select car3.astro and endo
pdf("output_CellChat/14_Ctrl_Interaction.pdf",width=4,height=3)
pheatmap::pheatmap(log2(df1+1)%>%t(),color=inferno(100),cluster_cols=F,cluster_rows=F)
dev.off()


#Plot the signaling gene expression distribution using violin/dot plot
pdf("output_CellChat/12_Coc_LR_IGF.pdf", width = 6, height = 4)
plotGeneExpression(list[[2]], signaling = "IL16", enriched.only = TRUE, type = "violin")
dev.off()

