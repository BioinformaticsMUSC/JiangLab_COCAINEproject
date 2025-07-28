suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(tidyverse)
  library(ggplot2)
  library(viridis)
  library(sctransform)
  library(ggrastr)
  library(clustree)
  library(cowplot)
  library(DropletQC)
  library(ggrepel)
  library(SeuratExtend)})

setwd("Douglas_Human_PBMC")

seurat <- readRDS("output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds")
table(Idents(seurat))

dir.create("Figures")

cols <- c("#f66d9b",'#dc3061','#fac06c','#7e7a09',"#3490dc",
          "#bfef45","#9A6324",'#f7f804','#cfb2c4','#63406e',
          "#4dc0b5","#9561e2","#a9a9a9")

pdf("Figures/01_UMAP.pdf", width = 5, height = 4)
DimPlot2(seurat, label = TRUE, box = F, cols = cols,
         label.color = "black", repel = TRUE, theme = NoLegend())
dev.off()

pdf("Figures/01a_UMAP_splitby.pdf", width = 8, height = 4)
DimPlot2(seurat, label = TRUE, box = F, cols = cols,split.by = 'Genotype',
         label.color = "black", repel = TRUE, theme = NoLegend())
dev.off()


dge <- readxl::read_excel("output_DGE_CocvsCtrl/01_coc_vs_ctrl_Filtered_05_03_withDirection.xlsx",sheet = "Stats")
dge <- readxl::read_excel("output_DGE_CocvsCtrl/01_coc_vs_ctrl_Filtered_05_03_withDirection.xlsx",sheet = "Stats")

head(dge)

tmp1 <- dge %>%
  group_by(cell_type) %>%
  mutate(Abs = abs(avg_logFC)) %>%
  dplyr::filter(p_val_adj < 0.05 & Abs > 0.3) %>%
  mutate(Direction = case_when(avg_logFC > 0.3 & p_val_adj < 0.05 ~ "UpReg", 
                               avg_logFC < -0.3 & p_val_adj < 0.05 ~ "DownReg"))
head(tmp1)
table(tmp1$cell_type)
#tmp1 <- tmp1[tmp1$cell_type != 'RBC',]

df <- as.data.frame(table(tmp1$cell_type))
df
unique(df$Var1)
#color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
#cols <- sample(color,12)

cols <- c('#dc3061',"#f66d9b",'#cfb2c4','#63406e','#7e7a09',
          '#fac06c',"#3490dc","#bfef45","#9A6324","#4dc0b5",
          '#f7f804',"#9561e2")
        

pdf("Figures/03_DEG_BarPlot_FC03.pdf",width = 7,height = 5)
ggplot(df,aes(x=Var1, y=Freq, fill=Var1)) + 
  geom_bar(stat="identity",colour="black") + 
  scale_fill_manual(values=cols) +
  geom_text(aes(label=Freq), vjust=-0.3, size=3.5) +
  ggtitle("DEGs") +
  xlab("Celltype") +
  ylab("No of DEGs") + #ylim(0,250) +
  theme_classic() + 
  theme(axis.title.x = element_text(size = 12),  # Adjust size as needed
        axis.title.y = element_text(size = 8),
        axis.text.x = element_text(size = 13)) + 
  rotate_x_text(45) +
  theme(legend.position="none")
dev.off()

df2 <- as.data.frame(table(tmp1$cell_type,tmp1$Direction))
colnames(df2)[2] <- "Direction"
df2


pdf("Figures/03a_BarPlot_FC03_Direction.pdf",width = 8,height = 4)
ggplot(df2,aes(x=Var1, y=Freq, fill=Direction)) +
  geom_bar(stat='identity', position='dodge',colour="black") +
  scale_fill_manual(values=c("#F39C12","#8E44AD")) +
  #geom_text(aes(label=Freq)) + #, vjust=-0.3, size=3.5
  ggtitle("DEGs") +
  xlab("Celltype") +
  ylab("No of DEGs") + #ylim(0,250) +
  theme_classic() + 
  theme(axis.title.x = element_text(size = 12),  # Adjust size as needed
        axis.title.y = element_text(size = 8),
        axis.text.x = element_text(size = 13)) + 
  rotate_x_text(45)
dev.off()

color <- c("#f66d9b",'#dc3061','#fac06c','#7e7a09',"#3490dc",
           "#bfef45","#9A6324",'#f7f804','#cfb2c4','#63406e',
           "#4dc0b5","#9561e2","#a9a9a9")

pdf("Figures/04_ProportionPlot.pdf", width = 8, height = 4)
SeuratExtend::ClusterDistrBar(origin = seurat$Genotype, 
                              cluster = seurat$Cell,
                              cols = color,#"pro_default",
                              border = "black") +
  theme(legend.position="bottom") +
  xlab("Samples") +
  ylab("Cell Proportion(%)") +
  theme(axis.title.x = element_text(size = 12),  # Adjust size as needed
        axis.title.y = element_text(size = 12),
        legend.text = element_text(size = 13))
dev.off()

load("output_CellChat/CellChat_InputData.RData")
groupSize <- as.numeric(table(Ctrl_subset_cc@idents))
par(mfrow = c(1,2), xpd=TRUE)

pdf("Figures/05_netvisual_circle_Ctrl.pdf", width = 6, height = 6)
netVisual_circle(Ctrl_subset_cc@net$count, vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 title.name = "Number of interactions",
                 text.x = 0,
                 text.y = 10)
dev.off()

groupSize <- as.numeric(table(Coc_subset_cc@idents))
par(mfrow = c(1,2), xpd=TRUE)

pdf("Figures/05a_netvisual_circle_Coc.pdf", width = 6, height = 6)
netVisual_circle(Coc_subset_cc@net$count, vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 title.name = "Number of interactions",
                 text.x = 0,
                 text.y = 10)
dev.off()











