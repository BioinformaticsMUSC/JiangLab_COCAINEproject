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
  library(Libra)
  library(clusterProfiler)  
  library(org.Hs.eg.db)
  library(tidyverse)
  library(DOSE)
  library(ReactomePA)
  library(enrichplot)
  library(ggupset)
  library(GSEABase)
  library(gprofiler2)
  library(msigdbr)
  library(enrichplot)
  library(scToppR)
})

setwd("Douglas_Human_PBMC")

dir.create("output_WholeDGE")

seurat <- readRDS("output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds")

tmp <- seurat

tmp$DEAbb <- tmp$Genotype
tmp@meta.data$DEAbb[tmp@meta.data$Genotype == 'Coc'] <- 'BCoc'
tmp@meta.data$DEAbb[tmp@meta.data$Genotype == 'Ctrl'] <- 'ACtrl'

tmp@meta.data$cell_type <- 'whole_CtrlvsCoc'
tmp@meta.data$replicate <- tmp@meta.data$DEAbb
tmp@meta.data$label <- tmp@meta.data$DEAbb

DE_ctrl_vs_coc <- run_de(tmp, de_family = 'singlecell', de_method = 'wilcox',n_threads = 20)

saveRDS(DE_ctrl_vs_coc, file = "output_WholeDGE/DGE_ctrl_vs_coc_Full.rds")

dge <- DE_ctrl_vs_coc %>%
  mutate(Abs = abs(avg_logFC)) %>%
  dplyr::filter(p_val_adj < 0.05 & Abs > 0.3) %>%
  mutate(Direction = case_when(avg_logFC > 0.3 & p_val_adj < 0.05 ~ "UpReg", avg_logFC < -0.3 & p_val_adj < 0.05 ~ "DownReg")) %>%
  arrange(desc(Abs))

openxlsx::write.xlsx(dge, 
                     file = "output_WholeDGE/01_ctrl_vs_coc_Filtered_05_03_withDirection.xlsx", 
                     colNames = TRUE,
                     rowNames = FALSE, 
                     borders = "columns",
                     sheetName="Stats",
                     overwrite=T)

dge <- readxl::read_excel("output_WholeDGE/01_ctrl_vs_coc_Filtered_05_03_withDirection.xlsx",sheet = "Stats")
head(dge)

tmp1 <- dge %>%
  group_by(cell_type) %>%
  mutate(Abs = abs(avg_logFC)) %>%
  dplyr::filter(p_val_adj < 0.05 & Abs > 0.3) %>%
  mutate(Direction = case_when(avg_logFC > 0.3 & p_val_adj < 0.05 ~ "UpReg", 
                               avg_logFC < -0.3 & p_val_adj < 0.05 ~ "DownReg"))
head(tmp1)
table(tmp1$cell_type)

df <- as.data.frame(table(tmp1$cell_type))
df

color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
cols <- sample(color,12)

pdf("output_WholeDGE/01_BarPlot_FC03.pdf",width = 2,height = 5)
ggplot(df,aes(x=Var1, y=Freq, fill=Var1)) + 
  geom_bar(stat="identity",colour="black") + 
  scale_fill_manual(values=cols) +
  geom_text(aes(label=Freq), vjust=-0.3, size=3.5) +
  ggtitle("DEGs") +
  xlab("Cell") +
  ylab("DEGs") + #ylim(0,320) +
  theme_classic() + rotate_x_text(45) +
  theme(legend.position="none")
dev.off()

df2 <- as.data.frame(table(tmp1$cell_type,tmp1$Direction))
df2

pdf("output_WholeDGE/02_BarPlot_FC03_Direction.pdf",width = 3,height = 5)
ggplot(df2,aes(x=Var1, y=Freq, fill=Var2)) +
  geom_bar(stat='identity', position='dodge',colour="black") +
  scale_fill_manual(values=c("#F39C12","#8E44AD")) +
  #geom_text(aes(label=Freq)) + #, vjust=-0.3, size=3.5
  ggtitle("DEGs") +
  xlab("Cell") +
  ylab("DEGs") + #ylim(0,250) +
  theme_classic() + rotate_x_text(45) 
dev.off()

#GO
upreg <- tmp1 %>% dplyr::filter(Direction == "UpReg")
#print(head(upreg))
print(length(upreg$gene))#273

dwnreg <- tmp1 %>% dplyr::filter(Direction == "DownReg")
#print(head(dwnreg))
print(length(dwnreg$gene))#352

updt <-  toppFun(
  upreg,
  topp_categories = NULL,
  cluster_col = "cell_type",
  gene_col = "gene",
  p_val_col = "p_val_adj", 
  logFC_col = "avg_logFC", 
  min_genes = 5,
  max_genes = 5000,
  max_results = 50
)

dwndt <-  toppFun(
  dwnreg,
  topp_categories = NULL,
  cluster_col = "cell_type",
  gene_col = "gene",
  p_val_col = "p_val_adj",
  logFC_col = "avg_logFC",
  min_genes = 5,
  max_genes = 5000,
  max_results = 50
)

p1 <- toppPlot(
  updt,
  category = 'GeneOntologyBiologicalProcess',
  num_terms = 10,
  p_val_adj = "BH",
  p_val_display = "log",
  save = FALSE,
  #save_dir = "DGE_SubMPs_Pseudobulk/GO_UP",
  width = 6,
  height = 5
) + ggtitle(paste0("whole_CtrlvsCoc_Upreg"))

p2 <- toppPlot(
  dwndt,
  category = 'GeneOntologyBiologicalProcess',
  num_terms = 10,
  p_val_adj = "BH",
  p_val_display = "log",
  save = FALSE,
  #save_dir = "DGE_SubMPs_Pseudobulk/GO_UP",
  width = 6,
  height = 5
) + ggtitle(paste0("whole_CtrlvsCoc_Dwnreg"))

pmrg <- ggarrange(p1, p2, ncol = 2, nrow = 1)
fnm <- paste0("output_WholeDGE/02_Compare_BP.pdf")
ggsave(pmrg, filename = fnm, height = 6, width = 15)

p3 <- toppPlot(
  updt,
  category = 'Disease',
  num_terms = 10,
  p_val_adj = "BH",
  p_val_display = "log",
  save = FALSE,
  #save_dir = "DGE_SubMPs_Pseudobulk/GO_UP",
  width = 6,
  height = 5
) + ggtitle(paste0("whole_CtrlvsCoc_Upreg"))

p4 <- toppPlot(
  dwndt,
  category = 'Disease',
  num_terms = 10,
  p_val_adj = "BH",
  p_val_display = "log",
  save = FALSE,
  #save_dir = "DGE_SubMPs_Pseudobulk/GO_UP",
  width = 6,
  height = 5
) + ggtitle(paste0("whole_CtrlvsCoc_Dwnreg"))

pmrg <- ggarrange(p3, p4, ncol = 2, nrow = 1)
fnm <- paste0("output_WholeDGE/03_Compare_Disease.pdf")
ggsave(pmrg, filename = fnm, height = 6, width = 15)
