#https://github.com/rpolicastro/scProportionTest

library("scProportionTest")
setwd("Douglas_Human_PBMC")

seurat_data <- readRDS('/output_Relabel_noRBC/02_SeuratObj_NoRBC_slim.rds')
head(seurat_data)
table(seurat_data$Genotype)
prop_test <- sc_utils(seurat_data)

prop_test <- permutation_test(
  prop_test, cluster_identity = "Cell",
  sample_1 = "Ctrl", sample_2 = "Coc",#First sample to compare (ie. control), Sample to compare to first sample (ie. treatment)
  sample_identity = "Genotype"
)

pdf("Figures/06_ProportionTest.pdf", width = 10, height = 6)
permutation_plot(prop_test)
dev.off()