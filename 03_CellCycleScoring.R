library(RCurl)
library(AnnotationHub)
library(ensembldb)

setwd("Douglas_Human_PBMC")

load("output_sct_Integrated/07_seuObj_30pcs_05res_NoDoublet_Reclustered_withHarmony.RData")

seuObj_nodb_withHar <- CellCycleScoring(seuObj_nodb_withHar,
                                        g2m.features = cc.genes$g2m.genes,
                                        s.features = cc.genes$s.genes)

pdf("output_sct_Integrated/15_UMAP_Cellscore.pdf", width = 6, height = 5)
DimPlot(seuObj_nodb_withHar,
        reduction = "umap",raster=FALSE,
        group.by= "Phase")
dev.off()

save(seuObj_nodb_withHar, file ="output_sct_Integrated/08_Final_Cellscoring_Res05.RData")
