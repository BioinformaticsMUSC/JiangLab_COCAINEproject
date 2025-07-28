This repository contains analysis code for the single cell RNA-seq project carried out by researchers at [Jiang Lab, MUSC](https://medicine.musc.edu/departments/pharmacology-and-immunology/research/laboratories/jiang-lab) and [Berto Lab, MUSC](https://bertolab.org/)

## Characterization of Oral-to-Blood Microbial DNA Translocation in Chronic Cocaine Use Disorder

Background: Chronic cocaine use exhibits a compromised gut barrier, systemic microbial translocation, and systemic and neural inflammation, ultimately contributing to long-term health issues. However, there is a debate about whether cocaine itself is capable of inducing inflammation. In the current study, we investigate whether the oral cavity can be the source of blood microbial DNA translocation in chronic cocaine users. 

Methods: We recruited individuals with chronic cocaine use disorder and non-drug-using controls and collected paired saliva and blood samples. Microbial DNA was isolated, and the microbial 16S rRNA V4 region was sequenced. Single-cell RNA sequencing (scRNAseq) was performed on peripheral blood mononuclear cells (PBMC) to assess immune perturbations. 

Results: Alpha diversity was decreased, and beta diversity was altered in the saliva, but not in the plasma samples, in chronic cocaine users compared to non-users. The most abundant oral microbial genus is Streptococcus, and Neisseria is decreased in cocaine users compared to controls. Overall, chronic cocaine users and controls exhibited similar microbial patterns with some differences in the predominant microbiomes shared at the two sites. Notably, only the Streptococcus genus and several species including Streptococcus species, particularly S. parasanguinis, showed a cocaine-specific increase in oral abundance and evidence of translocation into the bloodstream. In vitro, cocaine promoted specifically the growth of S. parasanguinis, which in turn triggered the production of proinflammatory cytokines (IL-1β and TNF-α) from human PBMCs; however, cocaine alone did not alter cytokine levels. scRNA-Seq data revealed an immune dysregulation in cocaine users, including upregulation of innate immune pathways, suppression of adaptive responses, and altered intercellular signaling networks. 

Conclusions: Our findings suggest that cocaine-associated Streptococcus and its species in the oral cavity can translocate to the system, likely via the compromised oral-to-blood barrier, and promote systemic inflammation and immune dysregulation in chronic cocaine users.

## Cite this

If you use anything in this repository please cite the following publication:

Paper URL:

## Access the data with an app:

Here a webapp to analyze the data:

[JiangLab COCAINE Study](https://bioinformatics-musc.shinyapps.io/JiangLab_COCAINE_study/)

## Files

| directory | contents | code |
| --------- | -------- | -------- |
| [`Initial_Clustering`](Initial_Clustering/) | Code and Output data of the initial clustering and integration. | 01_Seurat_Clustering.R \ 02_Doubletting.R \ 03_CellCycleScoring.R \ 04_FindMarkers.R |
| [`Final_Labelling`](output_Relabel/) | Code and Output data of the Final Labelling | 05_Relabel |
| [`DGE`](DGE/) | Output data of the DGE analyses. |  06_DGE&GO.R \ 06a_WholeDGE&GO |
| [`Downstream Analysis`](Downstream/) | Some of downstream analysis performed, AUGUR,Cellchat and scProportionTest | 09_AUGUR.R \ 10_CellChat.R \ 11_Figures.R \ 12_scProportionTest.R |

