

library(tidyverse)
library(openxlsx)


# transcriptomics

CCOC_df <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/OCCC_datasets/CCOC_RNAseq_mRNA_TPM.csv")
ea_tpm_mRNA <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/OCCC_datasets/E-MTAB_RNAseq_mRNA_TPM.csv")
tpm_GSE160692_mRNA <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/OCCC_datasets/GSE160692_RNA_seq_mRNA_TPM.csv")
tpm_GSE189553_mRNA <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/OCCC_datasets/GSE189553_RNAseq_mRNA_TPM.csv")
tpm_SD1_OC_mRNA <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/OCCC_datasets/SD1_RNAseq_mRNA_TPM.csv")
tpm_ccRCC_mRNA <- read_csv("/Users/beyzaerkal/Desktop/internship/internship_env/input_ccRCC/ccRCC_RNAseq_mRNA_TPM.csv")

# proteomics


prot_gene <- read_csv("/Users/beyzaerkal/Desktop/occc_multi-omics/processed/proteomics_JJ2022_log2.csv")
prot_gene_centered <- read_csv("/Users/beyzaerkal/Desktop/occc_multi-omics/processed/proteomics_JJ2022_log2_centered.csv")
ccrcc_centered_df <- read_csv("/Users/beyzaerkal/Desktop/occc_multi-omics/processed/CPTAC_ccRCC_proteomics_log_ratios_centered.csv")


wb <- createWorkbook()

# add proteomics sheet

addWorksheet(wb, "Ji et al. (2022) log2")
writeData(wb, "Ji et al. (2022) log2", prot_gene)

addWorksheet(wb, "Ji et al. (2022) centered")
writeData(wb, "Ji et al. (2022) centered", prot_gene_centered)

addWorksheet(wb, "CPTAC ccRCC centered")
writeData(wb, "CPTAC ccRCC centered", ccrcc_centered_df)

# add transcriptomics sheet

addWorksheet(wb, "Bolton et al., 2022")
writeData(wb, "Bolton et al., 2022", CCOC_df)

addWorksheet(wb, "E-MTAB-2770")
writeData(wb, "E-MTAB-2770", ea_tpm_mRNA)

addWorksheet(wb, "GSE160692")
writeData(wb, "GSE160692", tpm_GSE160692_mRNA)

addWorksheet(wb, "GSE189553")
writeData(wb, "GSE189553", tpm_GSE189553_mRNA)

addWorksheet(wb, "Nagasawa et al., 2019")
writeData(wb, "Nagasawa et al., 2019", tpm_SD1_OC_mRNA)

addWorksheet(wb, "TCGA-KIRC")
writeData(wb, "TCGA-KIRC", tpm_ccRCC_mRNA)

# save
saveWorkbook(wb, file = "/Users/beyzaerkal/Desktop/occc_multi-omics/supplementary/Supplementary_Table1.xlsx", overwrite = TRUE)




OCvsOv <- read_csv("/Users/beyzaerkal/Desktop/occc_multi-omics/results/transcriptomics_results/DE_results_OCCC_vs_GTEx_Ovary_ratio.csv")
OCvsRC <- read_csv("/Users/beyzaerkal/Desktop/occc_multi-omics/results/transcriptomics_results/DE_results_OCCC_vs_ccRCC_ratio.csv")

oc_ovary <- readRDS("/Users/beyzaerkal/Desktop/occc_multi-omics/processed/sample_info_occc_ovary.rds")



