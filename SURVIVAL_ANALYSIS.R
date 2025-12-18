library("TCGAbiolinks")
library("survminer")
library("survival")
library("SummarizedExperiment")
library("tidyverse")
library("readxl")
library(gtsummary)

clinical_blca <- read_xlsx("F:/msc/s4/thesis/OBJECTIVE_1/TCGA/clinical survival status BLCA.xlsx")
clinical_blca=clinical_blca[order(clinical_blca$bcr_patient_barcode),]

blca_gene_expression <- read_xlsx("F:/msc/s4/thesis/OBJECTIVE_1/TCGA/Survival Input.xlsx")

i=which(clinical_blca$bcr_patient_barcode %in% blca_gene_expression$geneinfoHT)

clinical_blca=clinical_blca[i,]

clinical_blca$bcr_patient_barcode[i]

any(colnames(clinical_blca) %in% c("vital_status", "last_contact_days_to", "death_days_to"))

which(colnames(clinical_blca) %in% c("vital_status", "last_contact_days_to", "death_days_to"))


clinical_blca=clinical_blca[,c(2,22,23,24)]

clinical_blca$dead <- ifelse(clinical_blca$vital_status == "Alive", FALSE, TRUE)

clinical_blca$overall_survival <- ifelse(clinical_blca$vital_status == "Alive",
                                         clinical_blca$last_contact_days_to,
                                         clinical_blca$death_days_to)

# calculate month
clinical_blca <- clinical_blca %>% 
  mutate(months = round(as.numeric(overall_survival)/30.417, digit=0))

i=which(is.na(clinical_blca$months))

clinical_blca=clinical_blca[-i,]

i=which(blca_gene_expression$geneinfoHT=="TCGA-GV-A3QG")

blca_gene_expression=blca_gene_expression[-i,]

blca_gene_expression=blca_gene_expression[order(blca_gene_expression$geneinfoHT),]

clinical_blca=clinical_blca[order(clinical_blca$bcr_patient_barcode),]

identical(blca_gene_expression$geneinfoHT, clinical_blca$bcr_patient_barcode)

median_value <- median(blca_gene_expression$HSPB6)

clinical_blca$strata_HSPB6 <- ifelse(blca_gene_expression$HSPB6 >= median_value, "HIGH", "LOW")

fit <- survfit(Surv(months, dead) ~ strata_KCNMA1, data = clinical_blca)
fit

#log_rank_pval_df=data.frame(Genes=colnames(blca_gene_expression)[2:24], log_rank_pValue=NA)

pval_table=surv_pvalue(fit)

log_rank_pval_df$log_rank_pValue[23]=round(pval_table$pval, digits = 4)

png("F:/msc/s4/thesis/OBJECTIVE_1/TCGA/hspb6 KM log rank test plot.png", width=700, height=500)
ggsurvplot(fit,
           data = clinical_blca,
           pval = T,
           risk.table = T,
           xlab = 'Time(months)',
           conf.int=T,
           pval.method=T)


dev.off()


writexl::write_xlsx(clinical_blca,"clinical_blca.xlsx")
writexl::write_xlsx(log_rank_pval_df,"pvalue_table.xlsx")
writexl::write_xlsx(blca_gene_expression,"blca_gene_expression.xlsx")


