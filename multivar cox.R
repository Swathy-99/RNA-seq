library("gdata")

clinical_blca <- read_xlsx("F:/msc/s4/thesis/OBJECTIVE_1/TCGA/clinical_blca.xlsx")
clinical_blca=clinical_blca[order(clinical_blca$bcr_patient_barcode),]

blca_gene_expression <- read_xlsx("F:/msc/s4/thesis/OBJECTIVE_1/TCGA/blca_gene_expression.xlsx")

length(unique(clinical_blca$bcr_patient_barcode))
length(unique(blca_gene_expression$geneinfoHT))

identical(blca_gene_expression$geneinfoHT,clinical_blca$bcr_patient_barcode)

clinical_blca=merge(clinical_blca,blca_gene_expression, by.x="bcr_patient_barcode",
                    by.y="geneinfoHT",
                    all.x=T)


##set classes

clinical_blca[,c(7,31:53)]=as.numeric(clinical_blca[,c(7,31:53)])
class(clinical_blca[,32])

res.cox <- coxph(Surv(months, dead) ~ HSPB6+GATA6+MRGPRF+ADRB3+DARC+LRRC25+ADAM33+CSDC2+PCP4+BDKRB2+MNDA+FOLR2+CDH11+FILIP1+ZEB2+TRIP13+CLMP+PRUNE2+RAD54L+TGFB1I1+SGCD+KCNE4+KCNMA1,
                 data =  clinical_blca)
summary(res.cox)

# Extract data 

library(survivalAnalysis)

res=cox_as_data_frame(res.cox)

res$coefficients=res.cox$coefficients

writexl::write_xlsx(res,"Multivariate cox Results.xlsx")

png("multivariate cox forest plot.png", width=1500, height=800)
ggforest(res.cox, noDigits = 4)

dev.off()
