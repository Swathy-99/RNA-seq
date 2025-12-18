library("TCGAbiolinks")
library("survminer")
library("survival")
library("SummarizedExperiment")
library("tidyverse")
library("readxl")
library(gtsummary)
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

colnames(clinical_blca[,c(31:53)])

labelled::var_label(clinical_blca) <- list(
  DARC = "DARC*",
  BDKRB2="BDKRB2*",
  FOLR2="FOLR2*",
  ZEB2="ZEB2*",
  CLMP="CLMP*",
  TGFB1I1="TGFB1I1*",
  KCNE4="KCNE4*"#this variable is a numeric -> label works
)

##Perform Univariate Cox for all Genes
univ.cox <- coxph(Surv(months, dead) ~ TGFB1I1, data = clinical_blca)

univ.cox <- coxph(Surv(months, dead) ~ ADAM33, data = clinical_blca)%>%
  tbl_regression(exp = TRUE)

univ.cox

univ.cox

summary(univ.cox)
# 

covariates <- colnames(clinical_blca)[31:53]

univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(months, dead)~', x)))

univ_models <- lapply( univ_formulas, function(x){coxph(x, data = clinical_blca)})

# Extract data 

univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         p.value<-signif(x$wald["pvalue"], digits=3)
                         wald.test<-signif(x$wald["test"], digits=3)
                         beta<-signif(x$coef[1], digits=3);#coeficient beta
                         HR <-signif(x$coef[2], digits=5);#exp(beta)
                         HR.confint.lower <- signif(x$conf.int[,"lower .95"], 4)
                         HR.confint.upper <- signif(x$conf.int[,"upper .95"],4)
                         HR <- paste0(HR, " (", 
                                      HR.confint.lower, "-", HR.confint.upper, ")")
                         res<-c(beta, HR, wald.test, p.value)
                         names(res)<-c("beta", "HR (95% CI for HR)", "wald.test", 
                                       "p.value")
                         return(res)
                         #return(exp(cbind(coef(x),confint(x))))
                       })
res <- t(as.data.frame(univ_results, check.names = FALSE))
res=as.data.frame(res)

res$genes=rownames(res)

writexl::write_xlsx(res,"Univariate Cox results.xlsx")

png("forest plot for univariate cox.png", width=1032, height=738)
forest_model(model_list = univ_models,covariates = covariates,merge_models =T,
             panels = default_forest_panels(univ_models)[c(-3,-4,-8,-13)])

dev.off()
