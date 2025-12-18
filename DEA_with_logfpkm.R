library("limma")

data <- read.delim("FPKM_merged_Common_genes.txt" , sep="\t",
                   header = T, stringsAsFactors = F , row.names = 1)

sampledata <- read.delim("sample_batch_annotation.txt" , sep="\t",
                         header = T, stringsAsFactors = F , row.names = 1)
data <- as.matrix(data)
class(data)="numeric"

data=log2(data+0.1)

f <- factor(sampledata$condition)

design <- model.matrix(~0 + f + Batch, sampledata)
cont.matrix <- makeContrasts(P1="fTumor-fNormal",  levels=design)

fit <- lmFit(data, design)

fit2  <- contrasts.fit(fit, cont.matrix)

plotSA(fit2)

fit3  <- eBayes(fit2,trend = TRUE) 

res=topTable(fit3, n=Inf,coef="P1", sort.by = "p"
         )

res$genes=rownames(res)

res=res[,c(7,1:6)]

writexl::write_xlsx(res,"all deg tumor vs control limma.xlsx")

###visualizations

qqt(fit3$t, df=fit3$df.prior+fit3$df.residual,
    pch=16,cex=0.2)
abline(0,1, col="red", lwd=2)

#lambda <- fit3$lambda
#inflation_factor <- median(qchisq(0.5, df=1)) / lambda

#chisq <- res$P.Values^2
#chisq <- res$chisq
#chisq <- qchisq(1-res$P.Value,1)
#median(chisq)/qchisq(0.5,1)

#plotMDS(data)

bioplotr::plot_qq(res$P.Value, lambda=TRUE)

save(res, file = "DE_with batch effect considered.RData")

