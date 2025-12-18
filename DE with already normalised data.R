
library("limma")
library("edgeR")

data <- read.delim("FPKM_merged_Common_genes.txt" , sep="\t",
                   header = T, stringsAsFactors = F , row.names = 1)


sampledata <- read.delim("sample_batch_annotation.txt" , sep="\t",
                         header = T, stringsAsFactors = F , row.names = 1)

data <- as.matrix(data)
class(data)="numeric"

f <- factor(sampledata$condition)


#to create DGEL object
dge <- DGEList(counts=data)

#to filter
#keep <- filterByExpr(dge, design >0)
#dge <- dge[keep,,keep.lib.sizes=FALSE]


dge <- calcNormFactors(dge)

design <- model.matrix(~0 + f + Batch, sampledata)


#voom approach
v <- voom(dge,design, plot = TRUE)

# define contrast matrix
cont.matrix <- makeContrasts(P1="fTumor-fNormal",  levels=design)

 
#limma pipeline for differential expression
fit <- lmFit(v, design)

fit2  <- contrasts.fit(fit, cont.matrix)

fit3  <- eBayes(fit2) ##till here completed


#####
# the results 
res <- topTable(fit3,coef=1,n = Inf, adjust="fdr", p = 0.05)

plotMDS(v, col=as.numeric(design), main="MDS plot")
legend("topright", legend=c("Normal", "Tumor"), col=1:322, pch=15)
 
