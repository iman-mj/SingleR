#call packages
library(SingleR)
library(SummarizedExperiment)
library(celldex)
library(zellkonverter)
library(Matrix)
library(Rtsne)

#data
data <- readH5AD("I:/UT/T_4/Bioinformatics/Project1_Bioinformatics/scBERT-Data-Model-Gene2Vec/Neurips_scbert_preprocessed.h5ad")
data

assay(data, "logcounts") <- log1p(assay(data, "X"))
colnames(colData(data))

#ref & query
set.seed(42)
n_cells <- ncol(data)
n_ref <- floor(0.8 * n_cells)
idx_ref <- sample(seq_len(n_cells), size = n_ref)
idx_query <- setdiff(seq_len(n_cells), idx_ref)

ref_sce <- data[, idx_ref]
query_sce <- data[, idx_query]

ref_labels <- as.character(colData(ref_sce)$cell_type)
true_labels <- as.character(colData(query_sce)$cell_type)

#SingleR
pred <- SingleR(test = query_sce,
                ref = ref_sce,
                labels = ref_labels,
                assay.type.test = "logcounts",
                assay.type.ref = "logcounts")
pred_labels <- as.character(pred$labels)

#confusion matrix
conf <- table(True = true_labels, Pred = pred_labels)
print(conf)

#accuracy & F1
TP <- diag(conf)
FP <- colSums(conf) - TP
FN <- rowSums(conf) - TP

precision <- ifelse(TP+FP==0, 0, TP/(TP+FP))
recall    <- ifelse(TP+FN==0, 0, TP/(TP+FN))
f1        <- ifelse(precision+recall==0, 0, 2*precision*recall/(precision+recall))

accuracy  <- sum(TP)/sum(conf)
macroF1   <- mean(f1)
microPrec <- sum(TP)/(sum(TP)+sum(FP))
microRec  <- sum(TP)/(sum(TP)+sum(FN))
microF1   <- 2*microPrec*microRec/(microPrec+microRec)

metrics <- data.frame(
  Class     = rownames(conf),
  Precision = precision,
  Recall    = recall,
  F1        = f1
)
print(metrics)
cat(sprintf("Accuracy: %.4f\nMacro F1: %.4f\nMicro F1: %.4f\n",
            accuracy, macroF1, microF1))

#heatmap
conf_pct <- prop.table(conf, 1)*100
heatmap(conf_pct,
        Rowv = NA, Colv = NA,
        scale = "none",
        margins = c(8,8),
        main = "SingleR-Confusion Matrix-Neurips")

#t-SNE plots (Neurips)
#---create TSNE1 , TSNE2
expr_query <- t(as.matrix(assay(query_sce, "logcounts")))
tsne_res <- Rtsne(expr_query, dims = 2, perplexity = 30, pca = TRUE, verbose = TRUE, max_iter = 1000)

tsne_df <- as.data.frame(tsne_res$Y)
colnames(tsne_df) <- c("TSNE1", "TSNE2")
tsne_df$TrueLabel <- true_labels
tsne_df$PredLabel <- pred_labels

par(mfrow=c(1,2), mar=c(5,5,4,8), xpd=TRUE)
#---True labels
plot(tsne_df$TSNE1 , tsne_df$TSNE2, col=factor(tsne_df$TrueLabel),
     pch=16, cex=0.5, main="t-SNE (True Labels)")
legend("topright", inset=c(-0.15,0),
       legend=levels(factor(true_labels)),
       col=1:length(levels(factor(tsne_df$TrueLabel))), 
       pch=16, cex=0.6, bty="n")
#---Predicted labels
plot(tsne_df$TSNE1 , tsne_df$TSNE2, col=factor(tsne_df$PredLabel),
     pch=16, cex=0.5, main="t-SNE (Predicted Labels)")
legend("topright", inset=c(-0.15,0),
       legend=levels(factor(true_labels)),
       col=1:length(levels(factor(tsne_df$PredLabel))), 
       pch=16, cex=0.6, bty="n")


#t-SNE plots (Zheng68K)
if (all(c("TSNE.1","TSNE.2") %in% colnames(colData(query_sce)))) {
  tsne1 <- colData(query_sce)$TSNE.1
  tsne2 <- colData(query_sce)$TSNE.2

  par(mfrow=c(1,2), mar=c(5,5,4,8), xpd=TRUE)
  
  #True labels
  plot(tsne1, tsne2, col=factor(true_labels),
       pch=16, cex=0.5, main="t-SNE (True Labels)")
  legend("topright", inset=c(-0.65,0),
         legend=levels(factor(true_labels)),
         col=1:length(levels(factor(true_labels))), 
         pch=16, cex=0.6, bty="n")
  
  #Predicted labels
  plot(tsne1, tsne2, col=factor(pred_labels),
       pch=16, cex=0.5, main="t-SNE (Predicted Labels)")
  legend("topright", inset=c(-0.65,0),
         legend=levels(factor(pred_labels)),
         col=1:length(levels(factor(pred_labels))), 
         pch=16, cex=0.6, bty="n")
  
  par(mfrow=c(1,1), mar=c(5,4,4,2)+0.1, xpd=FALSE)
} else {
  warning("Not exit")
}

#save result
write.csv(metrics, "singleR_metrics.csv", row.names = FALSE)
write.csv(as.data.frame(conf), "singleR_confusion_matrix.csv")
saveRDS(pred, "singleR_results.rds")
