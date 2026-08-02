library(DESeq2)
library(ggplot2)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/scripts")

dds <- readRDS("dds_GSE234934.rds")
vsd <- readRDS("vsd_GSE234934.rds")

coldata <- as.data.frame(colData(dds))  

dim(assay(vsd)) 
table(coldata$timepoint) 

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/machine_learning/pca")

#PCA 
zf_vsd_matrix <- assay(vsd)
pca_GSE234934 <- prcomp(t(zf_vsd_matrix), scale = TRUE)

#scree plot 
pca_var <- pca_GSE234934$sdev^2
pca_var_pct <- round(pca_var / sum(pca_var) * 100, 1)

png("Scree plot GSE234934.png", width = 800, height = 500, res = 100)
barplot(pca_var_pct[1:10],  
        main = "Scree Plot: GSE234934",
        xlab = "Principal Component",
        ylab = "Percent Variation",
        names.arg = paste0("PC", 1:10))
dev.off()

#PCA plot, colored by timepoint
pca_data <- data.frame(
  Sample = rownames(pca_GSE234934$x),
  PC1 = pca_GSE234934$x[, 1],
  PC2 = pca_GSE234934$x[, 2],
  timepoint = coldata$timepoint
)

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = timepoint)) +
  geom_point(size = 3) +
  xlab(paste0("PC1 - ", pca_var_pct[1], "%")) +
  ylab(paste0("PC2 - ", pca_var_pct[2], "%")) +
  theme_bw() +
  ggtitle("PCA: Colored by timepoint") 

pca_plot
ggsave("PCA Manual Timepoint GSE234934.png", pca_plot, width = 7, height = 6, dpi = 300)

#top genes driving PC1 
lscores<- pca_GSE234934$rotation[, 1]
gscores <- abs(lscores)
gscores_ranked <- sort(gscores, decreasing = TRUE)

top10_pc1 <- names(gscores_ranked[1:10])
top10_pc1  

#loading direction for the top 10 genes
pca_GSE234934$rotation[top10_pc1, 1]

#variance of each gene across all 61 samples
gvariances <- apply(zf_vsd_matrix, 1, var)

top500_variable_genes <- names(sort(gvariances, decreasing = TRUE))[1:500]

vsd_top500 <- zf_vsd_matrix[top500_variable_genes, ]

pca_top500 <- prcomp(t(vsd_top500), scale = TRUE)

pca_var_top500 <- pca_top500$sdev^2
pca_var_pct_top500<- round(pca_var_top500 / sum(pca_var_top500) * 100, 1)

pca_data_top500<- data.frame(
  Sample    = rownames(pca_top500$x),
  PC1       = pca_top500$x[, 1],
  PC2       = pca_top500$x[, 2],
  timepoint = coldata$timepoint
)

pca_plot_top500 <- ggplot(pca_data_top500, aes(x = PC1, y = PC2, color = timepoint)) +
  geom_point(size = 3) +
  xlab(paste0("PC1 - ", pca_var_pct_top500[1], "%")) +
  ylab(paste0("PC2 - ", pca_var_pct_top500[2], "%")) +
  theme_bw() +
  ggtitle("PCA: Top 500 variable genes, colored by timepoint)")

pca_plot_top500
ggsave("PCA Top500 Timepoint GSE234934.png", pca_plot_top500, width = 7, height = 6, dpi = 300)

lscores_top500<- pca_top500$rotation[, 1]
gscores_top500 <- abs(lscores_top500)
top10_pc1_top500<- names(sort(gscores_top500, decreasing = TRUE)[1:10])
top10_pc1_top500

#Hierarchical Clustering 

#install.packages("dendextend")

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/machine_learning/hierarchical_clustering")

library(dendextend)

sample_dist <- dist(t(vsd_top500))  

#dendrogram 
hclust <- hclust(sample_dist, method = "complete")

dend <- as.dendrogram(hclust)

tp_colors<- c(unop = "#F8766D", `1Dpci` = "#00BA38", `7Dpci` = "#619CFF")
sample_order <- coldata[labels(dend), "timepoint"]
labels_colors(dend) <- tp_colors[as.character(sample_order)]

png("hclust_samples Top500 GSE234934.png", width = 1400, height = 600, res = 120)
plot(dend, main = "Hierarchical Clustering: Top 500 variable genes")
dev.off()

plot(dend, main = "Hierarchical Clustering: Top 500 variable genes")

cluster_assign<- cutree(hclust, k = 3)

cluster_vs_timepoint <- table(
  Cluster   = cluster_assign,
  Timepoint = coldata$timepoint
)
cluster_vs_timepoint

cluster_vs_strain <- table(
  Cluster = cluster_assign,
  Strain  = coldata$strain
)
cluster_vs_strain

#K-means Clustering

#install.packages("factoextra")

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/machine_learning/kmeans")

library(ggplot2)
library(factoextra)

kmeans_inp <- t(vsd_top500)   

#elbow method 
set.seed(42)  

wcss <- numeric(10)
for (k in 1:10) {
  km_temp <- kmeans(kmeans_inp, centers = k, nstart = 25)
  wcss[k] <- km_temp$tot.withinss
}

png("kmeans_elbow GSE234934.png", width = 800, height = 500, res = 100)
plot(1:10, wcss, type = "b", pch = 19,
     main = "Elbow Method: GSE234934",
     xlab = "Number of clusters (k)",
     ylab = "Total within-cluster sum of squares")
dev.off()

plot(1:10, wcss, type = "b", pch = 19,
     main = "Elbow Method: GSE234934",
     xlab = "Number of clusters (k)",
     ylab = "Total within-cluster sum of squares")

set.seed(42)
kmeans_res <- kmeans(kmeans_inp, centers = 3, nstart = 25)

kmeans_vs_timepoint<- table(
  Cluster   = kmeans_res$cluster,
  Timepoint = coldata$timepoint
)
kmeans_vs_timepoint

print(kmeans_vs_timepoint)

cluster_labels <- c(
  "1" = "Cluster 1 (mostly 1Dpci)",
  "2" = "Cluster 2 (unop-leaning mix)",
  "3" = "Cluster 3 (7Dpci-leaning mix)"
)

kmeans_res_labeled <- kmeans_res
kmeans_res_labeled$cluster <- factor(
  cluster_labels[as.character(kmeans_res$cluster)]
)

#K-means cluster plot 
kmeans_cluster_plot<- fviz_cluster(
  kmeans_res_labeled,
  data = kmeans_inp,
  geom = "point",
  ellipse.type = "convex",
  palette = c("#F8766D", "#00BA38", "#619CFF"),
  ggtheme = theme_bw(),
  main = "K-means Clustering (k=3)\nClusters labeled by dominant timepoint composition"
) +
  labs(color = "Cluster", fill = "Cluster", shape = "Cluster")

kmeans_cluster_plot
ggsave("kmeans_cluster Plot GSE234934.png", kmeans_cluster_plot, width = 8, height = 6, dpi = 300)

#Random Forest 

#install.packages("randomForest")
#install.packages("caret")

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/machine_learning/random_forest")

library(randomForest)
library(caret)     # for stratified splitting — createDataPartition()
library(ggplot2)

#feature matrix + target 
rf_data <- as.data.frame(t(vsd_top500))
rf_data$timepoint <- coldata$timepoint

#stratified train/test split
set.seed(42)
train_index <- createDataPartition(rf_data$timepoint, p = 0.7, list = FALSE)

train_data <- rf_data[train_index, ]
test_data <- rf_data[-train_index, ]

cat("Training samples:", nrow(train_data), "\n")
cat("Test samples:", nrow(test_data), "\n")
table(train_data$timepoint)   # confirm each class is represented
table(test_data$timepoint)

#train random forest on the training set 
set.seed(42)
rf_model <- randomForest(timepoint ~ ., data = train_data,
                                   ntree = 500, proximity = TRUE, importance = TRUE)
rf_model  

#confusion matrix 
test_prec <- predict(rf_model, test_data)

cm <- table(
  Predicted = test_prec,
  Actual    = test_data$timepoint
)

cm

test_acc <- sum(diag(cm)) / sum(cm)
cat("Test set accuracy:", round(test_acc * 100, 1), "%\n")

oob_error <- rf_model$err.rate[500, "OOB"]
cat("OOB error rate (training):", round(oob_error * 100, 1), "%\n")
cat("Test set error rate:", round((1 - test_acc) * 100, 1), "%\n")

#variable importance 
png("rf Variable Importance GSE234934.png", width = 900, height = 700, res = 100)
varImpPlot(rf_model, n.var = 20, main = "Top 20 Genes: Random Forest Importance")
dev.off()

varImpPlot(rf_model, n.var = 20, main = "Top 20 Genes: Random Forest Importance")

#top 10 gene IDs by importance
imp_scores <- importance(rf_model)
top10_rf_genes <- rownames(imp_scores)[
  order(imp_scores[, "MeanDecreaseGini"], decreasing = TRUE)
][1:10]
top10_rf_genes

#Cross-validation check

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

deg_1Dpci_vs_unop <- read.csv("DEGs_1Dpci_vs_unop.csv")$X
deg_7Dpci_vs_unop <- read.csv("DEGs_7Dpci_vs_unop.csv")$X
deg_1Dpci_vs_7Dpci <- read.csv("DEGs_1Dpci_vs_7Dpci.csv")$X

overlap_check <- data.frame(
  rf_gene            = top10_rf_genes,
  in_1Dpci_vs_unop   = top10_rf_genes %in% deg_1Dpci_vs_unop,
  in_7Dpci_vs_unop   = top10_rf_genes %in% deg_7Dpci_vs_unop,
  in_1Dpci_vs_7Dpci  = top10_rf_genes %in% deg_1Dpci_vs_7Dpci,
  in_PC1_top10       = top10_rf_genes %in% top10_pc1_top500
)

overlap_check

overlap_check$any_overlap <- rowSums(overlap_check[, 2:5]) > 0
cat("RF genes that also appear in at least one other method:",
    sum(overlap_check$any_overlap), "out of 10\n")

#Random Forest evaluation metrics 
cm

#manual precision & recall

#unop
precision_unop <- cm["unop", "unop"] / sum(cm["unop", ])
recall_unop <- cm["unop", "unop"] / sum(cm[, "unop"])

#1Dpci
precision_1Dpci <- cm["1Dpci", "1Dpci"] / sum(cm["1Dpci", ])
recall_1Dpci <- cm["1Dpci", "1Dpci"] / sum(cm[, "1Dpci"])

#7Dpci
precision_7Dpci <- cm["7Dpci", "7Dpci"] / sum(cm["7Dpci", ])
recall_7Dpci <- cm["7Dpci", "7Dpci"] / sum(cm[, "7Dpci"])

manual_metrics <- data.frame(
  Class     = c("unop", "1Dpci", "7Dpci"),
  Precision = round(c(precision_unop, precision_1Dpci, precision_7Dpci), 3),
  Recall    = round(c(recall_unop, recall_1Dpci, recall_7Dpci), 3)
)
manual_metrics

#cross-check 
library(caret)

full_metrics <- confusionMatrix(
  data      = test_prec,   
  reference = test_data$timepoint  
)

full_metrics                
full_metrics$byClass         

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/machine_learning/random_forest")

write.csv(manual_metrics, "rf Precision Recall GSE234934.csv", row.names = FALSE)

byclass_df <- as.data.frame(full_metrics$byClass)
byclass_df$Class <- rownames(byclass_df)
byclass_df <- byclass_df[, c(ncol(byclass_df), 1:(ncol(byclass_df) - 1))] 

write.csv(byclass_df, "RF Full Metrics GSE234934.csv", row.names = FALSE)


capture.output(full_metrics, file = "RF Full ConfusionMatrix GSE234934.txt")



