# DESeq2 Analysis — GSE234934 Zebrafish

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(apeglm)
library(pheatmap)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/data")

rawdata <- read.csv("GSE234934_RAW.csv")
newdata <- rawdata
head(newdata)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

rownames(newdata) <- rawdata$GeneID
newdata$GeneID <- NULL

dim(newdata)
colnames(newdata)

countmatrix <- as.matrix(newdata)
mode(countmatrix) <- "integer"

class(newdata)
class(countmatrix)
head(countmatrix)

colnames(countmatrix)

#Metadata
sample <- colnames(countmatrix)
strain <- sapply(strsplit(sample, "_"), `[`, 1)
timepoint <- sapply(strsplit(sample, "_"), `[`, 2)

coldata <- data.frame(
  row.names = sample,
  strain    = factor(strain),
  timepoint = factor(timepoint)
)
coldata

#QC checks
all(colnames(newdata) %in% rownames(coldata))
all(colnames(newdata) == rownames(coldata))

colnames(countmatrix)
coldata

sum(duplicated(rawdata$GeneID))  # should be 0
sum(duplicated(newdata$GeneID))  # should be 0
sum(is.na(countmatrix))          # should be 0

cat("Sample order matches metadata: ",
    all(colnames(countmatrix) == rownames(coldata)), "\n")

table(coldata$strain, coldata$timepoint)

#Ref Group 
coldata$timepoint <- relevel(coldata$timepoint, ref = "unop")
coldata$timepoint

dds <- DESeqDataSetFromMatrix(
  countData = countmatrix,
  colData   = coldata,
  design    = ~ strain + timepoint
)
dds

keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]
cat("Genes kept after filtering:", nrow(dds), "\n")

dds <- DESeq(dds)
resultsNames(dds)

#Pairwise Comparisons 
#1Dpci_vs_unop
res_1Dpci_vs_unop <- lfcShrink(
  dds,
  coef = "timepoint_1Dpci_vs_unop",
  type = "apeglm"
)
deg_1Dpci_vs_unop <- subset(
  as.data.frame(res_1Dpci_vs_unop),
  padj < 0.05 & abs(log2FoldChange) > 1
)
write.csv(deg_1Dpci_vs_unop, "DEGs_1Dpci_vs_unop.csv")
cat("\n1Dpci vs unop:", nrow(deg_1Dpci_vs_unop), "DEGs\n")

#7Dpci_vs_unop
res_7Dpci_vs_unop <- lfcShrink(
  dds,
  coef = "timepoint_7Dpci_vs_unop",
  type = "apeglm"
)
deg_7Dpci_vs_unop <- subset(
  as.data.frame(res_7Dpci_vs_unop),
  padj < 0.05 & abs(log2FoldChange) > 1
)
write.csv(deg_7Dpci_vs_unop, "DEGs_7Dpci_vs_unop.csv")
cat("\n7Dpci vs unop:", nrow(deg_7Dpci_vs_unop), "DEGs\n")

# 1Dpci_vs_7Dpci
res_1Dpci_vs_7Dpci <- lfcShrink(
  dds,
  contrast = c("timepoint", "1Dpci", "7Dpci"),
  type = "ashr"
)
deg_1Dpci_vs_7Dpci <- subset(
  as.data.frame(res_1Dpci_vs_7Dpci),
  padj < 0.05 & abs(log2FoldChange) > 1
)
write.csv(deg_1Dpci_vs_7Dpci, "DEGs_1Dpci_vs_7Dpci.csv")
cat("1Dpci vs 7Dpci:", nrow(deg_1Dpci_vs_7Dpci), "DEGs\n")

#Significant Gene Lists 
genes_1Dpci_vs_unop <- rownames(deg_1Dpci_vs_unop)
genes_7Dpci_vs_unop <- rownames(deg_7Dpci_vs_unop)
genes_1Dpci_vs_7Dpci <- rownames(deg_1Dpci_vs_7Dpci)

#Export files
setwd("C:/Disha/Bioinfo_Project/code/Results")

write.table(genes_1Dpci_vs_unop, "1Dpci_vs_unop.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(genes_7Dpci_vs_unop, "7Dpci_vs_unop.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(genes_1Dpci_vs_7Dpci, "1Dpci_vs_7Dpci.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
cat("All files created successfully!\n")

#DEG summary 

deg_summary <- data.frame(
  Comparison = c("1Dpci_vs_unop"),
  Upregulated = c(sum(deg_1Dpci_vs_unop$log2FoldChange > 0)),
  Downregulated = c(sum(deg_1Dpci_vs_unop$log2FoldChange < 0)),
  Total = c(nrow(deg_1Dpci_vs_unop))
)
print(deg_summary)

deg_summary <- data.frame(
  Comparison = c("7Dpci_vs_unop"),
  Upregulated = c(sum(deg_7Dpci_vs_unop$log2FoldChange > 0)),
  Downregulated = c(sum(deg_7Dpci_vs_unop$log2FoldChange < 0)),
  Total = c(nrow(deg_7Dpci_vs_unop))
)
print(deg_summary)

deg_summary <- data.frame(
  Comparison = c("1Dpci_vs_7Dpci"),
  Upregulated = c(sum(deg_1Dpci_vs_7Dpci$log2FoldChange > 0)),
  Downregulated = c(sum(deg_1Dpci_vs_7Dpci$log2FoldChange < 0)),
  Total = c(nrow(deg_1Dpci_vs_7Dpci))
)
print(deg_summary)

#MA plot
png("MA_1Dpci_vs_unop.png", width = 600, height = 500, res = 100)
plotMA(res_1Dpci_vs_unop, main = "1Dpci vs unop")
dev.off()

png("MA_7Dpci_vs_unop.png", width = 600, height = 500, res = 100)
plotMA(res_7Dpci_vs_unop, main = "7Dpci vs unop")
dev.off()

png("MA_1Dpci_vs_7Dpci.png", width = 600, height = 500, res = 100)
plotMA(res_1Dpci_vs_7Dpci, main = "1Dpci vs 7Dpci")
dev.off()

#PCA plot
vsd <- vst(dds, blind = TRUE)

PCA_timepoint <- plotPCA(vsd, intgroup = "timepoint") +
  ggtitle("Colored by timepoint")
PCA_timepoint
ggsave("PCA_timepoint.png", PCA_timepoint, width = 6, height = 5, dpi = 300)

PCA_strain <- plotPCA(vsd, intgroup = "strain") +
  ggtitle("Colored by strain")
PCA_strain
ggsave("PCA_strain.png", PCA_strain, width = 6, height = 5, dpi = 300)

#Volcano plot
make_volcano <- function(res_object, plot_title) {
  
  res_df <- as.data.frame(res_object)
  res_df <- res_df[!is.na(res_df$padj), ]
  res_df$gene <- rownames(res_df)
  
  res_df$sig <- ifelse(res_df$padj < 0.05 & res_df$log2FoldChange > 1, "Upregulated",
                       ifelse(res_df$padj < 0.05 & res_df$log2FoldChange < -1, "Downregulated",
                              "Not Significant"))
  
  top_up <- head(res_df[res_df$sig == "Upregulated", ][
    order(res_df[res_df$sig == "Upregulated", ]$padj), ], 5)
  
  top_down <- head(res_df[res_df$sig == "Downregulated", ][
    order(res_df[res_df$sig == "Downregulated", ]$padj), ], 5)
  
  top_genes <- rbind(top_up, top_down)
  
  p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Downregulated"   = "blue",
                                  "Upregulated"     = "red",
                                  "Not Significant" = "grey")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "blue", alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.5) +
    geom_text_repel(data = top_genes,
                    aes(label = gene),
                    size = 2.5,
                    max.overlaps = 10,
                    box.padding = 0.3,
                    segment.size = 0.3,
                    segment.color = "black") +
    labs(title = plot_title,
         x     = "log2 Fold Change",
         y     = "-log10(adjusted p-value)",
         color = "Expression") +
    theme_bw()
  
  return(p)
}

volcano_1Dpci_vs_unop <- make_volcano(res_1Dpci_vs_unop, "1Dpci vs unop")
volcano_7Dpci_vs_unop <- make_volcano(res_7Dpci_vs_unop, "7Dpci vs unop")
volcano_1Dpci_vs_7Dpci <- make_volcano(res_1Dpci_vs_7Dpci, "1Dpci vs 7Dpci")

volcano_1Dpci_vs_unop
volcano_7Dpci_vs_unop
volcano_1Dpci_vs_7Dpci

ggsave("volcano_1Dpci_vs_unop.png", volcano_1Dpci_vs_unop, width = 6, height = 5, dpi = 300)
ggsave("volcano_7Dpci_vs_unop.png", volcano_7Dpci_vs_unop, width = 6, height = 5, dpi = 300)
ggsave("volcano_1Dpci_vs_7Dpci.png", volcano_1Dpci_vs_7Dpci, width = 6, height = 5, dpi = 300)


# pheatmap
library(pheatmap)
library(RColorBrewer)

zf_degs_1dpci_vs_unop <- deg_1Dpci_vs_unop
zf_degs_1dpci_vs_unop <- zf_degs_1dpci_vs_unop[order(zf_degs_1dpci_vs_unop$padj), ]

#Top 50 DEGs by significance 
top50_1dpci_vs_unop <- rownames(head(zf_degs_1dpci_vs_unop, 50))

zf_vsd_matrix <- assay(vsd)
top50_exp_matrix <- zf_vsd_matrix[top50_1dpci_vs_unop, ]

#Z-Score each gene across samples 
top50_exp_scaled <- t(scale(t(top50_exp_matrix)))

#Column Annotation 
zf_sample_annotation <- data.frame(
  strain    = coldata$strain,
  timepoint = coldata$timepoint,
  row.names = rownames(coldata)
)

zf_annotation_colors <- list(
  timepoint = c(unop = "#F8766D", `1Dpci` = "#00BA38", `7Dpci` = "#619CFF"),
  strain    = brewer.pal(7, "Set2")
)
names(zf_annotation_colors$strain) <- levels(coldata$strain)

#0 = white, up = red, down = blue
zf_heatmap_palette <- colorRampPalette(c("#2166ac", "white", "#d73027"))(100)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/pheatmap")

pheatmap(
  top50_exp_scaled,
  color              = zf_heatmap_palette,
  clustering_method  = "complete",
  annotation_col     = zf_sample_annotation,
  annotation_colors  = zf_annotation_colors,
  show_rownames      = TRUE,
  show_colnames      = FALSE,
  fontsize_row       = 7,
  main               = "Top 50 DEGs: 1Dpci vs unop",
  filename           = "heatmap_top50_1Dpci_vs_unop.png",
  width              = 10,
  height             = 12
)


# UpSetR 

#install.packages("UpSetR")

library(UpSetR)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

txt_GSE234934 <- list.files(pattern = "\\.txt$")

glist_GSE234934 <- list()

for (file in txt_GSE234934) {
  genes_this_contrast <- readLines(file)
  genes_this_contrast <- trimws(genes_this_contrast)          # drop stray whitespace
  genes_this_contrast <- genes_this_contrast[genes_this_contrast != ""]  # drop blank lines
  genes_this_contrast <- unique(genes_this_contrast)           # no duplicate gene IDs within a contrast
  
  contrast_name <- gsub("\\.txt$", "", file)   
  glist_GSE234934[[contrast_name]] <- genes_this_contrast
}

upset_GSE234934 <- fromList(glist_GSE234934)

upset(upset_GSE234934,
      nsets = length(glist_GSE234934),   
      nintersects = 30,
      order.by = "freq",                     
      keep.order = TRUE,
      sets.bar.color = "steelblue",
      main.bar.color = "darkred",
      point.size = 2.5,
      line.size = 1,
      mainbar.y.label = "Intersection Size",
      sets.x.label = "DEG Count per Contrast",
      text.scale = c(1.2, 1.2, 1.0, 1.0, 1.5, 1.0))

#extract genes shared across all 3 contrasts 
core_genes <- Reduce(intersect, glist_GSE234934)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/upsetr")

png("upset_GSE234934.png", width = 10, height = 6, units = "in", res = 300)
upset(upset_GSE234934,
      nsets = length(glist_GSE234934),
      nintersects = 30,
      order.by = "freq",
      keep.order = TRUE,
      sets.bar.color = "steelblue",
      main.bar.color = "darkred",
      point.size = 2.5,
      line.size = 1,
      mainbar.y.label = "Intersection Size",
      sets.x.label = "DEG Count per Contrast",
      text.scale = c(1.2, 1.2, 1.0, 1.0, 1.5, 1.0))
dev.off()

writeLines(core_genes, "intersect_genes_GSE234934.txt")

# ggpubr

#install.packages("ggpubr")

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

library(ggpubr)

#top row: volcano plots for the 3 pairwise contrasts
volcano <- ggarrange(
  volcano_1Dpci_vs_unop,
  volcano_7Dpci_vs_unop,
  volcano_1Dpci_vs_7Dpci, 
  ncol = 3, nrow = 1,
  labels = c("A", "B", "C"),
  common.legend = TRUE,   
  legend = "bottom"
)

#bottom row: PCA plots colored by timepoint vs. by strain 
pca <- ggarrange(
  PCA_timepoint,
  PCA_strain,
  ncol = 2, nrow = 1,
  labels = c("D", "E")
)

combined_fig <- ggarrange(
  volcano, pca,
  ncol = 1, nrow = 2,
  heights = c(1, 1.1)   
)

combined_fig

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/ggpubr")

ggsave("combined_figures_GSE234934.png",
       combined_fig,
       width = 15, height = 10, dpi = 300)

# GO/KEGG enrichment

# BiocManager::install(c("clusterProfiler", "org.Dr.eg.db"))

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

library(clusterProfiler)
library(org.Dr.eg.db)

#background/universe j
bg_genes <- rownames(dds)
cat("Background universe size:", length(bg_genes), "\n")

entrez_map_bg <- bitr(
  bg_genes,
  fromType = "ENSEMBL",
  toType   = "ENTREZID",
  OrgDb    = org.Dr.eg.db
)

#1Dpci vs unop
go_bp_1Dpci_vs_unop <- enrichGO(
  gene          = genes_1Dpci_vs_unop,
  universe      = bg_genes,
  OrgDb         = org.Dr.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

go_bp_res_1Dpci_vs_unop <- as.data.frame(go_bp_1Dpci_vs_unop)
write.csv(go_bp_res_1Dpci_vs_unop, "GO_BP_1Dpci_vs_unop.csv", row.names = FALSE)
cat("1Dpci_vs_unop- GO BP terms:", nrow(go_bp_res_1Dpci_vs_unop), "\n")

go_dp_1Dpci_vs_unop <- dotplot(go_bp_1Dpci_vs_unop, showCategory = 15) +
  ggtitle("GO Biological Process: 1Dpci vs unop")
ggsave("GO_BP_dotplot_1Dpci_vs_unop.png", go_dp_1Dpci_vs_unop, width = 8, height = 7, dpi = 300)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

entrez_map_1Dpci_vs_unop <- bitr(
  genes_1Dpci_vs_unop, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Dr.eg.db
)
cat("1Dpci_vs_unop- DEGs mapped to Entrez:", nrow(entrez_map_1Dpci_vs_unop),
    "of", length(genes_1Dpci_vs_unop), "\n")

kegg_1Dpci_vs_unop <- enrichKEGG(
  gene          = entrez_map_1Dpci_vs_unop$ENTREZID,
  universe      = entrez_map_bg$ENTREZID,
  organism      = "dre",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

kegg_1Dpci_vs_unop <- setReadable(kegg_1Dpci_vs_unop, OrgDb = org.Dr.eg.db, keyType = "ENTREZID")
kegg_res_1Dpci_vs_unop <- as.data.frame(kegg_1Dpci_vs_unop)
write.csv(kegg_res_1Dpci_vs_unop, "KEGG_1Dpci_vs_unop.csv", row.names = FALSE)
cat("1Dpci_vs_unop- KEGG pathways:", nrow(kegg_res_1Dpci_vs_unop), "\n")

kegg_dp_1Dpci_vs_unop <- dotplot(kegg_1Dpci_vs_unop, showCategory = 15) +
  ggtitle("KEGG Pathways: 1Dpci vs unop")
ggsave("KEGG_dotplot_1Dpci_vs_unop.png", kegg_dp_1Dpci_vs_unop, width = 8, height = 7, dpi = 300)

#7Dpci vs unop

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

go_bp_7Dpci_vs_unop <- enrichGO(
  gene          = genes_7Dpci_vs_unop,
  universe      = bg_genes,
  OrgDb         = org.Dr.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

go_bp_res_7Dpci_vs_unop <- as.data.frame(go_bp_7Dpci_vs_unop)
write.csv(go_bp_res_7Dpci_vs_unop, "GO_BP_7Dpci_vs_unop.csv", row.names = FALSE)
cat("7Dpci_vs_unop- GO BP terms:", nrow(go_bp_res_7Dpci_vs_unop), "\n")

go_dp_7Dpci_vs_unop <- dotplot(go_bp_7Dpci_vs_unop, showCategory = 15) +
  ggtitle("GO Biological Process: 7Dpci vs unop")
ggsave("GO_BP_dotplot_7Dpci_vs_unop.png", go_dp_7Dpci_vs_unop, width = 8, height = 7, dpi = 300)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

entrez_map_7Dpci_vs_unop <- bitr(
  genes_7Dpci_vs_unop, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Dr.eg.db
)
cat("7Dpci_vs_unop- DEGs mapped to Entrez:", nrow(entrez_map_7Dpci_vs_unop),
    "of", length(genes_7Dpci_vs_unop), "\n")

kegg_7Dpci_vs_unop <- enrichKEGG(
  gene          = entrez_map_7Dpci_vs_unop$ENTREZID,
  universe      = entrez_map_bg$ENTREZID,
  organism      = "dre",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

kegg_7Dpci_vs_unop <- setReadable(kegg_7Dpci_vs_unop, OrgDb = org.Dr.eg.db, keyType = "ENTREZID")
kegg_res_7Dpci_vs_unop <- as.data.frame(kegg_7Dpci_vs_unop)
write.csv(kegg_res_7Dpci_vs_unop, "KEGG_7Dpci_vs_unop.csv", row.names = FALSE)
cat("7Dpci_vs_unop- KEGG pathways:", nrow(kegg_res_7Dpci_vs_unop), "\n")

kegg_dp_7Dpci_vs_unop <- dotplot(kegg_7Dpci_vs_unop, showCategory = 15) +
  ggtitle("KEGG Pathways: 7Dpci vs unop")
ggsave("KEGG_dotplot_7Dpci_vs_unop.png", kegg_dp_7Dpci_vs_unop, width = 8, height = 7, dpi = 300)

#1Dpci vs 7Dpci

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

go_bp_1Dpci_vs_7Dpci <- enrichGO(
  gene          = genes_1Dpci_vs_7Dpci,
  universe      = bg_genes,
  OrgDb         = org.Dr.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

go_bp_res_1Dpci_vs_7Dpci <- as.data.frame(go_bp_1Dpci_vs_7Dpci)
write.csv(go_bp_res_1Dpci_vs_7Dpci, "GO_BP_1Dpci_vs_7Dpci.csv", row.names = FALSE)
cat("1Dpci_vs_7Dpci- GO BP terms:", nrow(go_bp_res_1Dpci_vs_7Dpci), "\n")

go_dp_1Dpci_vs_7Dpci <- dotplot(go_bp_1Dpci_vs_7Dpci, showCategory = 15) +
  ggtitle("GO Biological Process: 1Dpci vs 7Dpci")
ggsave("GO_BP_dotplot_1Dpci_vs_7Dpci.png", go_dp_1Dpci_vs_7Dpci, width = 8, height = 7, dpi = 300)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/deseq2")

entrez_map_1Dpci_vs_7Dpci <- bitr(
  genes_1Dpci_vs_7Dpci, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Dr.eg.db
)
cat("1Dpci_vs_7Dpci- DEGs mapped to Entrez:", nrow(entrez_map_1Dpci_vs_7Dpci),
    "of", length(genes_1Dpci_vs_7Dpci), "\n")

kegg_1Dpci_vs_7Dpci <- enrichKEGG(
  gene          = entrez_map_1Dpci_vs_7Dpci$ENTREZID,
  universe      = entrez_map_bg$ENTREZID,
  organism      = "dre",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

setwd("C:/Disha/GSE234934_zebrafish heart regeneration/results/go_kegg")

kegg_1Dpci_vs_7Dpci <- setReadable(kegg_1Dpci_vs_7Dpci, OrgDb = org.Dr.eg.db, keyType = "ENTREZID")
kegg_res_1Dpci_vs_7Dpci <- as.data.frame(kegg_1Dpci_vs_7Dpci)
write.csv(kegg_res_1Dpci_vs_7Dpci, "KEGG_1Dpci_vs_7Dpci.csv", row.names = FALSE)
cat("1Dpci_vs_7Dpci- KEGG pathways:", nrow(kegg_res_1Dpci_vs_7Dpci), "\n")

kegg_dp_1Dpci_vs_7Dpci <- dotplot(kegg_1Dpci_vs_7Dpci, showCategory = 15) +
  ggtitle("KEGG Pathways: 1Dpci vs 7Dpci")
ggsave("KEGG_dotplot_1Dpci_vs_7Dpci.png", kegg_dp_1Dpci_vs_7Dpci, width = 8, height = 7, dpi = 300)


setwd("C:/Disha/GSE234934_zebrafish heart regeneration/scripts")

saveRDS(dds, "dds_GSE234934.rds")
saveRDS(vsd, "vsd_GSE234934.rds")

cat("Saved dds and vsd to Results folder- ready for ML script\n")
