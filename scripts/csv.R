# Zebrafish 7-strain cardiac cryo-injury regeneration time course
# GSE234934 — merged raw counts TSV with 61 samples

# Install data.table if needed 
if (!requireNamespace("data.table", quietly = TRUE))
  install.packages("data.table")

library(data.table)

# Set working directory
setwd("C:/DISHA/GSE234934_zebrafish heart regeneration/data")

#Load Raw Data
raw_data <- fread("GSE234934_fish_strains_project2_raw_counts.tsv.gz", header = TRUE)

# Keeping only GeneID and sample count columns 
setnames(raw_data, old = "geneID", new = "GeneID")
count_matrix <- raw_data[, !c("symbol", "description"), with = FALSE]

cat("\nDimensions:", nrow(count_matrix), "genes x", ncol(count_matrix) - 1, "samples\n")
cat("\nFirst 5 rows:\n")
print(head(count_matrix, 5))

#Validation Checks 
cat("\nGene IDs all ENSDARG:",
    all(grepl("^ENSDARG", count_matrix$GeneID)), "\n")
cat("Any duplicate GeneIDs:", sum(duplicated(count_matrix$GeneID)), "\n")
cat("\nAny missing values:", any(is.na(count_matrix)), "\n")
sample_cols <- setdiff(colnames(count_matrix), "GeneID")
cat("Number of sample columns:", length(sample_cols), "\n")
cat("All counts integer:",
    all(sapply(count_matrix[, ..sample_cols], function(x) all(x == floor(x)))), "\n")

# Export to CSV
fwrite(count_matrix, file = "GSE234934_RAW.csv")
cat("\nDone! File saved as: GSE234934_RAW.csv\n")
cat("Shape:", nrow(count_matrix), "genes x", length(sample_cols), "samples\n")