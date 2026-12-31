# Inspect raw GBM data (counts + DiffRAC stability RDS)
# TODO: implement
if (!require("readr", quietly = TRUE)) install.packages("readr")
if (!require("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!require("tibble", quietly = TRUE)) install.packages("tibble")

library(readr)
library(dplyr)
library(tibble)

# Define paths
raw_dir <- "data/raw"
processed_dir <- "data/processed"
dir.create(processed_dir, showWarnings = FALSE, recursive = TRUE)

rds_path <- file.path(raw_dir, "GBM.DiffRAC_stability.rds")

# 2. Load and Inspect
stability_data <- readRDS(rds_path)
cat("Class:      ", class(stability_data), "\n")
if (is.data.frame(stability_data) || is.matrix(stability_data)) {
  cat("Dimensions: ", paste(dim(stability_data), collapse = " x "), "\n")
}
cat("Names/Cols: ", paste(head(names(stability_data), 15), collapse = ", "), "\n")
cat("\n--- First 6 Rows ---\n")

print(head(stability_data))

# 3. Extraction Logic (TEMPLATE)
# IMPORTANT: You MUST verify the column names printed above and adjust the 
# `rename` step below to match the actual DiffRAC output.
  # Preserve rownames if they contain gene IDs (common in DESeq2/DiffRAC outputs)
df_clean <- stability_data %>%
  rownames_to_column(var = "temp_id") %>%
  as_tibble()

# --- ADJUST COLUMN NAMES HERE BASED ON INSPECTION OUTPUT ---
# Common DiffRAC names: log2FoldChange, lfcSE, padj, baseMean, gene, chromosome
# We map them to our target schema: gene_id, delta_stability, SE, padj, chromosome

labels_df <- df_clean %>%
  rename(
    # Replace 'temp_id' with actual Ensembl ID column if it exists as a named column
    gene_id = temp_id, 
    # REPLACE 'log2FoldChange' with the actual stability coefficient column name
    delta_stability = log2FoldChange, 
    # REPLACE 'lfcSE' with the actual standard error column name
    SE = lfcSE,
    # REPLACE 'padj' with the actual adjusted p-value column name
    padj = padj
    # Add chromosome = chromosome if the column exists
  ) %>%
  select(gene_id, delta_stability, SE, padj, everything()) %>% # Keeps chromosome if present
  filter(!is.na(gene_id), !is.na(delta_stability)) %>%
  mutate(gene_id = as.character(gene_id)) %>%
  distinct(gene_id, .keep_all = TRUE)

# 4. Save Output
output_path <- file.path(processed_dir, "labels.csv")
write_csv(labels_df, output_path)
cat("\n✅ Success: Saved", nrow(labels_df), "rows to", output_path, "\n")
