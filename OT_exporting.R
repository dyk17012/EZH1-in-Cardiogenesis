library(Seurat)
library(dplyr)
library(Matrix) # For safe, fast math

# --- STEP 1: PREPARE THE METADATA (DAYS) ---
message("Preparing Cell Metadata...")
meta_df <- invitro_obj@meta.data
meta_df$Cell_ID <- rownames(meta_df)
meta_df$Stage <- Idents(invitro_obj)

meta_df <- meta_df %>%
  mutate(day = case_when(
    Stage == "H1" ~ 0,
    Stage == "H2" ~ 2,
    Stage == "H3" ~ 5,
    Stage == "H4" ~ 15,
    Stage == "H5" ~ 30,
    TRUE ~ NA_real_
  )) %>%
  filter(!is.na(day))

valid_cells <- meta_df$Cell_ID
invitro_subset <- subset(invitro_obj, cells = valid_cells)

# --- STEP 2: BULLETPROOF GENE SELECTION ---
message("Bypassing Seurat v5 bug to select genes...")

# Try to get them from the parent object first
var_genes <- VariableFeatures(invitro_obj)

# If empty, do the math manually to find the 2,000 most variable genes
if (length(var_genes) == 0) {
  message("Calculating variances manually...")
  expr_data <- LayerData(invitro_subset, assay = "RNA", layer = "data")
  
  # Fast variance calculation for large single-cell matrices
  gene_means <- rowMeans(expr_data)
  gene_vars <- rowMeans(expr_data^2) - gene_means^2
  
  # Sort and pick the top 2000
  var_genes <- names(sort(gene_vars, decreasing = TRUE))[1:2000]
}

# Add our specific growth and target genes
key_genes <- c("EZH1", "EZH2", "MKI67", "PCNA", "CDK1", "TOP2A", "POU5F1", "TNNT2")
export_genes <- unique(c(key_genes, var_genes))

# Make sure we only ask for genes that actually exist in the dataset
available_genes <- rownames(invitro_subset)
export_genes <- intersect(export_genes, available_genes)

# Extract the final matrix safely
message("Extracting final matrix...")
expr_mat <- as.matrix(LayerData(invitro_subset, assay = "RNA", layer = "data")[export_genes, ])

# Transpose for Python (Rows = Cells, Columns = Genes)
expr_mat_t <- t(expr_mat)

# --- STEP 3: EXPORT TO CSV ---
message("Exporting to CSV (This may take a minute)...")
write.csv(meta_df[, c("Cell_ID", "day")], "wot_metadata.csv", row.names = FALSE)
write.csv(expr_mat_t, "wot_expression.csv", row.names = TRUE)

message("SUCCESS! Your data is ready for Machine Learning.")

