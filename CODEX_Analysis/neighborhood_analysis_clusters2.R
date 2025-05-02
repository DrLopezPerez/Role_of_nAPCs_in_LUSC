#!/usr/bin/env Rscript
# -----------------------------
# Load required libraries
# -----------------------------
library(dplyr)
library(Seurat)
library(ggplot2)
library(future)
library(pbapply)
library(parallel)

set.seed(42)  # For reproducibility

# Set a sequential plan for memory efficiency.
plan("sequential")
options(future.globals.maxSize = 250000 * 1024^2)  # 250 GB

# -----------------------------
# Load Data and Create Full Seurat Object (Query)
# -----------------------------
# Load the aggregated data frame (agg_df)
agg_df <- readRDS("/gpfs/gsfs12/users/lopezperezd2/CODEX_data/agg_df.rds")

# Load the subsampled (reference) Seurat object with final_cluster_names in its metadata.
neighborhood_seurat_sampled <- readRDS("/gpfs/gsfs12/users/lopezperezd2/CODEX_data/neighborhood_seurat_sampled_final.rds")

# Build the full feature matrix from agg_df.
full_feature_cols <- setdiff(colnames(agg_df), 
                             c("sample_name", "neighborhood", "condition", "center_x", "center_y"))
features_matrix_full <- as.matrix(agg_df[, full_feature_cols])
# Transpose so that rows become features and columns become neighborhoods.
features_matrix_full <- t(features_matrix_full)
colnames(features_matrix_full) <- rownames(agg_df)

# Create the full Seurat object.
full_neighborhood_seurat <- CreateSeuratObject(counts = features_matrix_full)

# Add metadata (including spatial coordinates).
meta_full <- agg_df[, c("sample_name", "condition", "center_x", "center_y")]
rownames(meta_full) <- rownames(agg_df)
full_neighborhood_seurat <- AddMetaData(full_neighborhood_seurat, metadata = meta_full)

# Normalize, scale, and run PCA on the full object.
full_neighborhood_seurat <- NormalizeData(full_neighborhood_seurat, normalization.method = "LogNormalize", scale.factor = 1)
full_neighborhood_seurat <- ScaleData(full_neighborhood_seurat)
VariableFeatures(full_neighborhood_seurat) <- rownames(full_neighborhood_seurat[["RNA"]])
full_neighborhood_seurat <- RunPCA(full_neighborhood_seurat, features = VariableFeatures(full_neighborhood_seurat), npcs = 24)

# Set the number of PCs to use for label transfer.
available_pcs_full <- ncol(full_neighborhood_seurat@reductions$pca@cell.embeddings)
pc_use_full <- min(24, available_pcs_full)
cat("Using", pc_use_full, "PCs for label transfer.\n")

# -----------------------------
# Label Propagation (Transfer Clusters)
# -----------------------------
# Filter the reference object to remove cells with NA in final_cluster_names.
reference_valid <- subset(neighborhood_seurat_sampled, cells = Cells(neighborhood_seurat_sampled)[
  !is.na(neighborhood_seurat_sampled@meta.data$final_cluster_names)
])
refdata <- as.character(reference_valid@meta.data$final_cluster_names)
cat("Number of reference cells used for label transfer:", length(refdata), "\n")
print(table(refdata))

# Find transfer anchors between the reference (subsampled) and the full object.
anchors <- FindTransferAnchors(
  reference = reference_valid,
  query = full_neighborhood_seurat,
  dims = 1:pc_use_full,
  reduction = "pcaproject"
)

# Transfer the cluster labels.
predicted_labels <- TransferData(
  anchorset = anchors,
  refdata = refdata,
  dims = 1:pc_use_full
)

# Add the predicted labels to the full object metadata.
full_neighborhood_seurat <- AddMetaData(full_neighborhood_seurat, metadata = predicted_labels)

# Check the distribution of predicted labels.
cat("Distribution of predicted labels:\n")
print(table(full_neighborhood_seurat@meta.data$predicted.id))

# -----------------------------
# Run UMAP on the Full Object for Visualization
full_neighborhood_seurat <- RunUMAP(full_neighborhood_seurat, dims = 1:pc_use_full)

# Save the Full Seurat Object with Transferred Labels
saveRDS(full_neighborhood_seurat, file = "/gpfs/gsfs12/users/lopezperezd2/CODEX_data/full_neighborhood_seurat_with_labels.rds")
cat("Full neighborhood Seurat object with transferred labels saved.\n")






