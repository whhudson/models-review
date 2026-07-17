################################################################################
# 01_pseudobulk_pauken.R
#
# Pseudobulk Pauken et al. JEM — MC38 exhausted CD8 T cells
#
# Input:  data/Pauken_JEM/GSE158520_MouseIntegratedTumor.rds (Seurat object)
# Output: data/Pauken_JEM/pseudobulk_mc38.txt
#
# Run this script ONCE before running 02_analysis.R.
# Requires the Seurat package.
################################################################################

library(Seurat)

obj <- readRDS("data/Pauken_JEM/GSE158520_MouseIntegratedTumor.rds")

cat("Cells per cluster:\n")
print(table(obj$Seurat_clusters))

cat("\nCells per sample:\n")
print(table(obj$Sample))

# Check exhaustion markers by cluster to identify the Tex clusters.
markers <- c("Pdcd1", "Havcr2", "Lag3", "Tox", "Tcf7", "Gzmb", "Entpd1")
markers_present <- markers[markers %in% rownames(obj)]

mat        <- GetAssayData(obj, assay = "RNA")[markers_present, ]
cluster_ids <- obj$Seurat_clusters

cat("\nMean log-normalized expression of Tex markers by cluster:\n")
avg <- sapply(sort(unique(cluster_ids)), function(cl) {
  rowMeans(mat[, cluster_ids == cl, drop = FALSE])
})
colnames(avg) <- paste0("c", sort(unique(cluster_ids)))
print(round(avg, 2))

# ── Pseudobulk ────────────────────────────────────────────────────────────────
# Exclude clusters 2, 4, 8 (PD-1lo / non-exhausted)
exclude_clusters <- c("2", "4", "8")
tex_cells    <- colnames(obj)[!obj$Seurat_clusters %in% exclude_clusters]
kept_clusters <- setdiff(sort(unique(obj$Seurat_clusters)), exclude_clusters)

cat(sprintf("\nPseudobulking %d cells from cluster(s) %s (excluding %s)\n",
            length(tex_cells),
            paste(kept_clusters, collapse = ", "),
            paste(exclude_clusters, collapse = ", ")))

mat_all    <- GetAssayData(obj, assay = "RNA")[, tex_cells]
pseudobulk <- rowMeans(mat_all)
pseudobulk <- pseudobulk[pseudobulk > 0]

out <- data.frame(gene = names(pseudobulk), mean_expr = pseudobulk)
write.table(out, "data/Pauken_JEM/pseudobulk_mc38.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Wrote %d genes to data/Pauken_JEM/pseudobulk_mc38.txt\n", nrow(out)))
