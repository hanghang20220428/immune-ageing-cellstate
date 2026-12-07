# 07_L4_subcluster.R
# T-cell subclustering used by the Layer-4 projection.
#
#       5.0results/Tsub_celltype_count.csv

rm(list = ls())
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(harmony)
  library(dplyr)
  library(future)
})

setwd("K:/aging_sc")
OUT <- "5.0results"
EXPORT <- file.path(OUT, "h5ad_export_tsub")
dir.create(EXPORT, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(OUT, "Tsub_subcluster.log")
sink(LOG, split = TRUE)

cat("==================================================================\n")
cat(sprintf("[%s] START T-subcluster\n", format(Sys.time())))
cat(sprintf("R: %s | Seurat: %s\n", R.version.string, as.character(packageVersion("Seurat"))))

set.seed(42)

cat(sprintf("[%s] loading 1.1GSE157007_Celltype.rdata ...\n", format(Sys.time())))
t0 <- Sys.time()
load("1.1GSE157007_Celltype.rdata")   # -> sce
cat(sprintf("  loaded in %.1f min | %d genes x %d cells\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(sce), ncol(sce)))
cat("  assays     :", paste(Assays(sce), collapse = ", "), "\n")
cat("  reductions :", paste(Reductions(sce), collapse = ", "), "\n")
cat("  meta cols  :", paste(colnames(sce@meta.data), collapse = ", "), "\n")
cat("\n-- Celltype counts --\n"); print(table(sce$Celltype))
cat("\n-- group counts --\n");    print(table(sce$group))
cat("\n-- sample (orig.ident) --\n"); print(table(sce$orig.ident))

DefaultAssay(sce) <- "RNA"
t_cells <- c("CD4+ T cell", "CD8+ T cell")
cat(sprintf("\n[%s] subsetting T cells: %s\n", format(Sys.time()), paste(t_cells, collapse = " + ")))
sce_t <- subset(sce, subset = Celltype %in% t_cells)
cat(sprintf("  T subset: %d genes x %d cells\n", nrow(sce_t), ncol(sce_t)))
cat("  RNA layers:", paste(Layers(sce_t[["RNA"]]), collapse = ", "), "\n")
sce_t <- tryCatch({
  j <- JoinLayers(sce_t)
  cat("  JoinLayers OK ->", paste(Layers(j[["RNA"]]), collapse = ", "), "\n"); j
}, error = function(e) { cat("  JoinLayers skipped:", conditionMessage(e), "\n"); sce_t })
print(table(sce_t$Celltype))
cat("\n-- T subset: Celltype x group --\n"); print(table(sce_t$Celltype, sce_t$group))

rm(sce); gc(verbose = FALSE)
cat(sprintf("  full object released, RAM freed\n"))

cat(sprintf("\n[%s] NormalizeData / HVG / Scale / PCA\n", format(Sys.time())))
sce_t <- NormalizeData(sce_t, verbose = FALSE)
sce_t <- FindVariableFeatures(sce_t, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
sce_t <- ScaleData(sce_t, verbose = FALSE)
sce_t <- RunPCA(sce_t, npcs = 30, verbose = FALSE)

USE_RED <- "pca"
cat(sprintf("[%s] RunHarmony (group.by.vars = orig.ident)\n", format(Sys.time())))
harm_ok <- tryCatch({
  sce_t <- RunHarmony(sce_t, group.by.vars = "orig.ident",
                      reduction = "pca", dims.use = 1:30,
                      reduction.save = "harmony", verbose = FALSE)
  TRUE
}, error = function(e) { cat("  Harmony FAILED:", conditionMessage(e), "\n"); FALSE })

if (harm_ok && "harmony" %in% Reductions(sce_t)) {
  USE_RED <- "harmony"
  cat("  -> using harmony reduction\n")
} else {
  cat("  -> FALLBACK to uncorrected pca reduction\n")
}

cat(sprintf("\n[%s] FindNeighbors / FindClusters (res=1.0) / UMAP [%s]\n",
            format(Sys.time()), USE_RED))
sce_t <- FindNeighbors(sce_t, reduction = USE_RED, dims = 1:30, verbose = FALSE)
sce_t <- FindClusters(sce_t, resolution = 1.0, verbose = FALSE)
sce_t <- RunUMAP(sce_t, reduction = USE_RED, dims = 1:30, verbose = FALSE)

n_cl <- nlevels(sce_t$seurat_clusters)
cat(sprintf("  clusters found: %d\n", n_cl))
print(table(sce_t$seurat_clusters))

cat(sprintf("\n[%s] FindAllMarkers (wilcox, only.pos)\n", format(Sys.time())))
plan(multisession, workers = 4)
mar <- FindAllMarkers(sce_t, only.pos = TRUE, min.pct = 0.25,
                      logfc.threshold = 0.25, verbose = FALSE)
plan(sequential)
write.csv(mar, file.path(OUT, "Tsub_cluster_markers.csv"), row.names = FALSE)
cat(sprintf("  markers: %d rows -> Tsub_cluster_markers.csv\n", nrow(mar)))
cat("\n-- top5 per cluster --\n")
top5 <- mar %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5) %>%
  summarise(top = paste(gene, collapse = ", "), .groups = "drop")
print(as.data.frame(top5), row.names = FALSE)

panel <- list(
  lineage       = c("CD3D","CD3E","CD4","CD8A","CD8B","IL7R","CD40LG","TRDC","TRGC1","TRGC2"),
  naive_Tcm     = c("CCR7","SELL","LEF1","TCF7"),
  Treg          = c("FOXP3","IL2RA","CTLA4","IKZF2","TNFRSF4"),
  Tfh           = c("CXCR5","BCL6","PDCD1","ICOS"),
  Th1           = c("IFNG","TBX21","CXCR3"),
  Th2           = c("GATA3","IL4","CCR4"),
  Th17          = c("RORC","IL17A","CCR6","KLRB1"),
  cytotox       = c("GZMA","GZMB","GZMH","GZMK","PRF1","NKG7","GNLY","FGFBP2"),
  Tem           = c("S100A4","ANXA1","CD69","CCL5"),
  Temra         = c("FCGR3A","CX3CR1","KLRG1","ZEB2","B3GAT1"),
  MAIT          = c("SLC4A10","ZBTB16","NCR3","TRAV1-2"),
  exhaustion    = c("HAVCR2","LAG3","TOX","TIGIT"),
  proliferating = c("MKI67","TOP2A","STMN1","TYMS","PCNA")
)
panel_genes <- unique(unlist(panel))
panel_genes <- panel_genes[panel_genes %in% rownames(sce_t)]
cat(sprintf("\n  canonical panel: %d/%d genes present\n",
            length(panel_genes), length(unique(unlist(panel)))))

avg <- AverageExpression(sce_t, assays = "RNA", features = panel_genes,
                         group.by = "seurat_clusters", layer = "data")$RNA
avg <- as.data.frame(as.matrix(avg))
avg$gene   <- rownames(avg)
avg$module <- NA_character_
for (m in names(panel)) avg$module[avg$gene %in% panel[[m]]] <- m
avg <- avg %>% select(module, gene, everything())
write.csv(avg, file.path(OUT, "Tsub_canonical_markers.csv"), row.names = FALSE)
cat("  -> Tsub_canonical_markers.csv\n")

cat(sprintf("\n[%s] exporting T-subset to %s\n", format(Sys.time()), EXPORT))
cnt <- tryCatch(LayerData(sce_t, assay = "RNA", layer = "counts"),
                error = function(e) {
                  cat("  LayerData(counts) failed ->", conditionMessage(e), "\n")
                  cat("  retry with JoinLayers\n")
                  sce_t <<- JoinLayers(sce_t)
                  LayerData(sce_t, assay = "RNA", layer = "counts")
                })
cat(sprintf("  counts: %d genes x %d cells\n", nrow(cnt), ncol(cnt)))

writeMM(cnt, file.path(EXPORT, "matrix.mtx"))
write.table(data.frame(gene = rownames(cnt)), file.path(EXPORT, "genes.tsv"),
            row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(data.frame(bc = colnames(cnt)), file.path(EXPORT, "barcodes.tsv"),
            row.names = FALSE, col.names = FALSE, quote = FALSE)

obs <- data.frame(
  barcode  = colnames(cnt),
  Tcluster = paste0("T", as.character(sce_t$seurat_clusters)),
  Celltype = as.character(sce_t$Celltype),
  group    = as.character(sce_t$group),
  sample   = as.character(sce_t$orig.ident),
  stringsAsFactors = FALSE
)
write.csv(obs, file.path(EXPORT, "obs.csv"), row.names = FALSE)
cat("  -> matrix.mtx / genes.tsv / barcodes.tsv / obs.csv\n")

xt <- as.data.frame.matrix(table(obs$Tcluster, obs$group))
xt$Tcluster <- rownames(xt)
xt <- xt %>% select(Tcluster, everything())
write.csv(xt, file.path(OUT, "Tsub_celltype_count.csv"), row.names = FALSE)
cat("\n-- cluster x group --\n"); print(xt, row.names = FALSE)

saveRDS(sce_t, file.path(OUT, "GSE157007_Tsub.rds"))
cat(sprintf("\n[%s] saved GSE157007_Tsub.rds\n", format(Sys.time())))
cat(sprintf("[%s] ALL DONE | %d cells, %d clusters, reduction=%s\n",
            format(Sys.time()), ncol(sce_t), n_cl, USE_RED))
sink()
