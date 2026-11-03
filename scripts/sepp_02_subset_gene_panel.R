# Clear the environment
rm(list = ls())

# load libraries
library(Seurat)
#library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(here)
library(Cairo)

# Source the color palette ----
source(here("scripts", "color_palette.R"))

# Define and create output directories ----
plot_path <- here("outputs", "references", "sepp", "plots")
RDS_path <- here("outputs", "references", "sepp", "rds")

dir.create(plot_path, recursive = TRUE, showWarnings = FALSE)
dir.create(RDS_path, recursive = TRUE, showWarnings = FALSE)

#Load the FC dataset----
# Using the RDS_path to read the output generated from the previous script
Sepp = readRDS(file.path(RDS_path, "Sepp_newClusters_newUMAPv1.rds"))

# Update this path if xenium_5k_genes.rds is stored elsewhere relative to your project root
xenium_genes <- readRDS(here("inputs", "xenium_5k_genes.rds"))

genes_present <- intersect(xenium_genes, rownames(Sepp))

SeppSubset <- subset(
  Sepp,
  features = genes_present
)

length(genes_present)  # number of genes actually present in your object

# Apply celltype order from color_palette.R as factor levels
SeppSubset$clusters_refined <- factor(
  SeppSubset$clusters_refined,
  levels = intersect(celltype_order, unique(SeppSubset$clusters_refined))
)
Idents(SeppSubset) <- "clusters_refined"

#check UMAP
p <- DimPlot(SeppSubset, reduction = "umap", group.by = "clusters_refined") +
  scale_color_manual(values = cluster_colors) +
  ggtitle("Sepp: UMAP of Refined Clusters")

CairoTIFF(filename = file.path(plot_path, "SeppUMAP_FC_newClusters_5k.tiff"), width = 7, height = 6, units = "in", res = 600)
print(p)
dev.off()

#export new Seurat object as .rds----
saveRDS(SeppSubset, file = file.path(RDS_path, "Sepp_newClusters_newUMAPv1_5k.rds"))


##redo PCA & UMAP----
# 1️⃣ Normalize data
SeppSubset_newUMAP <- NormalizeData(SeppSubset, normalization.method = "LogNormalize", scale.factor = 10000)

# 2️⃣ Find variable features
SeppSubset_newUMAP <- FindVariableFeatures(SeppSubset_newUMAP, selection.method = "vst", nfeatures = 2000)

# 3️⃣ Scale all panel genes, using smaller processing blocks to reduce peak memory.
SeppSubset_newUMAP <- ScaleData(
  SeppSubset_newUMAP,
  features = rownames(SeppSubset_newUMAP),
  block.size = 250
)

# 4️⃣ Run PCA
SeppSubset_newUMAP <- RunPCA(SeppSubset_newUMAP, features = VariableFeatures(SeppSubset_newUMAP))

# 5️⃣ Find neighbors
SeppSubset_newUMAP <- FindNeighbors(SeppSubset_newUMAP, dims = 1:50)

# retain previous cluster identities and factor order
SeppSubset_newUMAP$clusters_refined <- factor(
  SeppSubset_newUMAP$clusters_refined,
  levels = intersect(celltype_order, unique(SeppSubset_newUMAP$clusters_refined))
)
Idents(SeppSubset_newUMAP) <- "clusters_refined"

# 7️⃣ Run UMAP
SeppSubset_newUMAP <- RunUMAP(SeppSubset_newUMAP, dims = 1:50)

# 8️⃣ Plot UMAP
p2 <- DimPlot(SeppSubset_newUMAP, reduction = "umap", group.by = "clusters_refined") +
  scale_color_manual(values = cluster_colors) +
  ggtitle("Sepp: UMAP of Refined Clusters")

CairoTIFF(filename = file.path(plot_path, "SeppUMAP_FC_newClusters_newUMAP50v2_5k.tiff"), width = 7, height = 6, units = "in", res = 600)
print(p2)
dev.off()

#remove scale.data for all assays to reduce file size----
# Get assay names
assay_names <- names(SeppSubset_newUMAP@assays)

# Loop over assays and clear scale.data
for (assay in assay_names) {
  SeppSubset_newUMAP[[assay]]@scale.data <- matrix()
}

#export new Seurat object as .rds----
saveRDS(SeppSubset_newUMAP, file = file.path(RDS_path, "Sepp_newClusters_newUMAPv2_5k.rds"))


# 1. Reference DotPlots omit retired state/uncertainty labels while retaining
# configured marker panels as contrast features.
dotplot_levels <- reference_dotplot_identities(SeppSubset_newUMAP$clusters_refined)
if (!length(dotplot_levels)) stop("No retained biological Sepp labels for the reference DotPlot.")
Idents(SeppSubset_newUMAP) <- factor(
  SeppSubset_newUMAP$clusters_refined, 
  levels = rev(intersect(celltype_order, unique(SeppSubset_newUMAP$clusters_refined)))
)

# 2. Use only configured markers that are present in the active panel assay.
dotplot_assay <- DefaultAssay(SeppSubset_newUMAP)
existing_markers <- lapply(
  reference_broad_markers(),
  function(features) intersect(features, rownames(SeppSubset_newUMAP[[dotplot_assay]]))
)
existing_markers <- existing_markers[lengths(existing_markers) > 0L]
if (!length(existing_markers)) {
  stop("None of the configured broad-cell markers are present in the Sepp panel object.")
}

p3 <- workflow_dotplot(
  SeppSubset_newUMAP,
  features = existing_markers,
  assay = dotplot_assay,
  idents = rev(dotplot_levels),
  col.min = broad_dotplot_col_min,
  col.max = broad_dotplot_col_max,
  dot.min = broad_dotplot_dot_min / 100,
  dot.scale = broad_dotplot_dot_scale,
  scale.min = broad_dotplot_dot_min,
  scale.max = broad_dotplot_dot_max
)
p3 <- standardize_broad_dotplot(p3, dotplot_levels) +
  ggtitle("Sepp: High-Specificity Marker Expression by Cluster")
p3_display <- patchwork::wrap_elements(full = workflow_dotplot_grob(p3))

CairoTIFF(filename = file.path(plot_path, "SeppDotPlot_FC_newClusters_5k_newUMAP50v2_markers.tiff"), width = 10, height = 6, units = "in", res = 600)
print(p3_display)
dev.off()

ggplot2::ggsave(filename = file.path(plot_path, "SeppDotPlot_FC_newClusters_5k_newUMAP50v2_markers.pdf"), plot = p3_display, device = grDevices::cairo_pdf, width = 10, height = 6)
