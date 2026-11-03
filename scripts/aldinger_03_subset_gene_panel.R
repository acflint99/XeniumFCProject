# Clear the environment
rm(list = ls())

# load libraries
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(here)
library(Cairo) # Required for CairoTIFF

# Define and create output directories ----
plot_path <- here("outputs", "references", "aldinger", "plots")
RDS_path <- here("outputs", "references", "aldinger", "rds")

dir.create(plot_path, recursive = TRUE, showWarnings = FALSE)
dir.create(RDS_path, recursive = TRUE, showWarnings = FALSE)

# =====================================================
# Source the color palette and aesthetics
# =====================================================
# Adjust the path inside here() if your file is in a subfolder (e.g., here("scripts", "color_palette.R"))
source(here("scripts", "color_palette.R"))

# =====================================================
# Load and Subset the FC dataset
# =====================================================
# Use here() to dynamically build paths relative to the project root
Aldinger = readRDS(file.path(RDS_path, "Aldinger_newClusters_newUMAPv1.rds"))
xenium_genes <- readRDS(here("inputs", "xenium_5k_genes.rds"))

genes_present <- intersect(xenium_genes, rownames(Aldinger))

AldingerSubset <- subset(
  Aldinger,
  features = genes_present
)

# number of genes actually present in your object
cat("Number of overlapping genes:", length(genes_present), "\n") 

# export new Seurat object as .rds
saveRDS(AldingerSubset, file = file.path(RDS_path, "Aldinger_newClusters_newUMAPv1_5k.rds"))

# =====================================================
# Redo PCA & UMAP
# =====================================================
# 1️⃣ Normalize data
AldingerSubset_newUMAP <- NormalizeData(AldingerSubset, normalization.method = "LogNormalize", scale.factor = 10000)

# 2️⃣ Find variable features
AldingerSubset_newUMAP <- FindVariableFeatures(AldingerSubset_newUMAP, selection.method = "vst", nfeatures = 2000)

# 3️⃣ Scale all panel genes
AldingerSubset_newUMAP <- ScaleData(AldingerSubset_newUMAP, features = rownames(AldingerSubset_newUMAP))

# 4️⃣ Run PCA
AldingerSubset_newUMAP <- RunPCA(AldingerSubset_newUMAP, features = VariableFeatures(AldingerSubset_newUMAP))

# 5️⃣ Find neighbors
AldingerSubset_newUMAP <- FindNeighbors(AldingerSubset_newUMAP, dims = 1:50)

# 6️⃣ Run UMAP
AldingerSubset_newUMAP <- RunUMAP(AldingerSubset_newUMAP, dims = 1:50)

# =====================================================
# Plot UMAP using imported palette and save as TIFF
# =====================================================
# Set Idents to ensure factor levels match your imported celltype_order
Idents(AldingerSubset_newUMAP) <- factor(
  AldingerSubset_newUMAP$clusters_refined, 
  levels = celltype_order
)

# Plot UMAP, mapping colors to your cluster_colors vector
p2 <- DimPlot(AldingerSubset_newUMAP, reduction = "umap", group.by = "clusters_refined") +
  scale_color_manual(values = cluster_colors) +
  ggtitle("Aldinger: UMAP of Refined Clusters")

# Save using CairoTIFF
CairoTIFF(filename = file.path(plot_path, "AldingerUMAP_newClusters_5k_newUMAP50v2.tiff"),
          width = 7, height = 6, units = "in", res = 600)
print(p2)
dev.off()

# =====================================================
# Cleanup scale.data to reduce file size
# =====================================================
# Get assay names
assay_names <- names(AldingerSubset_newUMAP@assays)

# Loop over assays and clear scale.data
for (assay in assay_names) {
  AldingerSubset_newUMAP[[assay]]@scale.data <- matrix()
}

# export new Seurat object as .rds
saveRDS(AldingerSubset_newUMAP, file = file.path(RDS_path, "Aldinger_newClusters_newUMAPv2_5k.rds"))

# =====================================================
# Check key cell type markers via DotPlot
# =====================================================
# Reference DotPlots omit retired state/uncertainty labels while retaining all
# configured marker panels as contrast features.
dotplot_levels <- reference_dotplot_identities(AldingerSubset_newUMAP$clusters_refined)
if (!length(dotplot_levels)) stop("No retained biological Aldinger labels for the reference DotPlot.")
Idents(AldingerSubset_newUMAP) <- factor(
  AldingerSubset_newUMAP$clusters_refined, 
  levels = rev(intersect(celltype_order, unique(AldingerSubset_newUMAP$clusters_refined)))
)

# Use only configured markers that are present in the active panel assay.
dotplot_assay <- DefaultAssay(AldingerSubset_newUMAP)
existing_markers <- lapply(
  reference_broad_markers(),
  function(features) intersect(features, rownames(AldingerSubset_newUMAP[[dotplot_assay]]))
)
existing_markers <- existing_markers[lengths(existing_markers) > 0L]
if (!length(existing_markers)) {
  stop("None of the configured broad-cell markers are present in the Aldinger panel object.")
}

p3 <- workflow_dotplot(
  AldingerSubset_newUMAP,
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
  ggtitle("Aldinger: High-Specificity Marker Expression by Cluster")
p3_display <- patchwork::wrap_elements(full = workflow_dotplot_grob(p3))

# 1. Save Dotplot using CairoTIFF
CairoTIFF(filename = file.path(plot_path, "AldingerDotPlot_newclusters_5k_newUMAP50v2_markers.tiff"),
          width = 10, height = 6, units = "in", res = 600)
print(p3_display)
dev.off()

# 2. Save Dotplot as PDF
ggplot2::ggsave(
  filename = file.path(plot_path, "AldingerDotPlot_newclusters_5k_newUMAP50v2_markers.pdf"), 
  plot = p3_display, 
  width = 10, 
  height = 6,
  device = grDevices::cairo_pdf
)
