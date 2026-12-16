# =====================================================
# Master Cell Type Color Palette
# Cerebellar Xenium Project
# =====================================================
library(scales) # Required for alpha()
source(here::here("scripts", "R", "consensus_labels.R"))

####broad cluster label colors & order####
# Named vector: names MUST match cluster labels exactly
# Approved neon families: Granule green, GABA teal, RL warm pink, VZ cool pink.
# Shared identities must use the same colors in the VZ and RL palettes below.
cluster_colors <- c(
  Purkinje    = "#1E90FF",  # vivid blue
  GABA        = "#00FFD5",  # neon turquoise; matches GABA Progenitors
  RL          = "#E00065",  # raspberry pink; matches RL SVZ
  UBC         = "#FFC48C",  # pastel peach; matches Immature UBCs
  Granule     = "#39FF14",  # neon green
  VZ          = "#FF00D4",  # cool neon pink
  Glia        = "#8A2BE2",  # electric violet; matches Bergmann Glia
  OPC         = "#FFD700",  # neon yellow
  Meninges    = "#C9B6E4",  # pastel purple
  Vascular    = "#FF1A1A",  # harmonized vascular cells across references
  Immune      = "#E066FF",   # neon lavender
  eCN         = "#FF4500",  # approved new broad identity
  "Cycling Cells" = "#FFFF00",
  Unresolved  = "#707070",
  Unknown = "grey80"
)

# Optional: function to validate palette
validate_palette <- function(labels) {
  missing <- setdiff(labels[!is_unknown_consensus_label(labels)], names(cluster_colors))
  if (length(missing) > 0) {
    stop(
      paste(
        "Missing colors for:",
        paste(missing, collapse = ", ")
      )
    )
  }
}

# Detailed Unknown clusters receive deterministic grey shades. The numbering
# order controls the shade order, so plots remain stable across reruns.
resolve_cluster_colors <- function(labels) {
  labels <- as.character(labels)
  validate_palette(labels)
  colors <- cluster_colors[labels]
  unknown_labels <- labels[is_unknown_consensus_label(labels)]
  if (length(unknown_labels)) {
    unknown_numbers <- suppressWarnings(
      as.integer(sub("^Unknown-", "", unknown_labels))
    )
    unknown_numbers[is.na(unknown_numbers)] <- seq_len(sum(is.na(unknown_numbers)))
    grey_values <- grDevices::gray(
      pmin(0.35 + 0.08 * (unknown_numbers - 1L), 0.83)
    )
    colors[match(unknown_labels, labels)] <- grey_values
  }
  stats::setNames(unname(colors), labels)
}

# Regional VZ/RL objects preserve the original consensus_label for joins and
# append the sample ID only in regional_consensus_label. These helpers keep all
# known biological identities on the master palette while assigning arbitrary,
# deterministic colors to the sample-qualified Unknown identities.
is_sample_qualified_unknown_consensus_label <- function(labels) {
  labels <- trimws(as.character(labels))
  !is.na(labels) & grepl("^Unknown(?:-[0-9]{2,})?_.+$", labels, perl = TRUE)
}

order_regional_consensus_levels <- function(labels, known_order) {
  labels <- unique(trimws(as.character(labels)))
  if (anyNA(labels) || any(!nzchar(labels))) {
    stop("Regional consensus labels must not be blank or missing.")
  }
  unknown <- is_unknown_consensus_label(labels) |
    is_sample_qualified_unknown_consensus_label(labels)
  known_labels <- labels[!unknown]
  unknown_labels <- sort(labels[unknown])
  c(
    intersect(known_order, known_labels),
    setdiff(known_labels, known_order),
    unknown_labels
  )
}

resolve_regional_consensus_colors <- function(labels) {
  labels <- as.character(labels)
  qualified_unknown <- is_sample_qualified_unknown_consensus_label(labels)
  standard_labels <- labels[!qualified_unknown]
  colors <- stats::setNames(rep(NA_character_, length(labels)), labels)
  if (length(standard_labels)) {
    colors[standard_labels] <- resolve_cluster_colors(standard_labels)
  }
  qualified_labels <- labels[qualified_unknown]
  if (length(qualified_labels)) {
    colors[qualified_labels] <- grDevices::hcl.colors(
      length(qualified_labels), "Dynamic"
    )
  }
  colors
}

resolve_sample_qualified_unknown_colors <- function(labels) {
  labels <- as.character(labels)
  colors <- stats::setNames(
    grDevices::hcl.colors(length(labels), "Dynamic"), labels
  )
  if ("Non-Unknown" %in% labels) colors[["Non-Unknown"]] <- "#D9D9D9"
  colors
}

#lock factor order
celltype_order <- c(
  "RL", "UBC", "Granule", "eCN",
  "VZ", "Purkinje", "GABA", "Glia", "OPC", "Meninges",
  "Vascular", "Immune",
  "Cycling Cells", "Unresolved", "Unknown"
)

# Shared scales and figure styling for all current workflow DotPlots.
source(here::here("scripts", "R", "dotplot_helpers.R"))
# Detect an incomplete HPC script sync before any caller loads large objects.
required_dotplot_helpers <- c(
  "workflow_dotplot", "workflow_dotplot_dimensions", "workflow_dotplot_grob"
)
missing_dotplot_helpers <- required_dotplot_helpers[!vapply(
  required_dotplot_helpers,
  function(name) exists(name, mode = "function", inherits = TRUE),
  logical(1)
)]
if (length(missing_dotplot_helpers)) {
  stop(
    "DotPlot helper file is incomplete or outdated; missing: ",
    paste(missing_dotplot_helpers, collapse = ", "),
    ". Sync scripts/R/dotplot_helpers.R together with scripts/color_palette.R ",
    "and the calling plotting script before retrying."
  )
}


if (!"strip_colors" %in% names(formals(workflow_dotplot_grob))) {
  stop("DotPlot helper is outdated. Sync scripts/R/dotplot_helpers.R with scripts/color_palette.R.")
}

standardize_broad_dotplot <- function(plot, label_order = celltype_order) {
  standardize_workflow_dotplot(plot) +
    ggplot2::scale_y_discrete(limits = rev(label_order), drop = FALSE)
}

# Reference DotPlots show only biological labels represented in the reference
# object. Retired state/uncertainty labels are omitted from the identity axis.
reference_dotplot_identities <- function(labels) {
  observed <- unique(as.character(labels))
  observed <- observed[!is.na(observed) & nzchar(observed)]
  setdiff(intersect(celltype_order, observed),
          c("Cycling Cells", "Unresolved", "Unknown"))
}

# Reference DotPlots omit the Cycling Cells facet as well as the corresponding
# identity axis label; other configured markers remain available as contrast
# features even when their reference identity is absent.
reference_broad_markers <- function() {
  markers[names(markers) != "Cycling Cells"]
}

# Consensus reports precede corrected-broad-label application. They retain the
# recorded Cycling Cells identity but do not use cell-cycle markers as a broad
# lineage display panel.
precorrected_broad_markers <- function() {
  markers[names(markers) != "Cycling Cells"]
}

markers <- list(
  "RL" = c("MKI67", "LTBP1", "OTX2"),
  "UBC" = c("EOMES"),
  "Granule" = c("ATOH1", "PAX6", "RELN"),
  "eCN" = c("SLC17A6", "MEIS2"),
  "VZ" = c("PRDM13", "ASCL1"),
  "Purkinje" = c("FOXP2", "CALB1", "DAB1"),
  "GABA" = c("PAX2", "GAD1", "GAD2"),
  "Glia" = c("SOX9", "TNC"),
  "OPC" = c("PDGFRA", "OLIG1"),
  "Meninges" = c("FOXC1", "SLC7A11"),
  "Vascular" = c("CLDN5", "PECAM1"),
  "Immune" = c("P2RY12"),
  "Cycling Cells" = c("TOP2A", "MKI67", "CENPF")
)


####VZ subcluster label colors & order####
vz_markers <- list(
  "VZPs" = c(
    "PTF1A", "PRDM13", "ASCL1", "DLL1", "HES6", "SOX1", "SOX2"
  ),
  "Cell cycle" = c(
    "MKI67", "TOP2A", "PCNA", "RRM2", "TYMS",
    "CDC20", "CCNB1", "CCNB2", "BUB1", "UBE2C"
  ),
  "Purkinje core" = c(
    "RORA", "PCP4", "CA8", "CALB1", "ITPR1", "SKOR2", "DAB1", "FOXP2"
  ),
  "Purkinje subtype" = c(
    "FOXP1", "FOXP4", "EBF1", "EBF2", "EN1",
    "NDNF", "TRPC3", "PCDH10", "EPHA4", "TMEFF2"
  ),
  "GABA progenitors" = c(
    "PAX2", "NEUROG2", "TFAP2A", "TFAP2B", "GAD1", "GAD2"
  ),
  "Golgi / MLI" = c(
    "SLC6A5", "NXPH2", "GRIK3", "SLC6A1", "SP9",
    "PVALB", "SST", "ERBB4", "GRIK1", "KIT"
  ),
  "iCN" = c("SOX14", "DMBX1", "MEIS1", "TAC1", "SLC24A4", "CHRM2"),
  "RG / cycling glia" = c(
    "NES", "FABP7", "PTPRZ1", "EGFR", "BCAN", "SOX9", "NOTCH1", "NOTCH2"
  ),
  "Bergmann glia" = c(
    "SLC1A3", "GDF10", "TNC", "ATP1A2", "HOPX",
    "CACNG5", "FAM107A", "FREM2", "ETV5", "MEGF10"
  ),
  "Astrocyte / ependymal" = c(
    "AQP4", "SLC6A11", "GFAP", "ALDH1L1", "FOXJ1",
    "PIFO", "TTR", "KCNJ10", "GJA1", "FGFR3"
  ),
  "Pre-OPC / OPC" = c(
    "OLIG1", "OLIG2", "SOX8", "PDGFRA", "SOX10",
    "GPR17", "CSPG4", "TNR", "PROM1"
  ),
  "RL VZ" = c(
    "LMX1A", "WLS", "PAX6", "CALCB", "CRYAB",
    "COL2A1", "OTX2", "RSPO3", "WNT3A", "TPBG"
  ),
  "Immature UBC" = c("EOMES", "ZIC2", "ZIC4", "CACNA2D1", "CCND2"),
  "Mature UBC" = c("CBLN1", "RELN", "TRH", "SSTR2", "NEUROD1", "MAB21L1"),
  "eCN" = c("SLC17A6", "C1QL3", "MEIS2", "NTNG2", "NEFL", "CREG2"),
  "Microglia" = c(
    "P2RY12", "AIF1", "TYROBP", "C1QB", "SLCO2B1", "OLFML3", "ITM2A"
  ),
  "Vascular contrast" = c("CLDN5", "PECAM1")
)

# 1. Define the subcluster order (shared across scripts)
# Current approved VZ labels come first. Historical labels remain available
# for reading prior objects, but current Purkinje drivers reject stale labels.
vz_subcluster_order <- c(
  # Resolution-1 VZ taxonomy: approved Purkinje display order.
  "VZPs", "Cycling VZPs", "Cycling Progenitors",
  "Immature Purkinjes", "Purkinjes 1", "Purkinjes 2", "Purkinjes 3", "Purkinjes 4",
  "Maturing Purkinjes",
  "Cycling Purkinjes",
  "GABA Progenitors", "Golgi Cells", "MLIs", "iCN",
  "Glial Progenitors", "Radial Glia", "Bergmann Glia", "Astroglia", "Ependymal Cells",
  "Pre-OPCs", "OPCs", "RL VZ", "Immature UBCs", "Mature UBCs",
  "Immature Neurons", "Unresolved",
  # Legacy resolution-0.8 taxonomy retained for compatibility with prior runs.
  "Maturing PCs", "Early-born PCs", "Late-born PCs", "Patterning PCs",
  "GABA Interneurons",
  "RG Progenitors", "Cycling Glia", "Astrocytes/Ependyma",
  "Differentiating GCs", "eCN",
  "Patterning Purkinjes", "Early-born Purkinjes",
  "Late-born Purkinjes 1", "Late-born Purkinjes 2"
)

# Cells with unresolved lineage remain visible in global and Other plots.
vz_other_subclusters <- c(
  "RL VZ", "Differentiating GCs", "eCN", "Immature UBCs", "Mature UBCs",
  "Immature Neurons", "Unresolved"
)
vz_lineage_subclusters <- setdiff(vz_subcluster_order, vz_other_subclusters)
vz_dotplot_lineage_subclusters <- vz_lineage_subclusters
vz_dotplot_other_subclusters <- vz_other_subclusters

# Display panels aligned with the VZ taxonomy updated 2026-10-19. These do not
# change raw review panels, marker tests, labels, expression scaling, or QC.
vz_compact_lineage_markers <- list(
  "VZ" = c("PRDM13", "ASCL1"),
  "Purkinje" = c(
    "PTGER3", "ITPR1", "FOXP4", "FOXP1", "DAB1", "EBF2", "NDNF", "EBF1",
    "EN1", "PCDH10", "EPHA4", "CALB1", "ETV1", "AJAP1", "NXPH4", "NELL1",
    "VSTM2L", "COL5A1", "CNTNAP4", "NDRG1", "KCNC3", "NEFL",
    "BCL11A", "NPTX2", "RFTN1", "RORB"
  ),
  "GABA" = c(
    "NEUROG2", "NHLH2", "PAX2", "TFAP2B", "GRIK3", "LRRTM1",
    "NXPH2", "CDH22"
  ),
  "Glia" = c(
    "SOX2", "SLC1A3", "TNC", "TOP2A", "AQP4", "FOXJ1"
  ),
  "OPCs" = c("EGFR", "OLIG1", "OLIG2", "PDGFRA")
)
vz_other_markers <- list(
  "RL VZ" = c("CALCB", "OTX2", "RSPO3"),
  "Granule" = c("ATOH1", "SFRP1", "CXCR4"),
  "UBC" = c("CBLN1", "RELN", "TRH"),
  "eCN" = c("MEIS2", "SLC17A6"),
  "Immature Neurons" = c("NREP", "DCX", "STMN1")
)
vz_all_compact_markers <- c(vz_compact_lineage_markers, vz_other_markers)

# Keep only panels represented by observed identities in each merged/sample
# plot. Never drop cells or metadata when hiding an unused display panel.
vz_dotplot_group_identities <- list(
  "VZ" = c("VZPs", "Cycling VZPs", "Cycling Progenitors"),
  "Purkinje" = c(
    "Immature Purkinjes", "Purkinjes 1", "Purkinjes 2", "Purkinjes 3", "Purkinjes 4",
    "Maturing Purkinjes",
    "Cycling Purkinjes"
  ),
  "GABA" = c("GABA Progenitors", "Golgi Cells", "MLIs", "GABA Interneurons", "iCN"),
  "Glia" = c(
    "Glial Progenitors", "RG Progenitors", "Cycling Glia", "Bergmann Glia", "Astrocytes/Ependyma",
    "Radial Glia", "Cycling Radial Glia", "Bergmann Glia", "Astroglia",
    "Ependymal Cells"
  ),
  "OPCs" = c("Pre-OPCs", "OPCs"), "RL VZ" = "RL VZ",
  "Granule" = "Differentiating GCs", "UBC" = "Mature UBCs", "eCN" = "eCN",
  "Immature Neurons" = "Immature Neurons"
)
assert_current_vz_purkinje_labels <- function(labels) {
  observed <- unique(as.character(labels))
  legacy <- intersect(observed, c("Patterning Purkinjes", "Early-born Purkinjes",
                                  "Late-born Purkinjes 1", "Late-born Purkinjes 2"))
  if (length(legacy)) {
    stop("Input uses pre-revision VZ Purkinje labels: ", paste(legacy, collapse = ", "),
         ". Regenerate the protected Stage-6 and Stage-7 objects before this analysis.")
  }
  if (!any(observed %in% vz_dotplot_group_identities[["Purkinje"]])) {
    stop("Input contains no current VZ Purkinje labels.")
  }
  invisible(TRUE)
}
active_vz_dotplot_markers <- function(identities, scope = c("all", "lineage", "other")) {
  scope <- match.arg(scope)
  panels <- switch(scope, all = vz_all_compact_markers,
                   lineage = vz_compact_lineage_markers, other = vz_other_markers)
  keep <- vapply(names(panels), function(group) {
    any(vz_dotplot_group_identities[[group]] %in% identities)
  }, logical(1))
  panels[keep]
}

validate_compact_marker_panel <- function(
    marker_sets, expected_labels, panel_name, min_markers, max_markers) {
  if (!identical(names(marker_sets), expected_labels)) {
    stop(panel_name, " labels must exactly match their configured cluster order.")
  }
  marker_counts <- lengths(marker_sets)
  if (any(marker_counts < min_markers | marker_counts > max_markers)) {
    stop(panel_name, " must provide ", min_markers, "-", max_markers, " marker(s) per cluster.")
  }
  markers <- unlist(marker_sets, use.names = FALSE)
  if (anyNA(markers) || any(!nzchar(markers)) || anyDuplicated(markers)) {
    stop(panel_name, " contains blank, missing, or duplicated marker genes.")
  }
  invisible(TRUE)
}
validate_compact_marker_panel(
  vz_compact_lineage_markers, c("VZ", "Purkinje", "GABA", "Glia", "OPCs"),
  "VZ compact lineage panel", 2L, 26L
)
validate_compact_marker_panel(
  vz_other_markers, c("RL VZ", "Granule", "UBC", "eCN", "Immature Neurons"), "VZ Other panel", 2L, 5L
)
validate_compact_marker_panel(
  vz_all_compact_markers, names(vz_dotplot_group_identities),
  "VZ all-subcluster compact panel", 2L, 26L
)
if (!setequal(c(vz_lineage_subclusters, vz_other_subclusters), vz_subcluster_order) ||
    !setequal(c(vz_dotplot_lineage_subclusters, vz_dotplot_other_subclusters), vz_subcluster_order)) {
  stop("VZ plotting partitions do not cover the approved VZ taxonomy.")
}
if (anyDuplicated(vz_subcluster_order)) {
  stop("VZ subcluster display order contains duplicated labels.")
}

# 2. Define the Master Palette
# You can use hex codes or R color names.
vz_palette <- c(
  # --- VZ progenitors: cool pinks; Purkinje cells: blues and purple ---
  "VZPs"                = "#FF00D4", # Cool neon pink, matching broad VZ
  "Cycling VZPs"        = "#B000A8", # Deeper purple-magenta
  "Cycling Progenitors" = "#FFFF00",
  "Immature Purkinjes"  = "#8B5CF6", # retains former cluster-4 color
  "Purkinjes 1" = "#C4B5FD", # former cluster 0
  "Purkinjes 2" = "#38BDF8", # former cluster 10
  "Purkinjes 3" = "#6366F1", # former cluster 15
  "Purkinjes 4" = "#2563EB", # reviewed cluster 22; blue Purkinje palette
  "Patterning Purkinjes" = "#C4B5FD", # legacy labels for prior objects
  "Early-born Purkinjes" = "#8B5CF6",
  "Late-born Purkinjes 1" = "#38BDF8",
  "Late-born Purkinjes 2" = "#6366F1",
  "Maturing Purkinjes"  = "#1E3A8A", # navy
  "Cycling Purkinjes"   = "#A855F7", # purple cell-cycle state
  "Immature Neurons"    = "#FF66B2",
  "Maturing PCs"        = "#1E90FF", # Vivid blue
  "Early-born PCs"      = "#CC66FF", # Existing purple retained
  "Late-born PCs"       = "#00BFFF", # Sky blue; swapped with proposed Golgi color
  "Patterning PCs"      = "#0047AB", # Deep blue
  
  # --- GABAergic lineage: turquoise through teal ---
  "GABA Progenitors"   = "#00FFD5",
  "GABA Progenitors 1" = "#00FFD5",
  "GABA Progenitors 2" = "#00AFA0",
  "GABA Interneurons"  = "#00AFA0",
  "Golgi Cells"        = "#A6D6F5",
  "MLIs"               = "#00FF7F",
  "iCN"                = "#005A70",
  
  # --- Glial Lineage (blue through violet gradient) ---
  "Glial Progenitors"  = "#7FBFFF",
  "RG Progenitors"     = "#A8DADC", # pastel aqua
  "Cycling Glia"       = "#B8C0FF", # pastel periwinkle
  "Astrocytes/Ependyma" = "#F6D6AD", # pastel peach
  "Radial Glia"        = "#A8DADC",
  "Cycling Radial Glia" = "#B8C0FF",
  "Bergmann Glia"      = "#CDB4DB",
  "Astroglia"          = "#F4C2C2",
  "Ependymal Cells"    = "#F6D6AD",
  
  # --- OPC, RL/granule, and off-lineage populations ---
  "Pre-OPCs"           = "#C99700", # Dark mustard within the OPC gradient
  "OPCs"               = "#FFD700", # Gold/Neon Yellow
  "RL VZ"              = "#FFB3D9", # Light pink; contrasts with raspberry RL SVZ
  "Immature UBCs"      = "#FFC48C", # Pastel peach; shared with RL palette
  "Mature UBCs"        = "#FF8C69",
  "Differentiating GCs" = "#32CD32", # Shared with the RL granule palette
  "Neuroblasts"         = "#FF66B2", # Working neuronal-state label; lineage unresolved
  "Cycling Cells" = "#FFFF00",
  "eCN"                = "#FF4500", # Orange Red (Moved from UBC)
  "Unresolved"         = "#808080", # Retained without a forced lineage
  "Immune"             = "#E066FF",
  "Microglia"          = "#E066FF"  # Legacy stored-label alias
)
vz_palette["NA"] <- alpha("gray20", 0.3)

vz_dotplot_strip_colors <- c(
  VZ = unname(cluster_colors["VZ"]), Neuroblasts = unname(vz_palette["Neuroblasts"]),
  Purkinje = unname(cluster_colors["Purkinje"]), GABA = unname(cluster_colors["GABA"]),
  Glia = unname(cluster_colors["Glia"]), OPCs = unname(cluster_colors["OPC"]),
  "RL VZ" = unname(vz_palette["RL VZ"]),
  Granule = unname(cluster_colors["Granule"]), eCN = unname(vz_palette["eCN"]),
  "Immature Neurons" = unname(vz_palette["Immature Neurons"])
)

missing_vz_colors <- setdiff(vz_subcluster_order, names(vz_palette))
if (length(missing_vz_colors)) {
  stop(
    "VZ subcluster labels lack palette colors: ",
    paste(missing_vz_colors, collapse = ", ")
  )
}

# 3. Define a background/null color for highlight plots
bg_color <- alpha("gray20", 0.3)

####RL subcluster label colors & order####
rl_subcluster_order <- c(
  "RL VZ", "RL SVZ", "RL SVZ 1", "RL SVZ 2", "Cycling RL SVZ Progenitors",
  "Immature UBCs", "Immature UBCs 1", "Immature UBCs 2",
  "Mature UBCs", "Mature UBCs 1", "Mature UBCs 2", "Mature UBCs 3",
  "Prolif GCPs", "Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs",
  "Maturing GCPs", "Differentiating GCs", "Migrating GCs", "Migrating GCs 1",
  "Migrating GCs 2", "Mature GCs", "Cycling Progenitors",
  "eCN", "Bergmann Glia", "Late-born Purkinjes 1", "Maturing Purkinjes",
  "GABA Progenitors", "Microglia", "Vascular", "Unresolved"
)

rl_palette <- c(
  # --- Rhombic lip: raspberry and pastel pinks ---
  "RL VZ"              = "#FFB3D9", # Matches the reviewed VZ RL VZ label
  "RL SVZ"             = "#E00065", # Raspberry pink; matches broad RL
  "RL SVZ 1"           = "#E00065",
  "RL SVZ 2"           = "#B00058",
  "Cycling RL SVZ Progenitors" = "#8F0050",
  
  # --- Granule lineage: yellow-green through emerald ---
  "Prolif GCPs"        = "#CCFF00",
  "Maturing GCPs"      = "#39FF14",
  "Differentiating GCs" = "#32CD32",
  "Migrating GCs"      = "#00CC99",
  "Mature GCs"         = "#008C46",
  
  "Immature UBCs"      = "#FFC48C", # Pastel peach
  "Mature UBCs"        = "#FF7F00", # Vivid orange
  "Immature UBCs 1"    = "#FFC48C",
  "Immature UBCs 2"    = "#FFDBB3",
  "Mature UBCs 1"      = "#FF7F00",
  "Mature UBCs 2"      = "#E66F00",
  "Mature UBCs 3"      = "#C95F00",
  
  #"RG Progenitors"     = "#7FBFFF", # Light Blue
  "Bergmann Glia" = "#8A2BE2", # Matches the active VZ Bergmann Glia label
  "Late-born Purkinjes 1" = "#38BDF8",
  "Maturing Purkinjes" = "#1E3A8A", # Matches the active VZ Maturing Purkinjes label

  # --- Reviewed off-lineage populations retained for provenance ---
  "eCN" = "#FF4500",
  "Prolif GCPs 1" = "#CCFF00",
  "Prolif GCPs 2" = "#A8D600",
  "Cycling GCPs" = "#86B000",
  "Migrating GCs 1" = "#00CC99",
  "Migrating GCs 2" = "#009E78",
  "Cycling Progenitors" = "#FFFF00",
  "GABA Progenitors" = "#00FFD5",
  "Immune" = "#E066FF",
  "Microglia" = "#E066FF", # Legacy stored-label alias
  "Vascular" = "#FF1A1A",
  "Unresolved" = "#808080"

)
rl_palette["NA"] <- alpha("gray20", 0.3)

missing_rl_colors <- setdiff(rl_subcluster_order, names(rl_palette))
if (length(missing_rl_colors)) {
  stop(
    "RL subcluster labels lack palette colors: ",
    paste(missing_rl_colors, collapse = ", ")
  )
}

rl_markers <- list(
  "RL" = c(
    "MKI67", "RSPO3", "OTX2"
  ),
  "UBC" = c(
    "EOMES", "CACNA2D1", "SEMA3A", "PTPRM", "TRPC3"
  ),
  "Granule" = c(
    "TOP2A", "ATOH1", "CXCR4", "SFRP1",
    "NHLH2", "CNTN2", "NTF3", "GABRA6"
  ),
  "Other" = c(
    "SLC1A3", "CALB1", "SLC17A6", "PAX2", "P2RY12", "CLDN5"
  )
)

rl_lineage_subclusters <- c(
  "RL VZ", "RL SVZ", "RL SVZ 1", "RL SVZ 2", "Cycling RL SVZ Progenitors",
  "Immature UBCs", "Immature UBCs 1", "Immature UBCs 2",
  "Mature UBCs", "Mature UBCs 1", "Mature UBCs 2", "Mature UBCs 3",
  "Prolif GCPs", "Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs",
  "Maturing GCPs", "Differentiating GCs", "Migrating GCs", "Migrating GCs 1",
  "Migrating GCs 2", "Mature GCs", "eCN"
)
rl_other_subclusters <- c(
  "Bergmann Glia", "Late-born Purkinjes 1", "Maturing Purkinjes",
  "Cycling Progenitors", "GABA Progenitors", "Microglia", "Vascular", "Unresolved"
)

rl_compact_lineage_markers <- list(
  # Focused marker sets nested under the four broad lineage headers used in
  # the merged and sample DotPlots. Granule markers prioritize state-specific
  # signal without redundantly filling the panel with broad neuronal genes.
  "RL" = c("CALCB", "SULF1", "TPBG", "HEY1", "TNC", "FREM1"),
  "UBC" = c(
    "EOMES", "CACNA2D1",             # immature / early UBC state
    "FAT2", "LGR4"                    # mature-UBC cluster-enriched markers
  ),
  "Granule" = c(
    "ATOH1", "MYCN",                  # Prolif GCPs
    "SFRP1", "NTF3",                  # differentiating / transitional GCs
    "CNTN2",                           # Migrating GCs
    "GABRA6"                           # Mature GCs
  ),
  # Keep the eCN panel restricted to its two informative production markers.
  # NEFL and TBR1 are deliberately omitted from this display panel.
  "eCN" = c("MEIS2", "SLC17A6")
)

rl_other_markers <- list(
  "Bergmann Glia" = c("SLC1A3", "SOX2", "BCAN"),
  "Late-born Purkinjes 1" = c("VSTM2L", "RPRM", "KCNC1"),
  "Maturing Purkinjes" = c("CALB1", "FOXP4", "DAB1"),
  "Cycling Progenitors" = c("TOP2A", "MKI67"),
  "GABA Progenitors" = c("PAX2", "GAD1", "GAD2"),
  "Microglia" = c("P2RY12", "SLCO2B1", "OLFML3"),
  "Vascular" = c("CLDN5", "PECAM1")
)

validate_compact_marker_panel(
  rl_compact_lineage_markers,
  c("RL", "UBC", "Granule", "eCN"),
  "RL compact lineage panel", 2L, 12L
)
validate_compact_marker_panel(
  rl_other_markers, setdiff(rl_other_subclusters, "Unresolved"),
  "RL Other panel", 2L, 3L
)
if (!setequal(c(rl_lineage_subclusters, rl_other_subclusters), rl_subcluster_order)) {
  stop("RL lineage and Other DotPlot groups do not cover the full RL taxonomy.")
}

# One production panel contract for merged and per-sample RL DotPlots. Keep
# raw review rl_markers unchanged so saved review signatures remain valid.
rl_production_marker_panel <- function(identities) {
  identities <- unique(as.character(identities))
  if (!length(identities) || anyNA(identities) || any(!nzchar(identities)) ||
      any(!identities %in% rl_subcluster_order)) {
    stop("RL production marker panel requires nonblank registered identities.")
  }
  lineage_marker_identities <- list(
    "RL" = c("RL VZ", "RL SVZ", "RL SVZ 1", "RL SVZ 2", "Cycling RL SVZ Progenitors"),
    "UBC" = c("Immature UBCs", "Immature UBCs 1", "Immature UBCs 2",
              "Mature UBCs", "Mature UBCs 1", "Mature UBCs 2", "Mature UBCs 3"),
    "Granule" = c(
      "Prolif GCPs", "Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs",
      "Maturing GCPs", "Differentiating GCs", "Migrating GCs", "Migrating GCs 1",
      "Migrating GCs 2", "Mature GCs"
    ),
    "eCN" = "eCN"
  )
  active_lineage_panels <- vapply(
    lineage_marker_identities,
    function(required_identities) any(required_identities %in% identities),
    logical(1)
  )
  rl_compact_lineage_markers[active_lineage_panels]
}

# The full RL report DotPlot shows every observed approved subcluster. Broad
# lineage headers remain compact, while non-lineage populations share the
# single Other header so the report remains readable.
rl_merged_marker_panel <- function(identities) {
  lineage_panels <- rl_production_marker_panel(identities)
  active_other <- intersect(names(rl_other_markers), identities)
  if (!length(active_other)) return(lineage_panels)
  c(
    lineage_panels,
    list(Other = unname(unlist(rl_other_markers[active_other], use.names = FALSE)))
  )
}

# Residual-only identities that are not present in the reviewed VZ or RL maps.
# Keep them in the shared lookup so downstream combined plots cannot silently
# convert an approved residual label to NA.
residual_palette <- c(
  "Pericytes" = "#8B4513"
)

# Merge all palettes into one master lookup for the combined column
# using 'c()' on named vectors merges them
subcluster_palette <- c(vz_palette, rl_palette, residual_palette, cluster_colors)

# Remove any duplicate names (e.g., if "Purkinje" is in both) 
# to keep the vector clean
subcluster_palette <- subcluster_palette[!duplicated(names(subcluster_palette))]

master_subcluster_order <- c(
  "VZPs", "Cycling VZPs", "Cycling Progenitors", "Immature Neurons", "Neuroblasts",
  "Immature Purkinjes", "Purkinjes 1", "Purkinjes 2", "Purkinjes 3", "Purkinjes 4",
  "Maturing Purkinjes", "Patterning Purkinjes", "Early-born Purkinjes",
  "Late-born Purkinjes 1", "Late-born Purkinjes 2",
  "Cycling Purkinjes",
  "Maturing PCs", "Early-born PCs", "Late-born PCs", "Patterning PCs",
  "GABA Progenitors", "GABA Progenitors 1", "GABA Progenitors 2", "MLIs",
  "Golgi Cells", "GABA Interneurons", "iCN",
  "Glial Progenitors", "RG Progenitors", "Cycling Glia", "BG Progenitors", "Astrocytes/Ependyma",
  "Radial Glia", "Cycling Radial Glia", "Bergmann Glia", "Astroglia", "Ependymal Cells",
  "Pre-OPCs", "OPCs",
  "RL VZ", "RL SVZ", "RL SVZ 1", "RL SVZ 2", "Cycling RL SVZ Progenitors",
  "Immature UBCs", "Immature UBCs 1", "Immature UBCs 2",
  "Mature UBCs", "Mature UBCs 1", "Mature UBCs 2", "Mature UBCs 3", "eCN",
  "Prolif GCPs", "Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs", "Maturing GCPs",
  "Differentiating GCs", "Migrating GCs", "Migrating GCs 1", "Migrating GCs 2", "Mature GCs",
  "Cycling Cells", "Pericytes", "Meninges", "Microglia", "Vascular",
  "Immune", "Unresolved", "Unknown"
)
