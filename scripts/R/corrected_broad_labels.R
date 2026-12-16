# Approved fine-to-broad mapping for the combined VZ/RL/residual cohort. The
# original consensus_label is retained separately for provenance. Immature
# Neurons retain that original broad label when it is supplied cell-by-cell.
corrected_broad_from_subcluster <- c(
  "VZPs" = "VZ", "Cycling VZPs" = "VZ",
  "Maturing PCs" = "Purkinje", "Early-born PCs" = "Purkinje",
  "Late-born PCs" = "Purkinje", "Patterning PCs" = "Purkinje",
  "Early-born Purkinjes" = "Purkinje", "Immature Purkinjes" = "Purkinje",
  "Purkinjes 1" = "Purkinje", "Purkinjes 2" = "Purkinje",
  "Purkinjes 3" = "Purkinje", "Purkinjes 4" = "Purkinje",
  "Late-born Purkinjes 1" = "Purkinje", "Late-born Purkinjes 2" = "Purkinje",
  "Maturing Purkinjes" = "Purkinje", "Patterning Purkinjes" = "Purkinje",
  "Cycling Purkinjes" = "Purkinje", "Immature Neurons" = "Unknown",
  "GABA Progenitors" = "GABA", "GABA Interneurons" = "GABA",
  "GABA Progenitors 1" = "GABA", "GABA Progenitors 2" = "GABA",
  "Golgi Cells" = "GABA", "MLIs" = "GABA", "iCN" = "GABA",
  "Glial Progenitors" = "Glia", "RG Progenitors" = "Glia", "Cycling Glia" = "Glia",
  "Radial Glia" = "Glia", "Cycling Radial Glia" = "Glia",
  "Bergmann Glia" = "Glia", "Astroglia" = "Glia", "Ependymal Cells" = "Glia",
  "Bergmann Glia" = "Glia", "BG Progenitors" = "Glia",
  "Astrocytes/Ependyma" = "Glia",
  "Pre-OPCs" = "OPC", "OPCs" = "OPC",
  "RL VZ" = "RL", "RL SVZ" = "RL", "RL SVZ 1" = "RL", "RL SVZ 2" = "RL",
  "Cycling RL SVZ Progenitors" = "RL",
  "Immature UBCs" = "UBC", "Immature UBCs 1" = "UBC", "Immature UBCs 2" = "UBC",
  "Mature UBCs" = "UBC", "Mature UBCs 1" = "UBC", "Mature UBCs 2" = "UBC", "Mature UBCs 3" = "UBC",
  "eCN" = "eCN",
  "Prolif GCPs" = "Granule", "Prolif GCPs 1" = "Granule", "Prolif GCPs 2" = "Granule",
  "Cycling GCPs" = "Granule", "Maturing GCPs" = "Granule",
  "Differentiating GCs" = "Granule", "Migrating GCs" = "Granule",
  "Migrating GCs 1" = "Granule", "Migrating GCs 2" = "Granule",
  "Mature GCs" = "Granule",
  "Cycling Cells" = "Cycling Cells", "Cycling Progenitors" = "Cycling Cells",
  "Pericytes" = "Vascular", "Microglia" = "Immune",
  "Meninges" = "Meninges", "Vascular" = "Vascular",
  "Immune" = "Immune", "Unresolved" = "Unresolved",
  "RL" = "RL", "UBC" = "UBC", "Granule" = "Granule",
  "VZ" = "VZ", "Purkinje" = "Purkinje", "GABA" = "GABA",
  "Glia" = "Glia", "OPC" = "OPC", "Unknown" = "Unknown"
)

map_corrected_broad_labels <- function(subclusters, consensus_labels = NULL) {
  labels <- as.character(subclusters)
  if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
    stop("Combined subcluster labels contain missing or blank values.")
  }
  if (!is.null(consensus_labels)) {
    consensus_labels <- as.character(consensus_labels)
    if (length(consensus_labels) != length(labels) ||
        anyNA(consensus_labels) || any(!nzchar(trimws(consensus_labels)))) {
      stop("Original consensus labels must be nonblank and align one-to-one with subclusters.")
    }
    consensus_labels[grepl("^Unknown-[0-9]{2,}$", consensus_labels)] <- "Unknown"
  }
  unknown_numbered <- grepl("^Unknown-[0-9]{2,}$", labels)
  lookup <- labels
  lookup[unknown_numbered] <- "Unknown"
  missing <- setdiff(unique(lookup), names(corrected_broad_from_subcluster))
  if (length(missing)) {
    stop("No approved corrected broad label for: ", paste(missing, collapse = ", "))
  }
  corrected <- unname(corrected_broad_from_subcluster[lookup])
  immature_neurons <- lookup == "Immature Neurons"
  if (!is.null(consensus_labels) && any(immature_neurons)) {
    corrected[immature_neurons] <- consensus_labels[immature_neurons]
  }
  corrected
}
