# Contracts for targeted Xenium-to-single-cell fine-label refinement.  These
# deliberately retain only labels that are biologically plausible within each
# parent branch; they do not alter existing regional results.

sc_xenium_lineage_contract <- function(lineage) {
  lineage <- toupper(lineage)
  contracts <- list(
    VZ_PURKINJE = list(
      region = "VZ", query_broad_labels = c("Purkinje"),
      reference_label_column = "VZ_subcluster",
      reference_labels = c("Immature Purkinjes", "Purkinjes 1", "Purkinjes 2",
                           "Purkinjes 3", "Purkinjes 4", "Cycling Purkinjes", "Immature Neurons",
                           "Patterning Purkinjes", "Early-born Purkinjes",
                           "Late-born Purkinjes 1", "Late-born Purkinjes 2",
                           "Maturing Purkinjes")
    ),
    VZ_GLIA_PROGENITOR = list(
      region = "VZ", query_broad_labels = c("VZ", "Glia", "OPC"),
      reference_label_column = "VZ_subcluster",
      reference_labels = c("Astroglia", "Bergmann Glia", "Cycling Progenitors",
                           "Cycling Radial Glia", "Cycling VZPs", "Ependymal Cells",
                           "OPCs", "Pre-OPCs", "Radial Glia", "RL VZ", "VZPs")
    ),
    VZ_GABA = list(
      region = "VZ", query_broad_labels = c("GABA"),
      reference_label_column = "VZ_subcluster",
      reference_labels = c("GABA Progenitors", "GABA Progenitors 1", "GABA Progenitors 2", "Golgi Cells", "iCN",
                           "Immature Neurons", "MLIs")
    ),
    RL_GC_RL = list(
      region = "RL", query_broad_labels = c("RL", "Granule", "eCN"),
      reference_label_column = "RL_subcluster",
      reference_labels = c("Differentiating GCs", "eCN", "Mature GCs",
                           "Migrating GCs", "Prolif GCPs", "RL SVZ", "RL VZ")
    ),
    RL_UBC = list(
      region = "RL", query_broad_labels = c("UBC"),
      reference_label_column = "RL_subcluster",
      reference_labels = c("Immature UBCs", "Mature UBCs")
    )
  )
  if (!lineage %in% names(contracts)) {
    stop("Unknown lineage: ", lineage, ". Valid values: ",
         paste(names(contracts), collapse = ", "))
  }
  c(list(lineage = lineage), contracts[[lineage]])
}

sc_xenium_lineage_names <- function() {
  c("VZ_PURKINJE", "VZ_GLIA_PROGENITOR", "VZ_GABA", "RL_GC_RL", "RL_UBC")
}
