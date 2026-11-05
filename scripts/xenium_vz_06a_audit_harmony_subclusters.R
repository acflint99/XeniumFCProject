#!/usr/bin/env Rscript
# Read-only fine-label audit of pre-PCA versus post-Harmony neighborhoods.
rm(list = ls())
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "xenium_harmony_audit.R"))

config <- load_pipeline_config()
args <- commandArgs(trailingOnly = TRUE)
valid <- c("--dry-run", "--overwrite")
if (any(!args %in% valid)) {
  stop("Usage: Rscript scripts/xenium_vz_06a_audit_harmony_subclusters.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")

input <- here(
  config$project$outputs_dir, "xenium", "vz", "06_subclusters", "rds",
  "Xenium_VZ_subclusters.rds"
)
out <- here(
  config$project$outputs_dir, "xenium", "vz", "06_subclusters", "tables",
  "harmony_subcluster_audit"
)
outputs <- file.path(out, c(
  "Xenium_VZ_Subcluster_Harmony_Audit_Summary.csv",
  "Xenium_VZ_Subcluster_Harmony_Audit_Paired_Metrics.csv",
  "Xenium_VZ_Subcluster_Harmony_Audit_Provenance.csv"
))
if (dry_run) {
  compact_dry_run("VZ subcluster pre-/post-Harmony audit", inputs = input, outputs = outputs)
  quit(save = "no", status = if (file.exists(input)) 0L else 1L)
}

suppressPackageStartupMessages(library(Seurat))
run_harmony_subcluster_audit(
  region = "VZ",
  input_path = input,
  output_dir = out,
  subcluster_column = "VZ_subcluster",
  overwrite = overwrite,
  seed = config$runtime$random_seed
)
