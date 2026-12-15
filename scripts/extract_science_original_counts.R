#!/usr/bin/env Rscript
# Persist the validated original Science cerebellum cohort as raw count bytes.
# Cheaha: 6-8 hours based on the completed original reference extraction.
args <- commandArgs(trailingOnly = TRUE)
out_opt <- grep("^--out=.+$", args, value = TRUE)
if (length(out_opt) != 1L || anyDuplicated(args) || any(!args %in% c(out_opt, "--dry-run"))) {
  stop("Usage: extract_science_original_counts.R --out=NEW_DIRECTORY [--dry-run]")
}
here::i_am("scripts/extract_science_original_counts.R")
source(here::here("scripts", "R", "config.R"))
source(here::here("scripts", "R", "science_original_reference.R"))
config <- load_pipeline_config()
input <- file.path(config$inputs$published_data_root, "ScienceBraunFC", "Science_HumanFetalBrainPool.h5")
out <- here::here(sub("^--out=", "", out_opt))
ready <- compact_dry_run("Science count extract (paths and dependencies only)", input, out,
                         checks = c(h5dump_available = nzchar(Sys.which("h5dump")),
                                    jsonlite_available = requireNamespace("jsonlite", quietly = TRUE),
                                    new_extract = !file.exists(out)))
if (!ready) quit(save = "no", status = 1L)
if ("--dry-run" %in% args) quit(save = "no")
plan <- plan_science_original(input, block_rows = 512L)
write_science_extract(plan, out)
message("Published validated Science count extract: ", out)
