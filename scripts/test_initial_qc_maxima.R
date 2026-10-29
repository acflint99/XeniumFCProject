# Lightweight fixed-boundary checks: <10 seconds, no analysis RDS files loaded.
arg <- grep("^--file=", commandArgs(), value = TRUE)[1]
scripts <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE)))
source(file.path(scripts, "R", "config.R"))
source(file.path(scripts, "R", "atlas_qc.R"))
settings <- yaml::read_yaml(file.path(scripts, "config", "config.yml"))$qc
maxima <- qc_expression_maxima(settings)
stopifnot(identical(unname(maxima), c(2000L, 1000L)))
for (bad in list(NULL, NA_real_, Inf, -1, 0, 2000.5, "2000", c(1000, 2000))) {
  s <- settings; s$max_transcripts <- bad
  stopifnot(inherits(tryCatch(qc_expression_maxima(s), error = identity), "error"))
}
meta <- data.frame(nCount_Xenium = c(2000, 2001, 1800, 1800, 1800, 19, 1800),
  nFeature_Xenium = c(1000, 900, 1000, 1001, 900, 10, 900),
  cell_area = c(50, 50, 50, 50, 150, 50, 50),
  percent_control = c(0, 0, 0, 0, 0, 0, 6))
thresholds <- c(as.list(maxima), list(nCount_lower = 20, nFeature_lower = 10,
  area_lower = 15, area_upper = 130, max_control_percent = 5))
flags <- atlas_qc_flags(meta, thresholds)
stopifnot(identical(which(rowSums(flags) == 0), c(1L, 3L)),
  flags$high_counts[2], flags$high_features[4], flags$high_area[5], flags$low_counts[6], flags$high_controls[7])
cat("Initial QC fixed-maxima checks passed; exact bounds inclusive, other filters preserved.\n")
