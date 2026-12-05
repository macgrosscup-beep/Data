# Estimate leaf area for every scan in this repo.
#
# Scans are organized as <site>/<plot>/<species>/<species>_<replicate>.jpeg
# and were scanned at 600 dpi. Uses the same ImageJ / LeafArea::run.ij
# pipeline as leaf_area_demo (R/leaf_area_app.R).
#
# Run from the project root:  source("R/run_leaf_area.R")

source("R/leaf_area_app.R")
source("R/check_imagej_setup.R")

#------------------------------
# Settings
#------------------------------

site_dirs <- c(
  cbp = "Cockroach_Bay_Preserve",
  eps = "Emerson Point Preserve",
  fds = "Fort_De_Soto"
)

scan_dpi <- 600
output_dir <- "output"
output_csv <- file.path(output_dir, "leaf_area_estimates.csv")

# Binary leaf/non-leaf masks (intermediate products), mirroring the scan folders.
# PNG rather than PFTC's tiff: lossless for a binary mask, ~100x smaller at 600 dpi.
mask_dir <- file.path(output_dir, "masks")
mask_format <- "png"

if (!dir.exists(output_dir)) dir.create(output_dir)

#------------------------------
# Check ImageJ
#------------------------------

imagej_check <- check_imagej_setup(test_scan = NULL, dpi = scan_dpi)
message(imagej_check$message)
imagej_path <- if (isTRUE(imagej_check$ok)) imagej_check$imagej_path else NULL
use_fallback <- !isTRUE(imagej_check$ok)

#------------------------------
# Estimate area, one site at a time
#------------------------------

results <- lapply(names(site_dirs), function(site_code) {
  message("Processing site: ", site_dirs[[site_code]])

  # Per-site csv is written as each site finishes.
  res <- batch_estimate_leaf_area(
    input_dir = site_dirs[[site_code]],
    output_csv = file.path(output_dir, paste0("leaf_area_", site_code, ".csv")),
    dpi = scan_dpi,
    imagej_path = imagej_path,
    mask_dir = file.path(mask_dir, site_dirs[[site_code]]),
    mask.format = mask_format,
    allow_fallback = use_fallback
  )

  res$site_code <- site_code
  res
})

results <- do.call(rbind, results)

#------------------------------
# Pull site / plot / species / replicate out of the file path
#------------------------------

project_root <- normalizePath(".", winslash = "/")
results$scan_path <- sub(paste0("^", project_root, "/"), "", results$scan_path)
results$mask_path <- sub(paste0("^", project_root, "/"), "", results$mask_path)

path_parts <- strsplit(results$scan_path, "/", fixed = TRUE)

results$site <- vapply(path_parts, `[`, character(1), 1)
results$plot <- as.integer(gsub("\\D", "", vapply(path_parts, `[`, character(1), 2)))
results$species_folder <- vapply(path_parts, `[`, character(1), 3)
results$replicate <- as.integer(sub(".*_([0-9]+)\\.[A-Za-z]+$", "\\1", results$scan_name))

results <- results[, c("site_code", "site", "plot", "species_folder", "replicate",
                       "scan_name", "scan_path", "mask_path", "dpi_used", "n_parts",
                       "area_cm2", "method", "status", "error")]

results <- results[order(results$site_code, results$plot,
                         results$species_folder, results$replicate), ]

write.csv(results, file = output_csv, row.names = FALSE)
message("Wrote: ", output_csv)
