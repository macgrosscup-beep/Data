# Helpers to detect and validate ImageJ for strict LeafArea::run.ij usage.

source("R/leaf_area_app.R")

find_imagej_path <- function() {
  candidates <- c(
    file.path(Sys.getenv("USERPROFILE"), "Desktop", "ImageJ", "ImageJ"),
    file.path(Sys.getenv("USERPROFILE"), "Desktop", "ImageJ"),
    "C:/Program Files/ImageJ",
    "C:/Program Files/Fiji.app"
  )

  for (p in candidates) {
    if (dir.exists(p) && file.exists(file.path(p, "ij.jar"))) {
      return(normalizePath(p, winslash = "/", mustWork = TRUE))
    }
  }

  NA_character_
}

check_imagej_setup <- function(test_scan = NULL, dpi = 300) {
  path <- find_imagej_path()
  if (is.na(path)) {
    return(list(ok = FALSE, imagej_path = NA_character_, message = "ImageJ path not found."))
  }

  if (is.null(test_scan) || !file.exists(test_scan)) {
    return(list(ok = TRUE, imagej_path = path, message = "ImageJ path found. Skipped run.ij test scan."))
  }

  res <- try(
    estimate_leaf_area_one(
      image_path = test_scan,
      dpi = dpi,
      imagej_path = path,
      allow_fallback = FALSE
    ),
    silent = TRUE
  )

  if (inherits(res, "try-error")) {
    return(list(
      ok = FALSE,
      imagej_path = path,
      message = paste("ImageJ path found but run.ij test failed:", as.character(res))
    ))
  }

  list(
    ok = TRUE,
    imagej_path = path,
    message = "ImageJ path found and run.ij test succeeded.",
    test_result = res
  )
}
