# Leaf area estimation from flatbed scans (PFTC-style).
#
# This script intentionally mirrors the updated PFTC6/PFTC7 pattern:
# process one file at a time with LeafArea::run.ij in a temp folder,
# then summarize all detected components to one area value per scan.

#------------------------------
# Utility helpers
#------------------------------

# Parse a density string like "300x300" and return one numeric DPI value.
# For PNG, ImageMagick often reports density in pixels per cm, so convert to DPI.
parse_density_dpi <- function(density_string, image_format = NA_character_) {
  if (is.null(density_string) || is.na(density_string) || density_string == "") {
    return(NA_real_)
  }

  numbers <- regmatches(density_string, gregexpr("[0-9]+\\.?[0-9]*", density_string))[[1]]
  if (length(numbers) == 0) {
    return(NA_real_)
  }

  vals <- suppressWarnings(as.numeric(numbers))
  vals <- vals[is.finite(vals) & vals > 0]
  if (length(vals) == 0) {
    return(NA_real_)
  }

  out <- vals[1]

  # PNG frequently stores pHYs as pixels/cm. Convert to DPI when values look like ppcm.
  if (!is.na(image_format) && toupper(image_format) == "PNG" && out <= 150) {
    out <- out * 2.54
  }

  out
}

infer_dpi <- function(image_path) {
  if (!requireNamespace("magick", quietly = TRUE)) {
    return(NA_real_)
  }

  info <- magick::image_info(magick::image_read(image_path))
  parse_density_dpi(info$density[1], image_format = info$format[1])
}

auto_detect_imagej_path <- function() {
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

run_ij_no_pause <- function(path.imagej,
                            set.directory,
                            set.memory = 4,
                            distance.pixel,
                            known.distance,
                            trim.pixel,
                            trim.pixel.right,
                            low.size,
                            upper.size = "Infinity",
                            low.circ = 0,
                            upper.circ = 1,
                            prefix = "\\.|-",
                            log = TRUE,
                            save.image = FALSE,
                            mask.format = c("tiff", "png")) {
  mask.format <- match.arg(mask.format)
  mask.ext <- if (mask.format == "png") ".png" else ".tif"
  if (!requireNamespace("LeafArea", quietly = TRUE)) {
    stop("Package 'LeafArea' is required.")
  }

  image_files <- list.files(
    set.directory,
    recursive = TRUE,
    full.names = TRUE,
    pattern = ".jpeg$|.jpg$|.tif$|.tiff$",
    ignore.case = TRUE
  )

  if (length(image_files) == 0) {
    return("No images in the directory")
  }

  path.imagej <- normalizePath(path.imagej, winslash = "/", mustWork = TRUE)
  java_exe <- normalizePath(file.path(path.imagej, "jre", "bin", "java.exe"), winslash = "/", mustWork = TRUE)
  ij_jar <- normalizePath(file.path(path.imagej, "ij.jar"), winslash = "/", mustWork = TRUE)

  out_dir <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
  set.directory <- normalizePath(set.directory, winslash = "/", mustWork = TRUE)
  if (!grepl("/$", set.directory)) {
    set.directory <- paste0(set.directory, "/")
  }

  circ.arg <- paste(low.circ, upper.circ, sep = "-")
  size.arg <- paste(low.size, upper.size, sep = "-")

  macro <- paste0(
    "dir = getArgument;\n",
    "dir2 = \"", out_dir, "/\";\n",
    "list = getFileList(dir);\n",
    "for (i=0; i<list.length; i++) {\n",
    "open(dir + list[i]);\n",
    "run(\"Set Scale...\",\"distance=", distance.pixel, " known=", known.distance, " pixel=1 unit=cm global\");\n",
    "width = getWidth() - ", trim.pixel, ";\n",
    "height = getHeight() - ", trim.pixel, ";\n",
    "run(\"Canvas Size...\", \"width=\" + width + \" height=\" + height + \" position=Bottom-Center\");\n",
    "width2 = getWidth() - ", trim.pixel.right, ";\n",
    "run(\"Canvas Size...\", \"width=\" + width2 + \" height=\" + getHeight() + \" position=Bottom-Center\");\n",
    "run(\"8-bit\");\n",
    "run(\"Threshold...\");\n",
    "setAutoThreshold(\"Minimum\");\n",
    "run(\"Analyze Particles...\", \"size=", size.arg, " circularity=", circ.arg, " show=Masks display clear record\");\n",
    "saveAs(\"Measurements\", dir2+list[i]+\".txt\");\n",
    if (save.image) paste0("saveAs(\"", mask.format, "\", dir+list[i]+\"_mask", mask.ext, "\");\n") else "",
    "}\n"
  )

  macro_file <- paste0(tempfile("macro"), ".txt")
  writeLines(macro, con = macro_file, useBytes = TRUE)

  java_out <- system2(
    command = java_exe,
    args = c(
      paste0("-Xmx", set.memory, "g"),
      "-jar",
      ij_jar,
      "-batch",
      macro_file,
      set.directory
    ),
    wait = TRUE,
    stdout = TRUE,
    stderr = TRUE
  )

  status <- attr(java_out, "status")
  if (is.null(status)) {
    status <- 0L
  }

  if (!identical(status, 0L)) {
    msg <- paste(java_out, collapse = "\n")
    stop("ImageJ Java process returned non-zero exit code: ", status, if (nzchar(msg)) paste0("\n", msg) else "")
  }

  res <- LeafArea:::resmerge.ij(path = paste0(out_dir, "/"), prefix = prefix)
  if (isTRUE(log)) {
    res2 <- LeafArea:::readtext.ij(path = paste0(out_dir, "/"))
  }

  unlink(list.files(out_dir, full.names = TRUE, pattern = "\\.txt$"), force = TRUE)

  if (isTRUE(log)) {
    return(list(summary = res, each.image = res2))
  }
  res
}

otsu_threshold <- function(gray_values_0_255) {
  x <- gray_values_0_255
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(127)
  }

  x <- pmin(255, pmax(0, as.integer(round(x))))
  h <- tabulate(x + 1L, nbins = 256)
  prob <- h / sum(h)

  omega <- cumsum(prob)
  mu <- cumsum(prob * (0:255))
  mu_t <- mu[256]

  sigma_b2 <- (mu_t * omega - mu)^2 / pmax(omega * (1 - omega), .Machine$double.eps)
  which.max(sigma_b2) - 1L
}

estimate_leaf_area_one_fallback <- function(image_path, dpi_used) {
  if (!requireNamespace("magick", quietly = TRUE)) {
    stop("Fallback requires package 'magick'.")
  }

  gray <- magick::image_convert(magick::image_read(image_path), colorspace = "gray")
  gray_arr <- magick::image_data(gray, channels = "gray")

  gray_matrix <- matrix(
    as.integer(gray_arr),
    nrow = dim(gray_arr)[2],
    ncol = dim(gray_arr)[3],
    byrow = FALSE
  )

  thr <- otsu_threshold(as.vector(gray_matrix))

  nr <- nrow(gray_matrix)
  nc <- ncol(gray_matrix)
  bw <- min(10L, max(1L, floor(min(nr, nc) / 20)))
  border_vals <- c(
    as.vector(gray_matrix[1:bw, , drop = FALSE]),
    as.vector(gray_matrix[(nr - bw + 1):nr, , drop = FALSE]),
    as.vector(gray_matrix[, 1:bw, drop = FALSE]),
    as.vector(gray_matrix[, (nc - bw + 1):nc, drop = FALSE])
  )
  bg_med <- stats::median(border_vals, na.rm = TRUE)

  leaf_mask <- if (is.finite(bg_med) && bg_med >= thr) gray_matrix <= thr else gray_matrix >= thr
  leaf_pixels <- sum(leaf_mask, na.rm = TRUE)
  area_cm2 <- leaf_pixels * (2.54 / dpi_used)^2

  data.frame(
    scan_name = basename(image_path),
    scan_path = normalizePath(image_path, winslash = "/", mustWork = FALSE),
    dpi_used = dpi_used,
    n_parts = NA_real_,
    area_cm2 = area_cm2,
    method = "fallback_magick",
    mask_path = NA_character_,
    stringsAsFactors = FALSE
  )
}

distance_pixel_from_dpi <- function(dpi, known_distance_cm = 2) {
  # run.ij expects pixel distance that corresponds to known_distance_cm.
  dpi / 2.54 * known_distance_cm
}

estimate_leaf_area_one <- function(image_path,
                                   dpi = NULL,
                                   imagej_path = NULL,
                                   known_distance_cm = 2,
                                   low.size = 0.005,
                                   trim.pixel = 60,
                                   trim.pixel2 = 150,
                                   save.image = FALSE,
                                   mask_dir = NULL,
                                   mask.format = c("tiff", "png"),
                                   allow_fallback = TRUE) {
  mask.format <- match.arg(mask.format)

  # PFTC-style: keep the binary leaf/non-leaf mask as an intermediate product.
  if (!is.null(mask_dir)) {
    save.image <- TRUE
    dir.create(mask_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!requireNamespace("LeafArea", quietly = TRUE)) {
    stop("Package 'LeafArea' is required. Install with remotes::install_github('richardjtelford/LeafArea').")
  }

  if (is.null(imagej_path) || !nzchar(imagej_path)) {
    auto <- auto_detect_imagej_path()
    if (!is.na(auto)) {
      imagej_path <- auto
    }
  }

  dpi_used <- if (!is.null(dpi) && is.finite(dpi) && dpi > 0) dpi else infer_dpi(image_path)

  if (!is.finite(dpi_used) || dpi_used <= 0) {
    stop("DPI was not supplied and could not be inferred from image metadata.")
  }

  distance.pixel <- distance_pixel_from_dpi(dpi = dpi_used, known_distance_cm = known_distance_cm)

  tmp_dir <- file.path(tempdir(), "leaf_area_demo_tmp")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  # Keep PFTC behavior: run one scan in a temporary directory.
  copied <- file.copy(image_path, tmp_dir, overwrite = TRUE)
  if (!copied) {
    stop("Could not copy file into temp directory.")
  }

  area <- try(
    run_ij_no_pause(
      path.imagej = imagej_path,
      set.directory = tmp_dir,
      set.memory = 4,
      distance.pixel = distance.pixel,
      known.distance = known_distance_cm,
      trim.pixel = trim.pixel,
      trim.pixel.right = trim.pixel2,
      low.size = low.size,
      log = TRUE,
      save.image = save.image,
      mask.format = mask.format
    ),
    silent = TRUE
  )

  # Copy the mask out of the temp dir before it is cleaned.
  mask_path <- NA_character_
  if (!is.null(mask_dir) && !inherits(area, "try-error")) {
    mask_tmp <- list.files(tmp_dir, pattern = "_mask\\.(tif|png)$", full.names = TRUE)
    if (length(mask_tmp) == 1) {
      mask_path <- file.path(
        mask_dir,
        paste0(tools::file_path_sans_ext(basename(image_path)), "_mask.", tools::file_ext(mask_tmp))
      )
      file.copy(mask_tmp, mask_path, overwrite = TRUE)
      mask_path <- normalizePath(mask_path, winslash = "/", mustWork = FALSE)
    }
  }

  # Ensure temp dir is cleaned even if run.ij errors.
  unlink(list.files(tmp_dir, full.names = TRUE), recursive = TRUE, force = TRUE)

  if (inherits(area, "try-error")) {
    if (isTRUE(allow_fallback)) {
      warning("run.ij failed; using fallback segmentation for ", basename(image_path))
      return(estimate_leaf_area_one_fallback(image_path = image_path, dpi_used = dpi_used))
    }
    stop(as.character(area))
  }

  # PFTC code uses unlist(area[[2]]) for per-object areas.
  parts <- try(unlist(area[[2]]), silent = TRUE)
  if (inherits(parts, "try-error") || is.null(parts)) {
    if (isTRUE(allow_fallback)) {
      warning("run.ij returned unexpected output; using fallback for ", basename(image_path))
      return(estimate_leaf_area_one_fallback(image_path = image_path, dpi_used = dpi_used))
    }
    stop("run.ij returned unexpected output structure.")
  }
  area_cm2 <- sum(as.numeric(parts), na.rm = TRUE)
  n_parts <- length(parts)

  data.frame(
    scan_name = basename(image_path),
    scan_path = normalizePath(image_path, winslash = "/", mustWork = FALSE),
    dpi_used = dpi_used,
    n_parts = n_parts,
    area_cm2 = area_cm2,
    method = "pftc_runij",
    mask_path = mask_path,
    stringsAsFactors = FALSE
  )
}

#------------------------------
# Main user function
#------------------------------

#' Batch estimate leaf area from scan images.
#'
#' @param input_dir Folder with scan files.
#' @param output_csv Output csv path.
#' @param dpi Numeric DPI. If NULL, tries to infer from each scan.
#' @param imagej_path Optional path to ImageJ/Fiji folder for run.ij.
#' @param known_distance_cm Physical distance used to calibrate run.ij.
#' @param low.size run.ij parameter; lower object-size cutoff.
#' @param trim.pixel run.ij parameter; left trim to remove scan artifacts.
#' @param trim.pixel2 run.ij parameter; right trim to remove artifacts.
#' @param mask_dir Optional folder for binary leaf masks; subfolders of input_dir are mirrored.
#' @param mask.format Mask file format: "tiff" (PFTC default) or "png" (much smaller).
#' @param allow_fallback If TRUE, fallback to a local thresholding method when ImageJ is unavailable.
#' @param recursive Search subfolders recursively.
#' @return Data frame with one row per scan.
batch_estimate_leaf_area <- function(input_dir,
                                     output_csv = "leaf_area_estimates.csv",
                                     dpi = NULL,
                                     imagej_path = NULL,
                                     known_distance_cm = 2,
                                     low.size = 0.005,
                                     trim.pixel = 60,
                                     trim.pixel2 = 150,
                                     mask_dir = NULL,
                                     mask.format = c("tiff", "png"),
                                     allow_fallback = TRUE,
                                     recursive = TRUE) {
  mask.format <- match.arg(mask.format)
  input_dir <- sub("[/\\\\]+$", "", input_dir)
  if (!dir.exists(input_dir)) {
    stop("input_dir does not exist: ", input_dir)
  }

  pattern <- "\\.(png|jpg|jpeg|tif|tiff)$"
  files <- list.files(
    path = input_dir,
    pattern = pattern,
    full.names = TRUE,
    recursive = recursive,
    ignore.case = TRUE
  )

  if (length(files) == 0) {
    stop("No image files found in input_dir.")
  }

  out <- lapply(files, function(f) {
    message("  ", f)

    # Mirror input_dir's subfolders under mask_dir.
    f_mask_dir <- NULL
    if (!is.null(mask_dir)) {
      rel_dir <- dirname(substring(f, nchar(input_dir) + 2))
      f_mask_dir <- if (rel_dir == ".") mask_dir else file.path(mask_dir, rel_dir)
    }

    tryCatch(
      {
        res <- estimate_leaf_area_one(
          image_path = f,
          dpi = dpi,
          imagej_path = imagej_path,
          known_distance_cm = known_distance_cm,
          low.size = low.size,
          trim.pixel = trim.pixel,
          trim.pixel2 = trim.pixel2,
          mask_dir = f_mask_dir,
          mask.format = mask.format,
          allow_fallback = allow_fallback
        )
        res$status <- "ok"
        res$error <- NA_character_
        res
      },
      error = function(e) {
        data.frame(
          scan_name = basename(f),
          scan_path = normalizePath(f, winslash = "/", mustWork = FALSE),
          dpi_used = if (is.null(dpi)) NA_real_ else dpi,
          n_parts = NA_real_,
          area_cm2 = NA_real_,
          method = NA_character_,
          mask_path = NA_character_,
          status = "error",
          error = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
  })

  out_df <- do.call(rbind, out)

  # Keep output simple and portable.
  utils::write.csv(out_df, file = output_csv, row.names = FALSE)
  message("Wrote: ", output_csv)

  out_df
}
