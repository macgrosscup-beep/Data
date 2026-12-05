# Mac_Data

Leaf scans and trait data (`masters_data.xlsx`) from Cockroach Bay Preserve,
Emerson Point Preserve and Fort De Soto.

Scans are stored as `<site>/<plot>/<species>/<species>_<replicate>.jpeg`
(600 dpi flatbed scans).

## Leaf area

Leaf area is estimated with ImageJ via `LeafArea::run.ij`, following the
PFTC-style workflow used in `leaf_area_demo`.

- `R/leaf_area_app.R`: core functions (one scan at a time, summed across all detected pieces)
- `R/check_imagej_setup.R`: finds the local ImageJ install
- `R/run_leaf_area.R`: runs every scan and writes `output/leaf_area_estimates.csv`

Setup:

```r
install.packages("remotes")
remotes::install_github("richardjtelford/LeafArea")
install.packages("magick")
```

ImageJ is expected at `~/Desktop/ImageJ/ImageJ` (or `C:/Program Files/ImageJ`, `C:/Program Files/Fiji.app`).
If it isn't found, the script falls back to a simple thresholding method and
records that in the `method` column.

Run from the project root:

```r
source("R/run_leaf_area.R")
```

Outputs:

- `output/masks/<site>/<plot>/<species>/<scan>_mask.png`: binary leaf/non-leaf mask for each scan
  (the image ImageJ measured, after edge trimming). Check these to catch scanner artifacts or missed tissue.
- `output/leaf_area_<site_code>.csv`: per-site results, written as each site finishes
- `output/leaf_area_estimates.csv`: all scans combined

The combined output has one row per scan, with `site_code` (`cbp`, `eps`, `fds`),
`plot`, `species_folder` and `replicate` for joining to `masters_data.xlsx`.
Note that some folder names differ from the species names in the spreadsheet
(e.g. `Grass_1`, `Solidago_1`).
