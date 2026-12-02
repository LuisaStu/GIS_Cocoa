# Cocoa Farming and Road Accessibility in Ghana

Final project for PPOL 6805 / DSAN 6750: GIS for Spatial Data Science, Georgetown University, Fall 2026.

**Author:** Luisa Stuhrmann

**Research question:** Is mapped cocoa in Ghana closer to major roads than climate and elevation predict?

The main [Quarto manuscript](manuscript/manuscript.qmd) and [conference presentation](manuscript/presentation.qmd) are the primary project outputs.

The public site is at `https://luisastu.github.io/GIS_Cocoa/`.

## Results

- Observed median major-road distance: 11.96 km.
- Balanced 20 km spatial-fold baseline median: 13.61 km.
- Original 20 km baseline median: 13.25 km.
- Urban-centre median: 26.43 km observed and 29.04 km under the balanced baseline.
- Every baseline generated 999 fixed-count draws with 57,131 unique cocoa-positive cells.
- The road result is conditional on the fitted environmental baseline.
- It is a spatial association, not evidence that roads caused cocoa expansion.

The alternative balanced fold design has no fold without positive cells. It improves positive-count balance but remains geographically uneven. Fold-level AUC ranges from 0.478 to 0.998.

## Reproduce

Requirements:

- R 4.6.2
- Quarto
- R packages in `renv.lock`
- Internet access for the first data acquisition

Restore the R environment:

```sh
Rscript -e "renv::restore()"
```

Run scripts in this order:

```sh
Rscript R/02_acquire_data.R
Rscript R/11_acquire_environmental_data.R
Rscript R/12_ghana_wide_null_model.R
Rscript R/13_ghana_wide_simulations.R
Rscript R/14_ghana_wide_reporting.R
Rscript --vanilla R/15_ghana_road_profile_check.R
quarto render manuscript
```

The 999-draw stage must follow script 12 because it reads the cross-fitted environmental weights and the candidate grid.

## Inputs

`data/manifest.csv` records source URLs, local filenames, licences and checksums.

Important pinned inputs:

- ETH Zurich cocoa raster: SHA-256 `297de392287c96a260de4c2c1d39e05d7e919a2075ae0d3dc670e895e1372829`
- Geofabrik Ghana GeoPackage: SHA-256 `67174d26a7390475f6699776982b31337acea80c4697c1ea6317db47b81bd011`

The ETH raster uses NaN nodata metadata. This project documents NaN uncertainty and treats it as absence only inside the source raster footprint. Cells outside the footprint are excluded.

The GADM 4.1 ADM0 file is downloaded as an independent Ghana boundary comparison. The GADM and Geofabrik polygons differ by about 12,930.7 km².

The Geofabrik archive was dated 2026-11-09. The public index may no longer list that daily archive. Preserve `data/raw/ghana.gpkg` or `data/raw/ghana-latest-free.gpkg.zip` for exact reproduction. The original Geofabrik snapshot remains subject to ODbL and OpenStreetMap attribution rules.

## Outputs

- `outputs/index.html`: simple project landing page
- `outputs/manuscript.html`: manuscript
- `outputs/presentation.html`: Reveal.js presentation
- `outputs/figures/`: maps and result figures
- `outputs/tables/`: simulation, cross-validation and intensity tables

Render the project with:

```sh
quarto render manuscript
```
