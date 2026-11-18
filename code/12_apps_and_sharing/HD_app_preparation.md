# Visium HD nuclear-boundary app inputs

The new workflow leaves the existing Shiny deployment unchanged. It uses
bin2cell H&E nuclear masks, not Space Ranger polygons. Expression remains the
existing expanded-primary-cell expression. All coordinates remain in the
anatomically oriented SPE frame, including the arbitrary-angle Br9902 pieces.

## Scripts and environment

`06_prep_hd_sfe.R` / `.sh` export cell metadata, then construct the SFE and call
`spatialLIBD::prepare_app_inputs()`. Use R 4.6 with SpatialFeatureExperiment,
sf, readr, jsonlite, sessioninfo, and the installed `spot-viewer-redesign`
spatialLIBD build (including BPCells). The wrapper loads `conda_R/4.6`.

`07_prep_hd_assets.py` / `.sh` validate bin2cell identity, polygonize sparse
nuclear masks, recover per-piece transforms, and generate full-resolution,
oriented, tiled pyramidal OME-BigTIFFs. Python needs numpy, scipy, h5py, shapely,
tifffile, imagecodecs, and pyvips; pyvips also needs the native libvips runtime
with TIFF support. The current Python console has the first six but lacks
pyvips. No packages were installed. The wrapper deliberately does not choose
or modify a Conda environment; supply its interpreter as `HD_ASSETS_PYTHON`.

## Execution order

Run these commands from `code/12_apps_and_sharing`; create the existing-style
`../../processed-data/12_apps_and_sharing/logs` directory first if needed.
Each output must be new: existing outputs are never overwritten.

```bash
sbatch 06_prep_hd_sfe.sh --export-cells
# Wait for export to finish. Set this to your prepared environment's interpreter:
export HD_ASSETS_PYTHON=/absolute/path/to/python
sbatch 07_prep_hd_assets.sh
# Wait for image/geometry generation and review matching_qc.csv and overlays:
sbatch 06_prep_hd_sfe.sh --prepare
```

The last command intentionally stops if any SPE cell lacks a verified nuclear
boundary. After reviewing the QC, explicitly add `--allow-unmatched` to exclude
those cells and write `excluded_cells.csv`. No proximity substitutions are made.
Do not submit an exclusion-enabled job until that policy is approved.

Defaults are relative to the project root:

| Artifact | Location under processed-data/12_apps_and_sharing |
|---|---|
| Source annotated SPE | `01_prep_objects/spe_cell_habenula_atlas.rds` |
| Exported metadata | `06_prep_hd_sfe/cells.csv` |
| Nuclear polygons, images, transforms, QC | `07_prep_hd_assets/` |
| SFE and disk-backed app dataset | `08_prepare_hd_app/` |

The final output contains `app_inputs/`, `sfe_cell_habenula_atlas.rds`,
`fullres_images.rds`, and session information. Images are also copied into the
prepared app dataset by spatialLIBD: allow space for both source pyramids and
the app copy. Different tissue-piece orientations mean most capture images
must be rendered separately; processing uses the full capture field, not a crop.

## Pilot and validation

Use a fresh destination for each check/pilot. `--sample Br9902_1` can be passed
to both scripts for a one-piece pilot. If R preparation uses `--sample`, its
asset manifest must contain exactly that sample. Alternatively generate all
assets and prepare all samples together.

```bash
"$HD_ASSETS_PYTHON" 07_prep_hd_assets.py --check-only --output-dir /path/to/new/check
"$HD_ASSETS_PYTHON" 07_prep_hd_assets.py --geometry-only --sample Br9902_1 --output-dir /path/to/new/pilot
"$HD_ASSETS_PYTHON" -B -m unittest discover -s tests
```

Check-only scans label provenance and fits transforms, without writing polygons
or pyramids. Geometry-only writes polygons but is not accepted as a final R
preparation input. Inspect the per-piece `overlay.svg` with its neighboring
`thumbnail.png` after image generation, especially both Br9902 pieces; inspect
native-resolution regions too before deployment.

Initial all-sample checks on the existing atlas metadata found 287,181 matched
cells and 144 exclusions: 138 aggregate-metadata conflicts and six missing IDs.
All ten transform fits had maximum retained residual below 1.28 pixels. These
figures may change when source artifacts change. A 200-nucleus Br9902 geometry
pilot succeeded. Image generation remains unverified until pyvips/libvips are
available; the image integration test skips without them.

The native mask is reconstructed in full-resolution image coordinates using
its actual saved crop dimensions, then transformed with the same affine as
the full image. The nominal bin2cell label-lookup scale is retained separately
for provenance validation. Holes and disjoint nuclear components are preserved.
SPE coordinates and dimension reductions are retained; legacy approximate
thumbnails are not carried into the SFE. Image registration explicitly uses
pixel extents and downward-increasing image y.

## Opening the prepared dataset

```r
dataset = spatialLIBD::open_app_dataset(here::here(
    'processed-data', '12_apps_and_sharing', '08_prepare_hd_app', 'app_inputs'
))
spatialLIBD::run_app(
    dataset,
    sce_layer = NULL,
    modeling_results = NULL,
    sig_genes = NULL,
    spe_discrete_vars = c('cell_type', 'banksy_cluster', 'ficture_cluster'),
    spe_continuous_vars = c('bin_count', 'sum_umi', 'sum_gene',
                            'expr_chrM', 'expr_chrM_ratio'),
    default_cluster = 'cell_type',
    is_stitched = TRUE
)
```

This example disables the pseudobulk panel for a minimal spatial-viewer check.
The existing pseudobulk/model/significant-gene QS2 files from `01_prep_objects`
can be supplied for that panel without regenerating the modeling results.
