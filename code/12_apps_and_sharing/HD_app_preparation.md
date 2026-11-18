# Visium HD nuclear-boundary app inputs

This workflow uses bin2cell H&E nuclear masks with the existing expanded-primary-cell expression. Coordinates remain in the anatomically oriented SPE frame, including the Br9902 pieces. Existing production outputs and the deployed app are not modified.

## Before running

Run from `code/12_apps_and_sharing`; create `../../processed-data/12_apps_and_sharing/logs` first if needed. The wrappers load `conda_R/4.6` for R and `visium_hd/1.0` for Python, including libvips. The R stages share the unnumbered `prep_hd_sfe.R`; each stage's output directory has the same numbered stem as its wrapper.

**Important:** The existing legacy `processed-data/12_apps_and_sharing/07_prep_hd_assets` contains sample directories without the per-sample manifests and app-ready PNGs required by the new workflow. Archive or rename that old 07 directory before running with the new defaults; do not delete it. There is no automatic overwrite or migration. Use fresh destinations for the other stages as well; existing completed outputs are refused.

## Execution order

Submit each no-argument job only after the previous stage finishes successfully. Wait for **all** stage 07 array tasks to finish before submitting stage 08.

```bash
sbatch 06_export_hd_cells.sh
# Wait for 06 to succeed.
sbatch 07_prep_hd_assets.sh
# Wait for all tasks to succeed (array 1-10%3: at most 3 concurrent).
sbatch 08_check_hd_assets.sh
# Wait for 08 to succeed; review its reports and all overlays before proceeding.
sbatch 09_prepare_hd_app.sh
# Wait for 09 to succeed.
```

Stage 07 can retry failed array indices; it refuses to overwrite completed sample directories. After stage 08, review `processed-data/12_apps_and_sharing/08_check_hd_assets/asset_summary.csv` and `excluded_cells.csv`, and visually inspect `plots/12_apps_and_sharing/07_prep_hd_assets/<sample>/overlay.svg` for every sample. Approve exclusions and alignment before stage 09. The stage 09 wrapper enables `--allow-unmatched` and excludes only cells whose keys and sample IDs exactly match the stage 08 exclusion report; it makes no proximity substitutions.

| Stage | Output under `processed-data/12_apps_and_sharing` |
|---|---|
| 06 | `06_export_hd_cells/cells.csv` from `01_prep_objects/spe_cell_habenula_atlas.rds` |
| 07 | `07_prep_hd_assets/<sample>/`: matched cells, nuclear boundaries, full-resolution OME-TIFF, low-resolution PNG, QC and manifest |
| 08 | `08_check_hd_assets/`: collection manifest, `asset_summary.csv` and `excluded_cells.csv` |
| 09 | `09_prepare_hd_app/app_inputs/`: prepared disk-backed app dataset |

Stage 09 publishes only `app_inputs/` in its output directory, not separate duplicate SFE or image-registration RDS files or a session file. The app dataset includes its own image assets; allow space for the source pyramids and app copies.

## Images and validation

Each sample has a low-resolution PNG registered in SFE `imgData`; its scene uses the explicit full-resolution pixel extent and downward-increasing image y. The oriented full-resolution OME-TIFF is the default image. SPE coordinates, assays, ranges and dimension reductions are retained; old approximate thumbnails are dropped. Stage 08 validates actual generated image headers, pyramid levels, PNG dimensions, registration metadata and cell consistency, but visual alignment still requires overlay review.

Regression tests can be run from `code/12_apps_and_sharing`:

```bash
module load visium_hd/1.0
python -B -m unittest discover -s tests
module load conda_R/4.6
Rscript tests/test_hd_sfe.R
```

The Python suite has 22 tests: the current console passed 20 and skipped two because libvips was unavailable; an agent run with the module passed all 22. The R regression test, including the static spatial plot build and image registration checks, passed with a synthetic image fixture. That fixture does not validate real OME images; stage 08 checks those. The full new pipeline has not been run on production data.

## Opening the prepared dataset

```r
dataset = spatialLIBD::open_app_dataset(here::here(
    'processed-data', '12_apps_and_sharing', '09_prepare_hd_app', 'app_inputs'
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

This minimal spatial-viewer check disables the pseudobulk panel. The existing pseudobulk/model/significant-gene QS2 files from `01_prep_objects` can be supplied for that panel without regenerating the modeling results.
