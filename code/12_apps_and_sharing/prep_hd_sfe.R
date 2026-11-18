#!/usr/bin/env Rscript

# Export SPE cell coordinates at stage 06, then prepare the app at stage 09
# using the reviewed stage 08 manifest.

library(tidyverse)
library(here)
library(sessioninfo)
library(SpatialExperiment)
library(SpatialFeatureExperiment)
library(spatialLIBD)

base_dir = here('processed-data', '12_apps_and_sharing')
spe_path_default = file.path(base_dir, '01_prep_objects',
                             'spe_cell_habenula_atlas.rds')
cells_path_default = file.path(base_dir, '06_export_hd_cells', 'cells.csv')
assets_dir_default = file.path(base_dir, '08_check_hd_assets')
output_dir_default = file.path(base_dir, '09_prepare_hd_app')
cell_fields = c('key', 'sample_id', 'array_row', 'array_col', 'bin_count', 'x', 'y')

################################################################################
#   Command line and file handling
################################################################################

fail = function(...) stop(..., call. = FALSE)

parse_args = function(args) {
    options = list(
        mode = '--prepare',
        spe = spe_path_default,
        cells = cells_path_default,
        'assets-dir' = assets_dir_default,
        'output-dir' = output_dir_default,
        sample = NULL,
        'allow-unmatched' = FALSE,
        help = FALSE
    )
    seen = character()
    while (length(args)) {
        flag = args[1L]
        args = args[-1L]
        name = sub('^--', '', flag)
        if (flag %in% c('--prepare', '--export-cells')) {
            name = 'mode'
            options$mode = flag
        } else if (flag %in% c('--help', '-h')) {
            name = 'help'
            options$help = TRUE
        } else if (flag == '--allow-unmatched') {
            options[['allow-unmatched']] = TRUE
        } else if (flag %in% c('--spe', '--cells', '--assets-dir', '--output-dir',
                              '--sample')) {
            if (!length(args) || !nzchar(args[1L]) || startsWith(args[1L], '--')) {
                fail('Missing value for ', flag)
            }
            options[[name]] = args[1L]
            args = args[-1L]
        } else {
            fail('Unknown option: ', flag)
        }
        if (name %in% seen) fail('Repeated or conflicting option: ', flag)
        seen = c(seen, name)
    }
    if (options$mode == '--export-cells' && options[['allow-unmatched']]) {
        fail('--allow-unmatched applies only to --prepare.')
    }
    options
}

path_exists = function(path) {
    link = Sys.readlink(path)
    file.exists(path) || (!is.na(link) && nzchar(link))
}

require_new = function(path) {
    if (path_exists(path)) fail('Output already exists: ', path)
}

require_file = function(path, label) {
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(path) || !file.exists(path) || dir.exists(path)) {
        fail('Missing ', label, ': ', path)
    }
    normalizePath(path, mustWork = TRUE)
}

validate_ids = function(ids, label, unique = FALSE) {
    if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids))) {
        fail('Missing or invalid ', label)
    }
    if (unique && anyDuplicated(ids)) fail('Duplicate ', label)
}

################################################################################
#   SPE metadata and asset validation
################################################################################

spe_cells = function(spe) {
    cd = SummarizedExperiment::colData(spe)
    xy = SpatialExperiment::spatialCoords(spe)
    coords = head(colnames(xy), 2L)
    if (!all(cell_fields[1:5] %in% colnames(cd)) || length(coords) != 2L ||
        anyNA(coords) || any(!nzchar(coords)) || anyDuplicated(coords)) {
        fail('SPE needs key, sample_id, array_row, array_col, bin_count and ',
             'two named spatial coordinate columns.')
    }
    cells = data.frame(
        key = as.character(cd$key), sample_id = as.character(cd$sample_id),
        array_row = cd$array_row, array_col = cd$array_col,
        bin_count = cd$bin_count, x = xy[, 1L], y = xy[, 2L], row.names = NULL
    )
    validate_ids(cells$key, 'SPE cell keys', unique = TRUE)
    validate_ids(cells$sample_id, 'SPE sample IDs')
    if (!nrow(cells) || !all(vapply(cells[cell_fields[3:7]], function(x) {
        is.numeric(x) && all(is.finite(x))
    }, logical(1))) || any(cells$bin_count <= 0 | cells$bin_count %% 1 != 0)) {
        fail('SPE needs nonempty, finite cell metadata and positive bin counts.')
    }
    cells
}

export_cells = function(cells, path) {
    require_new(path)
    parent = dirname(path)
    if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE)) {
        fail('Cannot create CSV output directory: ', parent)
    }
    stage = tempfile('.hd-cells-', tmpdir = parent)
    on.exit(unlink(stage), add = TRUE)
    readr::write_csv(cells, stage)
    # A hard link publishes the complete CSV without replacing an existing file.
    if (!file.link(stage, path)) fail('Cannot publish CSV: ', path)
    invisible(path)
}

read_assets_manifest = function(assets_dir, samples) {
    path = require_file(file.path(assets_dir, 'manifest.json'), 'asset manifest')
    manifest = jsonlite::fromJSON(path, simplifyVector = FALSE)
    if (!is.list(manifest) || !isTRUE(manifest$schema_version == 1) ||
        !identical(manifest$check_only, FALSE) || !is.list(manifest$samples)) {
        fail('Expected a stage 08 version 1 asset manifest: ', path)
    }
    ids = vapply(manifest$samples, function(record) {
        if (!is.list(record)) fail('Invalid manifest sample record')
        id = record$sample_id
        if (!is.character(id) || length(id) != 1L) fail('Invalid manifest sample ID')
        id
    }, character(1))
    validate_ids(ids, 'manifest sample IDs', unique = TRUE)
    if (!setequal(ids, samples)) {
        fail('Manifest samples differ from the selected SPE. Missing: ',
             paste(setdiff(samples, ids), collapse = ', '), '; unexpected: ',
             paste(setdiff(ids, samples), collapse = ', '))
    }
    list(path = path, source_cells = manifest$cells,
         cells_sha256 = manifest$cells_sha256,
         samples = stats::setNames(manifest$samples, ids)[samples])
}

check_source_cells = function(manifest, current) {
    path = require_file(manifest$source_cells, 'stage 06 cell export')
    if (!is.null(manifest$cells_sha256) &&
        !identical(digest::digest(file = path, algo = 'sha256'),
                   manifest$cells_sha256)) {
        fail('Stage 06 cell export changed after stage 08; rerun validation.')
    }
    source = read_csv(path, show_col_types = FALSE, progress = FALSE)
    if (!all(cell_fields %in% names(source))) {
        fail('Invalid stage 06 cell export: ', path)
    }
    source = source[source$sample_id %in% current$sample_id, ]
    validate_ids(source$key, 'source cell keys', unique = TRUE)
    index = match(current$key, source$key)
    if (nrow(source) != nrow(current) || anyNA(index) ||
        !identical(current$sample_id, source$sample_id[index])) {
        fail('Stage 06 cell identities differ from the current SPE.')
    }
    for (field in cell_fields[3:7]) {
        values = source[[field]][index]
        if (any(!is.finite(values)) ||
            any(abs(values - current[[field]]) > 1e-8)) {
            fail('Stage 06 cell metadata differ from the current SPE: ', field)
        }
    }
}

read_matched_cells = function(path, current, sample_id) {
    matched = readr::read_csv(
        path, col_types = readr::cols(
            key = readr::col_character(), sample_id = readr::col_character(),
            .default = readr::col_double()
        ), show_col_types = FALSE, progress = FALSE
    )
    if (!all(cell_fields %in% names(matched)) || nrow(readr::problems(matched))) {
        fail('Invalid matched cells CSV: ', path)
    }
    validate_ids(matched$key, paste(sample_id, 'matched cell keys'), unique = TRUE)
    indices = match(matched$key, current$key)
    if (anyNA(indices) || anyNA(matched$sample_id) ||
        any(matched$sample_id != sample_id)) {
        fail('Matched CSV contains keys or sample IDs not present in the selected ',
             'SPE sample ', sample_id, '; rebuild the assets.')
    }
    for (field in cell_fields[3:7]) {
        value = matched[[field]]
        # Allow round-trip floating point noise, not pixel or bin movement.
        tol = if (field == 'bin_count') 0 else 1e-8
        bad = which(!is.finite(value) | abs(value - current[[field]][indices]) > tol)
        if (length(bad)) {
            fail('Stale matched metadata (', field, ') for ', matched$key[bad[1L]],
                 ' in ', path, '; rebuild the assets.')
        }
    }
    matched$key
}

read_sample_assets = function(record, current, assets_dir) {
    sample_id = record$sample_id
    if (!isTRUE(record$geometry_written) || !isTRUE(record$image_written)) {
        fail('Manifest must record a written geometry and image for ', sample_id)
    }
    asset_path = function(path, label) {
        if (is.character(path) && length(path) == 1L && !is.na(path) &&
            nzchar(path) && !startsWith(path, '/')) {
            path = file.path(assets_dir, path)
        }
        require_file(path, paste(label, 'for', sample_id))
    }
    paths = list(
        image = asset_path(record$image, 'full-resolution image'),
        lowres = asset_path(record$lowres, 'low-resolution PNG'),
        geojson = asset_path(record$geojson, 'boundary GeoJSON'),
        cells = asset_path(record$cells, 'matched cells CSV')
    )
    extent = unlist(record$extent, use.names = FALSE)
    if (!is.numeric(extent) || length(extent) != 4L || any(!is.finite(extent)) ||
        any(extent[3:4] <= extent[1:2]) || !identical(record$y_direction, 'down')) {
        fail('Invalid full-resolution image extent or y_direction for ', sample_id)
    }
    extent = as.numeric(extent)
    lowres = list(scale = record$lowres_scale_factor,
                  width = record$lowres_width, height = record$lowres_height)
    positive = function(x) is.numeric(x) && length(x) == 1L &&
        is.finite(x) && x > 0
    if (!all(vapply(lowres, positive, logical(1)))) {
        fail('Invalid low-resolution scale or dimensions for ', sample_id)
    }
    keys = read_matched_cells(paths$cells, current, sample_id)
    if (!length(keys)) fail('No matched cells remain in SPE sample ', sample_id)
    boundaries = sf::st_read(paths$geojson, quiet = TRUE)
    # GeoJSON defaults to WGS84; these coordinates are already full-res pixels.
    sf::st_crs(boundaries) = NA
    if (is.null(boundaries$key) || is.null(boundaries$sample_id)) {
        fail('Missing key or sample_id on GeoJSON features for ', sample_id)
    }
    validate_ids(boundaries$key, paste(sample_id, 'boundary keys'), unique = TRUE)
    if (!setequal(keys, boundaries$key) || anyNA(boundaries$sample_id) ||
        any(boundaries$sample_id != sample_id)) {
        fail('GeoJSON and matched cells CSV disagree for ', sample_id)
    }
    good = sf::st_geometry_type(boundaries) %in% c('POLYGON', 'MULTIPOLYGON') &
        !sf::st_is_empty(boundaries) & sf::st_is_valid(boundaries)
    if (anyNA(good) || !all(good)) {
        fail('Expected valid, nonempty polygons for every cell in ', sample_id)
    }
    list(
        boundaries = boundaries[, c('key', 'sample_id')], paths = paths,
        lowres = lowres,
        image = list(path = paths$image, type = 'ome-tiff', image_id = 'fullres',
                     extent = extent, y_direction = 'down')
    )
}

check_exclusions = function(excluded, assets_dir) {
    path = require_file(file.path(assets_dir, 'excluded_cells.csv'),
                        'stage 08 exclusion report')
    report = read_csv(path, col_types = cols(.default = col_character()),
                      progress = FALSE)
    fields = c('key', 'sample_id')
    if (!all(fields %in% names(report)) || nrow(problems(report))) {
        fail('Invalid stage 08 exclusion report: ', path)
    }
    validate_ids(report$key, 'reported excluded cell keys', unique = TRUE)
    validate_ids(report$sample_id, 'reported excluded sample IDs')
    index = match(excluded$key, report$key)
    if (nrow(excluded) != nrow(report) || anyNA(index) ||
        !identical(excluded$sample_id, report$sample_id[index])) {
        fail('Excluded SPE cell keys and sample IDs must exactly match ', path)
    }
    path
}

################################################################################
#   Construct SFE and publish app inputs
################################################################################

make_sfe = function(spe, boundaries, provenance) {
    xy = SpatialExperiment::spatialCoords(spe)
    coords = colnames(xy)[1:2]
    cd = SummarizedExperiment::colData(spe)
    if (!identical(as.character(spe$key), boundaries$key)) {
        fail('Boundary rows must be in SPE cell order.')
    }
    meta = S4Vectors::metadata(spe)
    meta$viewer_images = NULL
    meta$hd_app_sources = provenance
    # Omitting imgData drops the old thumbnails. Attach polygons separately:
    # supplying colGeometries to the constructor replaces xy with centroids.
    # Temporarily omit any same-named colData columns so xy takes precedence.
    sfe = SpatialFeatureExperiment::SpatialFeatureExperiment(
        assays = SummarizedExperiment::assays(spe),
        rowData = SummarizedExperiment::rowData(spe),
        colData = cd[, !names(cd) %in% coords, drop = FALSE],
        spatialCoords = xy, spatialCoordsNames = coords,
        metadata = meta
    )
    SummarizedExperiment::colData(sfe) = cd
    SpatialExperiment::spatialCoords(sfe) = xy
    SpatialFeatureExperiment::colGeometries(sfe, translate = FALSE) =
        list(cellSeg = boundaries)
    SummarizedExperiment::rowRanges(sfe) = SummarizedExperiment::rowRanges(spe)
    SingleCellExperiment::reducedDims(sfe) = SingleCellExperiment::reducedDims(spe)
    methods::validObject(sfe)
    sfe
}

register_images = function(sfe, assets) {
    fullres_images = lapply(assets, `[[`, 'image')
    # Use StoredSpatialImage for the PNG. The SFE addImg method constructs
    # a SpatRasterImage whose native extent would override the scene extent.
    images = lapply(names(assets), function(sample) {
        asset = assets[[sample]]
        image = SpatialExperiment::SpatialImage(asset$paths$lowres)
        raster = SpatialExperiment::imgRaster(image)
        if (ncol(raster) != asset$lowres$width ||
            nrow(raster) != asset$lowres$height) {
            fail('Low-resolution PNG dimensions differ from the manifest for ',
                 sample)
        }
        S4Vectors::DataFrame(sample_id = sample, image_id = 'lowres',
                             data = I(list(image)),
                             scaleFactor = asset$lowres$scale)
    })
    SpatialExperiment::imgData(sfe) = do.call(rbind, images)
    # spatialLIBD appends lowres from imgData with the scene extent and the
    # first registered source's y direction. The PNG is a resized whole scene.
    S4Vectors::metadata(sfe)$viewer_images = lapply(names(fullres_images),
        function(sample) {
            fullres = fullres_images[[sample]]
            list(sample_id = sample, default_image_id = 'fullres',
                 extent_pixels = fullres$extent, sources = list(fullres))
        }
    )
    sfe
}

prepare_hd = function(spe, cells, spe_path, assets_dir, output_dir,
                       allow_unmatched = FALSE, sample = NULL) {
    output_dir = sub('([^/])/+$', '\\1', output_dir)
    require_new(output_dir)
    parent = dirname(output_dir)
    if (!dir.exists(parent)) fail('Output parent must already exist: ', parent)
    samples = unique(cells$sample_id)
    manifest = read_assets_manifest(assets_dir, samples)
    check_source_cells(manifest, cells)
    assets = lapply(manifest$samples, function(record) {
        current = cells[cells$sample_id == record$sample_id, , drop = FALSE]
        read_sample_assets(record, current, dirname(manifest$path))
    })
    boundaries = do.call(rbind, unname(lapply(assets, `[[`, 'boundaries')))
    validate_ids(boundaries$key, 'combined boundary keys', unique = TRUE)
    index = match(cells$key, boundaries$key)
    keep = !is.na(index)
    excluded = cells[!keep, , drop = FALSE]
    exclusion_report = if (allow_unmatched) {
        check_exclusions(excluded, dirname(manifest$path))
    }
    if (nrow(excluded)) {
        msg = paste(nrow(excluded), 'selected SPE cells have no boundary.')
        if (!allow_unmatched) fail(msg, ' Rebuild assets or use --allow-unmatched.')
        warning(msg, ' Excluding only cells documented in ', exclusion_report,
                call. = FALSE)
    }
    if (nrow(excluded)) spe = spe[, keep]
    boundaries = boundaries[index[keep], , drop = FALSE]
    if (!is.null(colnames(spe))) rownames(boundaries) = colnames(spe)

    companion_names = c('sce_pb_shiny', 'modeling_results', 'sig_genes_shiny')
    companions = stats::setNames(file.path(dirname(spe_path),
                                            paste0(companion_names, '.qs2')),
                                 companion_names)
    provenance = list(
        spe = spe_path, manifest = manifest$path, source_cells = manifest$source_cells,
        sample = sample, assets = lapply(assets, `[[`, 'paths'),
        companions = companions[file.exists(companions)],
        exclusion_report = exclusion_report
    )
    sfe = make_sfe(spe, boundaries, provenance) |>
        register_images(assets)

    stage = tempfile('.hd-app-', tmpdir = parent)
    if (!dir.create(stage)) fail('Cannot create staging directory: ', stage)
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    prepare_app_inputs(sfe, file.path(stage, 'app_inputs'))
    require_new(output_dir)
    if (!file.rename(stage, output_dir)) fail('Cannot publish output: ', output_dir)
    invisible(output_dir)
}

main = function(args = commandArgs(trailingOnly = TRUE)) {
    options = parse_args(args)
    if (options$help) {
        cat(
            'Usage: prep_hd_sfe.R [--prepare | --export-cells] [--spe FILE]',
            '                        [--sample TISSUE_ID]',
            '  --export-cells [--cells FILE]   Export coordinates for Python.',
            '  --prepare [--assets-dir DIR] [--output-dir DIR] [--allow-unmatched]',
            '                                 Prepare app inputs (default mode).',
            sep = '\n'
        )
        cat('\n')
        return(invisible(NULL))
    }
    if (options$mode == '--export-cells') {
        require_new(options$cells)
    } else {
        options[['output-dir']] = sub('([^/])/+$', '\\1', options[['output-dir']])
        require_new(options[['output-dir']])
        if (!dir.exists(dirname(options[['output-dir']]))) {
            fail('Output parent must already exist: ', dirname(options[['output-dir']]))
        }
    }
    spe_path = require_file(options$spe, 'SPE RDS')
    message(Sys.time(), ' | Reading ', spe_path)
    spe = readRDS(spe_path)
    if (!methods::is(spe, 'SpatialExperiment')) fail('Input is not an SPE: ', spe_path)
    if (!is.null(options$sample)) {
        keep = which(as.character(spe$sample_id) == options$sample)
        if (!length(keep)) fail('Sample not found in SPE: ', options$sample)
        spe = spe[, keep]
    }
    cells = spe_cells(spe)
    path = if (options$mode == '--export-cells') {
        export_cells(cells, options$cells)
    } else {
        prepare_hd(spe, cells, spe_path, options[['assets-dir']],
                   options[['output-dir']], options[['allow-unmatched']],
                   options$sample)
    }
    message(Sys.time(), ' | Wrote ', path)
    print(session_info())
    invisible(path)
}

if (sys.nframe() == 0L) main()
