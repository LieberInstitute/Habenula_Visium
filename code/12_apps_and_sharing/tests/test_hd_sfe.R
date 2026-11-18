#!/usr/bin/env Rscript

# Run from any directory with Rscript, or source this file from the project root.
test_hd_sfe = function(scratch) {
    script_arg = grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
    source_files = vapply(sys.frames(), function(frame) {
        if (is.null(frame$ofile)) '' else frame$ofile
    }, character(1))
    source_files = source_files[nzchar(source_files)]
    test_file = if (length(source_files)) {
        tail(source_files, 1L)
    } else if (length(script_arg)) {
        sub('^--file=', '', script_arg[1L])
    } else {
        file.path('code', '12_apps_and_sharing', 'tests', 'test_hd_sfe.R')
    }
    script = file.path(dirname(normalizePath(test_file, mustWork = TRUE)),
                       '..', 'prep_hd_sfe.R')
    hd = new.env(parent = globalenv())
    sys.source(script, envir = hd)

    stopifnot(dir.exists(scratch))
    work = tempfile('test-hd-sfe-', tmpdir = scratch)
    stopifnot(dir.create(work))
    on.exit(unlink(work, recursive = TRUE), add = TRUE)

    expect_error = function(expr, pattern) {
        error = tryCatch({
            force(expr)
            NULL
        }, error = identity)
        if (is.null(error) || !grepl(pattern, conditionMessage(error))) {
            stop('Expected error matching "', pattern, '", got: ',
                 if (is.null(error)) 'no error' else conditionMessage(error),
                 call. = FALSE)
        }
        invisible(error)
    }

    keys = c('cell-1', 'cell-2', 'cell-3')
    xy = matrix(c(10.25, 20.5, 30.75, 40.25, 50.5, 60.75), ncol = 2L,
                dimnames = list(keys, c('px', 'py')))
    counts = Matrix::Matrix(matrix(c(1, 0, 0, 2, 3, 0), nrow = 2L,
                                   dimnames = list(c('gene-1', 'gene-2'), keys)),
                            sparse = TRUE)
    ranges = GenomicRanges::GRanges(c('chr1', 'chr2'),
                                    IRanges::IRanges(c(101, 201), width = 10),
                                    gene_name = c('A', 'B'))
    names(ranges) = rownames(counts)
    cd = S4Vectors::DataFrame(key = keys, sample_id = rep('sample-1', 3L),
                              array_row = 1:3, array_col = 4:6,
                              bin_count = c(1L, 2L, 3L),
                              row.names = keys)
    spe = SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = counts), rowRanges = ranges, colData = cd,
        spatialCoords = xy
    )
    SingleCellExperiment::reducedDim(spe, 'PCA') = matrix(
        seq_len(6), nrow = 3L, dimnames = list(keys, c('PC1', 'PC2'))
    )
    S4Vectors::metadata(spe) = list(viewer_images = 'old thumbnail', other = 'keep')

    polygon = function(x, y) {
        # Deliberately offset the centroid from the SPE's stored coordinate.
        x = x + 0.3
        y = y + 0.6
        sf::st_polygon(list(rbind(c(x - 1, y - 1), c(x + 1, y - 1),
                                  c(x + 1, y + 1), c(x - 1, y + 1),
                                  c(x - 1, y - 1))))
    }
    boundaries = sf::st_sf(key = keys, sample_id = rep('sample-1', 3L),
                            geometry = sf::st_sfc(lapply(seq_along(keys), function(i) {
                                polygon(xy[i, 1L], xy[i, 2L])
                            })), row.names = keys)
    provenance = list(spe = 'synthetic input')
    sfe = hd$make_sfe(spe, boundaries, provenance)
    stopifnot(methods::is(sfe, 'SpatialFeatureExperiment'),
              methods::validObject(sfe),
              identical(SpatialExperiment::spatialCoords(sfe), xy),
              identical(SummarizedExperiment::rowRanges(sfe),
                        SummarizedExperiment::rowRanges(spe)),
              identical(SingleCellExperiment::reducedDims(sfe),
                        SingleCellExperiment::reducedDims(spe)),
              identical(SummarizedExperiment::colData(sfe),
                        SummarizedExperiment::colData(spe)),
              methods::is(SummarizedExperiment::assay(sfe, 'logcounts'), 'sparseMatrix'),
              identical(SummarizedExperiment::assay(sfe, 'logcounts'), counts),
              is.null(S4Vectors::metadata(sfe)$viewer_images),
              identical(S4Vectors::metadata(sfe)$other, 'keep'),
              identical(S4Vectors::metadata(sfe)$hd_app_sources, provenance),
              nrow(SpatialExperiment::imgData(sfe)) == 0L)
    actual_boundaries = SpatialFeatureExperiment::colGeometry(sfe, 'cellSeg')
    stopifnot(identical(actual_boundaries$key, keys),
              isTRUE(all.equal(sf::st_geometry(actual_boundaries),
                               sf::st_geometry(boundaries))))
    expect_error(hd$make_sfe(spe, boundaries[c(2L, 1L, 3L), ], provenance),
                 'Boundary rows must be in SPE cell order')

    cells = hd$spe_cells(spe)
    stopifnot(identical(cells$key, keys), identical(cells$x, unname(xy[, 1L])),
              identical(cells$y, unname(xy[, 2L])))
    spe_path = file.path(work, 'spe.rds')
    saveRDS(spe, spe_path)
    csv = file.path(work, 'nested', 'cells.csv')
    hd$main(c('--export-cells', '--spe', spe_path, '--cells', csv,
              '--sample', 'sample-1'))
    before = readBin(csv, 'raw', n = file.info(csv)$size)
    expect_error(hd$export_cells(cells, csv), 'Output already exists')
    stopifnot(identical(before, readBin(csv, 'raw', n = file.info(csv)$size)),
              identical(hd$read_matched_cells(csv, cells, 'sample-1'), keys))
    source_manifest = list(source_cells = csv,
        cells_sha256 = digest::digest(file = csv, algo = 'sha256'))
    hd$check_source_cells(source_manifest, cells)
    stale_excluded = cells
    stale_excluded$x[3] = stale_excluded$x[3] + 1
    expect_error(hd$check_source_cells(source_manifest, stale_excluded),
                 'metadata differ from the current SPE')
    expect_error(hd$check_source_cells(
        list(source_cells = csv, cells_sha256 = 'stale'), cells),
        'changed after stage 08')
    for (field in c('array_row', 'array_col', 'bin_count', 'x', 'y')) {
        stale = cells
        stale[[field]][2L] = stale[[field]][2L] + 1
        stale_path = file.path(work, paste0('stale-', field, '.csv'))
        readr::write_csv(stale, stale_path)
        expect_error(hd$read_matched_cells(stale_path, cells, 'sample-1'),
                     paste0('Stale matched metadata \\(', field, '\\)'))
    }

    # Stage 08 fixture with two matched cells, one reviewed exclusion, and
    # a thumbnail spanning the same nonzero-origin scene as the full-res image.
    assets_dir = file.path(work, '08_check_hd_assets')
    dir.create(assets_dir)
    matched_csv = file.path(assets_dir, 'matched.csv')
    geojson = file.path(assets_dir, 'boundaries.geojson')
    fullres = file.path(assets_dir, 'he.ome.tif')
    lowres = file.path(assets_dir, 'lowres.png')
    extent = c(-5, 10, 55, 70)
    readr::write_csv(cells[2:1, ], matched_csv)
    sf::st_write(boundaries[2:1, ], geojson, quiet = TRUE)
    magick::image_blank(60, 60, color = 'gray') |>
        magick::image_write(fullres, format = 'tiff')
    magick::image_blank(15, 15, color = 'gray') |>
        magick::image_write(lowres, format = 'png')
    manifest = list(
        schema_version = 1L, check_only = FALSE, cells = csv,
        samples = list(list(
            sample_id = 'sample-1', geometry_written = TRUE,
            image_written = TRUE, geojson = geojson, cells = matched_csv,
            image = fullres, extent = extent, y_direction = 'down',
            lowres = lowres, lowres_scale_factor = 0.25,
            lowres_width = 15L, lowres_height = 15L
        ))
    )
    jsonlite::write_json(manifest, file.path(assets_dir, 'manifest.json'),
                         auto_unbox = TRUE)
    output = file.path(work, '09_prepare_hd_app')
    prepare = function(allow_unmatched) {
        hd$main(c('--prepare', '--spe', spe_path, '--assets-dir', assets_dir,
                  '--output-dir', output, '--sample', 'sample-1',
                  if (allow_unmatched) '--allow-unmatched'))
    }
    expect_error(prepare(FALSE), 'selected SPE cells have no boundary')
    expect_error(prepare(TRUE), 'Missing stage 08 exclusion report')
    exclusion_path = file.path(assets_dir, 'excluded_cells.csv')
    report = data.frame(key = keys[3], sample_id = 'sample-2',
                        status = 'missing_mask_label')
    readr::write_csv(report[0, ], exclusion_path)
    expect_error(prepare(TRUE), 'must exactly match')
    readr::write_csv(report, exclusion_path)
    expect_error(prepare(TRUE), 'must exactly match')
    report$sample_id = 'sample-1'
    readr::write_csv(transform(report, key = keys[2]), exclusion_path)
    expect_error(prepare(TRUE), 'must exactly match')
    readr::write_csv(rbind(report, transform(report, key = keys[2])),
                     exclusion_path)
    expect_error(prepare(TRUE), 'must exactly match')
    stopifnot(!file.exists(output))
    readr::write_csv(report, exclusion_path)
    prepare(TRUE)

    stopifnot(identical(list.files(output, all.files = TRUE, no.. = TRUE),
                        'app_inputs'))
    prepared = spatialLIBD::open_app_dataset(file.path(output, 'app_inputs'))$spe
    catalog = spatialLIBD:::app_image_catalog(prepared)
    scene = catalog[['sample-1']]
    thumbnail = spatialLIBD:::app_image_source(catalog, 'sample-1', 'fullres',
                                                thumbnail = TRUE)
    raster = spatialLIBD:::app_image_raster(prepared, 'sample-1', thumbnail)
    images = SpatialExperiment::imgData(prepared)
    stopifnot(identical(prepared$key, keys[1:2]),
              identical(SpatialExperiment::spatialCoords(prepared), xy[1:2, ]),
              identical(scene$default, 'fullres'),
              identical(scene$extent, extent),
              identical(scene$sources$fullres$y_direction, 'down'),
              identical(scene$sources$fullres$type, 'ome-tiff'),
              identical(scene$sources$fullres$extent, extent),
              identical(thumbnail$image_id, 'lowres'),
              identical(thumbnail$y_direction, 'down'),
              identical(raster$extent, extent),
              identical(dim(raster$image), c(15L, 15L)),
              identical(images$image_id, 'lowres'),
              identical(images$scaleFactor, 0.25),
              all(startsWith(c(thumbnail$path, scene$sources$fullres$path),
                             file.path(output, 'app_inputs', 'images', ''))))
    static = spatialLIBD:::app_static_spatial(
        prepared, sample = 'sample-1', cluster = 'ManualAnnotation',
        gene = list(geneid = 'bin_count', assayname = 'logcounts',
                    cap_percentile = 1, minCount = 0),
        clusters = NULL, kind = 'continuous',
        colors = list(continuous = c('black', 'white')), catalog = catalog,
        image_id = 'fullres', spatial = TRUE, point_size = 1, guide_size = 1,
        opacity = 1, side_by_side = FALSE
    )
    built = ggplot2::ggplot_build(static$p)
    stopifnot(static$points == 2L, length(built$data) == 2L,
              inherits(static$p$layers[[1]]$geom, 'GeomRasterAnn'))

    expect_error(hd$parse_args(c('--sample', 'one', '--sample', 'two')),
                 'Repeated or conflicting option')
    expect_error(hd$parse_args(c('--export-cells', '--prepare')),
                 'Repeated or conflicting option')
    expect_error(hd$parse_args(c('--allow-unmatched', '--allow-unmatched')),
                 'Repeated or conflicting option')
    expect_error(hd$parse_args('--unknown'), 'Unknown option')
    stopifnot(identical(hd$parse_args(c('--export-cells', '--sample', 'one'))$sample,
                        'one'))
    cat('HD SFE regression tests passed\n')
    invisible(TRUE)
}

test_hd_sfe(getOption('hd_sfe.test_scratch', Sys.getenv('PA_SCRATCH_DIR',
                                                       unset = tempdir())))
