#!/usr/bin/env Rscript

# Run from any directory with Rscript, or source this file from the project root.
test_hd_sfe = function() {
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
                       '..', '06_prep_hd_sfe.R')
    hd = new.env(parent = parent.env(globalenv()))
    sys.source(script, envir = hd)

    scratch = Sys.getenv('PA_SCRATCH_DIR', unset = '')
    if (!nzchar(scratch)) scratch = tempdir()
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
    csv = file.path(work, 'nested', 'cells.csv')
    hd$export_cells(cells, csv)
    before = readBin(csv, 'raw', n = file.info(csv)$size)
    expect_error(hd$export_cells(cells, csv), 'Output already exists')
    stopifnot(identical(before, readBin(csv, 'raw', n = file.info(csv)$size)),
              identical(hd$read_matched_cells(csv, cells, 'sample-1'), keys))
    for (field in c('array_row', 'array_col', 'bin_count', 'x', 'y')) {
        stale = cells
        stale[[field]][2L] = stale[[field]][2L] + 1
        stale_path = file.path(work, paste0('stale-', field, '.csv'))
        readr::write_csv(stale, stale_path)
        expect_error(hd$read_matched_cells(stale_path, cells, 'sample-1'),
                     paste0('Stale matched metadata \\(', field, '\\)'))
    }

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

test_hd_sfe()
