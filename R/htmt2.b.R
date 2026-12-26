htmt2Class <- R6::R6Class(
    "htmt2Class",
    inherit = htmt2Base,
    public = list(
        initialize = function(options, data = NULL, datasetId = "", analysisId = "", revision = 0) {
            # An empty selection in the standalone R API must also have
            # an empty frame. jmvcore otherwise assigns N names to 0 rows.
            if (!is.null(data) && !length(options$varsRequired))
                data <- data.frame()
            super$initialize(options, data, datasetId, analysisId, revision)
        }
    ),
    private = list(
        .spec = function() {
            blocks <- self$options$constructs
            active <- which(vapply(blocks, function(b) length(b$vars) > 0L, logical(1)))
            sets <- lapply(blocks[active], function(b) unlist(b$vars, use.names = FALSE))
            names(sets) <- vapply(active, function(i) {
                label <- blocks[[i]]$label
                if (!length(label) || is.na(label[1]) || !nzchar(trimws(label[1])))
                    paste("Construct", i)
                else trimws(label[1])
            }, character(1))
            sets
        },

        .init = function() {
            groups <- private$.spec()
            k <- length(groups)
            out <- self$results
            ready <- k >= 2L && all(lengths(groups) >= 2L)
            out$guide$setVisible(!ready)
            out$matrix$setVisible(ready)
            out$screening$setVisible(ready)
            out$inference$setVisible(ready && self$options$showHTMT)
            out$diagnostics$setVisible(FALSE)
            if (!ready) {
                out$guide$setContent(paste0(
                    "<p>Assign at least two distinct indicators to each of two or more ",
                    "reflective constructs. Edit the names above the indicator lists.</p>",
                    "<p>For the example data, put x11, x12 and x13 in the first group ",
                    "and x21, x22 and x23 in the second. The expected HTMT2 is 0.700.</p>"))
                return()
            }
            m <- out$matrix
            for (j in seq_len(k))
                m$addColumn(name = paste0("c", j), title = names(groups)[j],
                            type = "number", format = "zto")
            for (i in seq_len(k)) {
                vals <- list(construct = names(groups)[i])
                for (j in i:k)
                    vals[[paste0("c", j)]] <- if (i == j) "\u2014" else ""
                m$addRow(rowKey = i, values = vals)
            }
            pairs <- utils::combn(names(groups), 2L)
            for (i in seq_len(ncol(pairs))) {
                ids <- list(first = pairs[1, i], second = pairs[2, i])
                out$screening$addRow(rowKey = i, values = ids)
                if (self$options$showHTMT)
                    out$inference$addRow(rowKey = i, values = ids)
            }
        },

        .run = function() {
            groups <- private$.spec()
            if (length(groups) < 2L || any(lengths(groups) < 2L))
                return()
            opt <- self$options
            out <- self$results
            cut <- if (identical(opt$threshold, "cutoff85")) 0.85 else 0.90
            res <- tryCatch({
                items <- unique(unlist(groups, use.names = FALSE))
                if (!all(items %in% names(self$data)))
                    stop("One or more selected indicators are unavailable.")
                df <- self$data[, items, drop = FALSE]
                for (v in items)
                    df[[v]] <- jmvcore::toNumeric(df[[v]])
                assess_htmt(df, groups, basis = opt$basis, level = opt$level,
                            missing = opt$missing, signed = opt$signed,
                            threshold = cut, compare = opt$showHTMT)
            }, error = function(e) e)
            if (inherits(res, "error"))
                jmvcore::reject(conditionMessage(res))
            display <- function(z) if (is.numeric(z) && !is.finite(z)) "NA" else z
            for (i in seq.int(2L, length(groups))) {
                vals <- list()
                for (j in seq_len(i - 1L))
                    vals[[paste0("c", j)]] <- display(res$matrix[i, j])
                out$matrix$setRow(rowKey = i, values = vals)
            }
            p <- res$pairs
            for (i in seq_len(nrow(p))) {
                v <- lapply(p[i, , drop = FALSE], display)
                out$screening$setRow(rowKey = i, values = v[c("n", "htmt2", "check")])
                if (opt$showHTMT)
                    out$inference$setRow(rowKey = i,
                        values = v[c("n", "htmt", "se", "lower", "upper")])
                if (nzchar(p$reason[i]))
                    out$diagnostics$addRow(rowKey = i, values = v[c("first", "second", "reason")])
            }
            out$diagnostics$setVisible(any(nzchar(p$reason)))
            out$matrix$setNote("method", paste(
                "Geometric means of Pearson correlations.",
                if (opt$signed) "Uniformly negative cross-block correlations retain their sign."
                else "All relevant correlations must be positive.",
                if (opt$missing == "listwise") "Complete cases across all indicators."
                else "Complete cases for each construct pair.",
                sprintf("Total rows = %d.", res$total)), init = FALSE)
            out$screening$setNote("criterion", sprintf(
                "Reference value = %.2f. Comparisons use unrounded magnitudes. This is a descriptive screen.",
                cut), init = FALSE)
            if (opt$showHTMT)
                out$inference$setNote("method", paste0(
                    "Signed HTMT based on ",
                    if (opt$basis == "cov") "sample covariances" else "Pearson correlations",
                    ". Two-sided ", format(opt$level, trim = TRUE),
                    "% delta-method intervals apply to HTMT only. ",
                    "Interpret large-sample intervals cautiously in small samples."), init = FALSE)
        }
    )
)
