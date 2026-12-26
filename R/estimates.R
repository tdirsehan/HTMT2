# All estimators operate on a single complete sample per construct pair.
# Geometric means are evaluated in log space, never via products.
.htmt2_value <- function(a, b, ab, signed) {
    if (any(a <= 0) || any(b <= 0))
        return(NA_real_)
    sign_ab <- if (all(ab > 0)) 1 else if (signed && all(ab < 0)) -1 else 0
    if (sign_ab == 0)
        return(NA_real_)
    sign_ab * exp(mean(log(abs(ab))) - (mean(log(a)) + mean(log(b))) / 2)
}

# Project the influence of each unique moment onto the HTMT gradient
# before estimating its variance. This avoids a p^2 by p^2 matrix.
# The within-block score sums over i < j using (sum x)^2 - sum x^2.
.block_scores <- function(x, y, mat, ix, iy, correlation) {
    sx <- rowSums(x)
    sy <- rowSums(y)
    p <- length(ix)
    q <- length(iy)
    xx <- x * x
    yy <- y * y
    within_x <- (sx * sx - rowSums(xx)) / (p * (p - 1))
    within_y <- (sy * sy - rowSums(yy)) / (q * (q - 1))
    between <- sx * sy / (p * q)
    if (correlation) {
        # For standardized columns i and j the correlation score is
        # z_i*z_j - r_ij*(z_i^2+z_j^2)/2 (Steiger & Hakstian, 1982).
        ax <- rowSums(mat[ix, ix, drop = FALSE]) - 1
        by <- rowSums(mat[iy, iy, drop = FALSE]) - 1
        cross <- mat[ix, iy, drop = FALSE]
        within_x <- within_x - drop(xx %*% ax) / (p * (p - 1))
        within_y <- within_y - drop(yy %*% by) / (q * (q - 1))
        between <- between - (drop(xx %*% rowSums(cross)) +
            drop(yy %*% colSums(cross))) / (2 * p * q)
    }
    cbind(within_x, within_y, between)
}

.htmt_interval <- function(x, mat, ix, iy, basis, level) {
    block <- function(i) {
        m <- mat[i, i, drop = FALSE]
        mean(m[lower.tri(m)])
    }
    a <- block(ix)
    b <- block(iy)
    if (a <= 0 || b <= 0)
        return(rep(NA_real_, 4L))
    denom <- sqrt(a) * sqrt(b)
    h <- mean(mat[ix, iy, drop = FALSE]) / denom
    z <- scale(x, center = TRUE, scale = basis == "cor")
    scores <- .block_scores(z[, ix, drop = FALSE], z[, iy, drop = FALSE],
                            mat, ix, iy, basis == "cor")
    g <- c(-h / (2 * a), -h / (2 * b), 1 / denom)
    influence <- drop(scores %*% g)
    # Centering gives the fourth central moment minus the product of
    # second moments for covariances. Correlation scores already have mean 0.
    if (basis == "cov")
        influence <- influence - mean(influence)
    se <- sqrt(mean(influence^2) / nrow(x))
    if (!is.finite(se) || se <= .Machine$double.eps * max(1, abs(h)))
        return(c(h, NA_real_, NA_real_, NA_real_))
    margin <- stats::qnorm(0.5 + level / 200) * se
    c(h, se, h - margin, h + margin)
}

.estimate_pair <- function(x, p, basis, level, signed, threshold, compare) {
    out <- list(n = nrow(x), htmt2 = NA_real_, check = "Unavailable",
                htmt = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_,
                reason = "")
    fail <- function(why) { out$reason <- why; out }
    if (out$n < 3L)
        return(fail("Fewer than three complete observations for this pair."))
    s <- stats::cov(x)
    bad <- !is.finite(diag(s)) | diag(s) <= 0
    if (any(bad))
        return(fail(paste("Check constant or non-finite indicators:",
                          paste(colnames(x)[bad], collapse = ", "))))
    r <- stats::cov2cor(s)
    if (any(!is.finite(r)))
        return(fail("Cannot compute finite correlations. Check indicator scales."))
    ix <- seq_len(p)
    iy <- seq.int(p + 1L, ncol(x))
    within <- function(i) {
        m <- r[i, i, drop = FALSE]
        m[lower.tri(m)]
    }
    a <- within(ix)
    b <- within(iy)
    ab <- r[ix, iy, drop = FALSE]
    h2 <- .htmt2_value(a, b, ab, signed)
    issues <- character()
    if (is.finite(h2)) {
        out$htmt2 <- h2
        out$check <- if (abs(h2) < threshold) "Below" else "At or above"
    } else if (any(a <= 0) || any(b <= 0)) {
        issues <- "HTMT2 requires positive within-construct correlations. Check reverse coding."
    } else if (all(ab < 0)) {
        issues <- "All between-construct correlations are negative. Use the signed option only if intended."
    } else {
        issues <- "Zero or mixed-sign between-construct correlations preclude HTMT2. Check coding."
    }
    if (compare) {
        ci <- .htmt_interval(x, if (basis == "cor") r else s, ix, iy, basis, level)
        out[c("htmt", "se", "lower", "upper")] <- as.list(ci)
        if (!is.finite(ci[1])) {
            issues <- c(issues, "HTMT requires positive within-construct means.")
        } else {
            if (any(a <= 0) || any(b <= 0) || (any(ab > 0) && any(ab < 0)))
                issues <- c(issues, "Signed HTMT may mask cancellation.")
            if (!is.finite(ci[2]))
                issues <- c(issues, "The HTMT standard error is degenerate. No interval is shown.")
        }
    }
    out$reason <- paste(issues, collapse = " ")
    out
}

# Named list of unique indicator names, e.g. list(A = c("a1","a2"), B = ...).
assess_htmt <- function(data, constructs, basis = "cor", level = 95,
                        missing = "listwise", signed = FALSE, threshold = 0.90,
                        compare = TRUE) {
    if (!is.data.frame(data) && !is.matrix(data))
        stop("Supply a data frame or numeric matrix.")
    if (!is.list(constructs) || length(constructs) < 2L ||
        is.null(names(constructs)) || anyNA(names(constructs)) ||
        any(!nzchar(trimws(names(constructs)))) || anyDuplicated(trimws(names(constructs))))
        stop("Specify at least two distinct, non-empty construct names.")
    names(constructs) <- trimws(names(constructs))
    if (any(lengths(constructs) < 2L) ||
        !all(vapply(constructs, is.character, logical(1))))
        stop("Assign at least two indicators to each construct.")
    items <- unlist(constructs, use.names = FALSE)
    if (anyNA(items) || any(!nzchar(items)) || anyDuplicated(items))
        stop("Each indicator must appear only once across all constructs.")
    if (!all(items %in% colnames(data)) || anyDuplicated(colnames(data)))
        stop("Check missing or duplicate indicator names in the data.")
    if (!identical(basis, "cor") && !identical(basis, "cov"))
        stop("Choose correlations or covariances for HTMT.")
    if (!identical(missing, "listwise") && !identical(missing, "byPair"))
        stop("Select listwise or byPair for missing data.")
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level < 50 || level > 99.99)
        stop("The two-sided confidence level must be between 50 and 99.99 percent.")
    if (!is.numeric(threshold) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold <= 0 || threshold > 1)
        stop("Specify a reference value greater than zero and no larger than one.")
    if (!is.logical(signed) || !is.logical(compare) || length(signed) != 1L ||
        length(compare) != 1L || anyNA(c(signed, compare)))
        stop("The signed and compare options must be TRUE or FALSE.")
    raw <- as.data.frame(data[, items, drop = FALSE], optional = TRUE)
    if (!all(vapply(raw, is.numeric, logical(1))))
        stop("Only numeric indicators are supported. Check text and ordinal codes.")
    z <- as.matrix(raw)
    if (any(is.infinite(z)))
        stop("Replace infinite values with valid scores or missing values.")
    if (missing == "listwise")
        z <- z[stats::complete.cases(z), , drop = FALSE]
    k <- length(constructs)
    labels <- names(constructs)
    mat <- matrix(NA_real_, k, k, dimnames = list(labels, labels))
    diag(mat) <- 1
    pairs <- utils::combn(seq_len(k), 2L)
    rows <- vector("list", ncol(pairs))
    for (h in seq_len(ncol(pairs))) {
        i <- pairs[1L, h]
        j <- pairs[2L, h]
        x <- z[, c(constructs[[i]], constructs[[j]]), drop = FALSE]
        if (missing == "byPair")
            x <- x[stats::complete.cases(x), , drop = FALSE]
        result <- .estimate_pair(x, length(constructs[[i]]), basis, level,
                                 signed, threshold, compare)
        mat[i, j] <- mat[j, i] <- result$htmt2
        rows[[h]] <- data.frame(first = labels[i], second = labels[j],
                                result, stringsAsFactors = FALSE)
    }
    list(matrix = mat, pairs = do.call(rbind, rows), total = nrow(data),
         basis = basis, level = level, missing = missing,
         threshold = threshold, signed = signed)
}

# R CMD build can compress a CSV. jamovi installs it in plain text.
htmt2_example <- function() {
    path <- system.file("data", "HTMT2-example.csv", package = "HTMT2")
    if (!nzchar(path))
        path <- system.file("data", "HTMT2-example.csv.gz", package = "HTMT2",
                            mustWork = TRUE)
    utils::read.csv(path, check.names = FALSE)
}
