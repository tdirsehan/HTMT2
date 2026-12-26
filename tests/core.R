# Can also be run with base R from the source tree, without jamovi or lavaan.
if (file.exists("R/estimates.R")) {
    source("R/estimates.R")
    d <- read.csv("data/HTMT2-example.csv")
} else {
    library(HTMT2)
    d <- htmt2_example()
}
g <- list(eta1 = names(d)[1:3], eta2 = names(d)[4:6])
near <- function(x, y, tol = 1e-10) {
    stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
              max(abs(x-y)) < tol)
}
fails <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))

# Check the general implementation against a materialized covariance matrix
# of all unique moments and an independently computed numerical gradient.
dense <- function(x, p, basis, level) {
    x <- as.matrix(x)
    n <- nrow(x)
    r <- if (basis == "cor") cor(x) else cov(x)
    z <- scale(x, scale = basis == "cor")
    idx <- which(lower.tri(r), arr.ind = TRUE)
    i <- idx[, 1]
    j <- idx[, 2]
    a <- i <= p
    b <- j > p
    ab <- !a & !b
    theta <- r[idx]
    htmt <- function(v) mean(v[ab]) / sqrt(mean(v[a]) * mean(v[b]))
    val <- htmt(theta)
    step <- 1e-6
    grad <- vapply(seq_along(theta), function(k) {
        e <- numeric(length(theta))
        e[k] <- step
        (htmt(theta + e) - htmt(theta - e)) / (2 * step)
    }, numeric(1))
    products <- z[, i] * z[, j]
    if (basis == "cor") {
        adjustments <- sweep(z[, i]^2 + z[, j]^2, 2, theta / 2, "*")
        w <- products - adjustments
    } else {
        w <- scale(products, scale = FALSE)
    }
    omega <- crossprod(w) / n
    se <- sqrt(drop(t(grad) %*% omega %*% grad) / n)
    err <- qnorm(1 - (1 - level / 100) / 2) * se
    c(val, se, val - err, val + err)
}
check <- function(d, g, basis, level) {
    got <- assess_htmt(d, g, basis = basis, level = level)$pairs
    idx <- combn(seq_along(g), 2)
    stopifnot(nrow(got) == ncol(idx))
    for (k in seq_len(nrow(got))) {
        use <- g[idx[, k]]
        ref <- dense(d[, unlist(use)], length(use[[1]]), basis, level)
        near(unlist(got[k, c("htmt", "se", "lower", "upper")]), ref, 5e-9)
        r <- cor(d)
        gm <- function(v) prod(v)^(1/length(v))
        within <- function(s) {
            z <- r[s,s]
            gm(z[lower.tri(z)])
        }
        ref2 <- gm(r[use[[1]],use[[2]]]) / sqrt(prod(vapply(use, within, 0.0)))
        near(got$htmt2[k], ref2)
    }
}
for (basis in c("cor", "cov"))
    for (level in c(90, 95, 99)) check(d, g, basis, level)
p <- assess_htmt(d, g)$pairs
near(p$htmt2, 0.7)
near(p$htmt, 0.704123186340)
near(p$se, 0.038479642116)
stopifnot(p$n == 1000, p$check == "Below", !nzchar(p$reason))
cat("Two-factor example and dense delta-method checks passed.\n")

# Roemer et al. (2021), Figure 2, upper triangle and Equation 2.
r <- matrix(0.5, 6, 6)
r[1:3, 1:3] <- 0.7
r[4:6, 4:6] <- 0.4
diag(r) <- 1
implied <- function(s) {
    k <- nrow(s)
    x <- qr.Q(qr(contr.helmert(k + 1))) %*% chol(s) * sqrt(k)
    as.data.frame(x)
}
a <- implied(r)
names(a) <- names(d)
paper <- assess_htmt(a, g)$pairs
near(paper$htmt, 0.5/sqrt(0.7*0.4))
near(paper$htmt2, paper$htmt)
stopifnot(round(paper$htmt, 3) == 0.945, paper$check == "At or above")
cat("Roemer et al. numerical example passed.\n")

# Congeneric population with unequal numbers of indicators and loadings.
loads <- c(.45, .87, .91, .64, .57, .82, .56, .83, .71, .53)
sizes <- c(2L, 3L, 5L)
block <- rep(1:3, sizes)
latent <- matrix(c(1,.51,.87, .51,1,.64, .87,.64,1), 3, 3)
s <- outer(loads, loads) * latent[block, block]
diag(s) <- 1
u <- implied(s)
names(u) <- paste0("Item ", seq_len(10))
h <- split(names(u), block)
names(h) <- c("A", "B", "C")
near(assess_htmt(u,h)$matrix, latent)
stopifnot(assess_htmt(u,h,threshold=.85)$pairs$check[2] == "At or above",
          assess_htmt(u,h,threshold=.90)$pairs$check[2] == "Below")
u <- as.data.frame(sweep(as.matrix(u),2,seq(.4, 2.2, by=.2),"*"))
for (basis in c("cor","cov")) {
    check(u,h,basis,95)
    check(u,rev(h),basis,90)
}
near(assess_htmt(u,h)$matrix, latent)
cat("Unequal block sizes, scale changes, pair order and thresholds passed.\n")

# Negative cross-block correlations are only accepted on explicit request.
neg <- d
neg[4:6] <- -neg[4:6]
stopifnot(is.na(assess_htmt(neg,g)$pairs$htmt2))
ns <- assess_htmt(neg,g,signed=TRUE)$pairs
near(ns$htmt2, -0.7)
near(ns$htmt, -p$htmt)
near(ns$lower, -p$upper)
neg[4] <- -neg[4]
stopifnot(is.na(assess_htmt(neg,g,signed=TRUE)$pairs$htmt2))
zero <- d
zero[1] <- 4
stopifnot(is.na(assess_htmt(zero,g)$pairs$htmt2))
bad <- d
bad[1] <- Inf
fails(assess_htmt(bad,g))
fails(assess_htmt(d,list(A="x11",B=g[[2]])))
fails(assess_htmt(d,list(A=g[[1]],B=g[[1]])))
fails(assess_htmt(d,list(A=g[[1]],A=g[[2]])))
fails(assess_htmt(d,g,level=100))
fails(assess_htmt(d,g,threshold=0))
fails(assess_htmt(d,g,basis="wrong"))
stopifnot(assess_htmt(d[0,],g)$pairs$n == 0, is.na(assess_htmt(d[1:2,],g)$pairs$htmt2))
u[2:3,1] <- NA
u[1,10] <- NA
stopifnot(all(assess_htmt(u,h)$pairs$n == 8),
          all(assess_htmt(u,h,missing="byPair")$pairs$n == c(9,8,10)))
stopifnot(is.na(assess_htmt(d,g,compare=FALSE)$pairs$htmt))
cat("Signs, missing data and input validation passed.\n")
