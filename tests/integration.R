# Test the actual generated jmvcore analysis, not a mock result object.
library(HTMT2)
d <- htmt2_example()
groups <- list(list(label = "eta1", vars = names(d)[1:3]),
               list(label = "eta2", vars = names(d)[4:6]))
assert_near <- function(actual, target)
    stopifnot(all(is.finite(actual)), max(abs(actual-target)) < 1e-9)
r <- htmt2(d, groups)
stopifnot(r$matrix$visible, !r$diagnostics$visible, r$inference$visible,
          nrow(r$matrix$asDF) == 2L, nrow(r$screening$asDF) == 1L,
          is.na(r$matrix$asDF$c2[1]) || r$matrix$asDF$c2[1] == "",
          r$screening$asDF$n == 1000L, r$screening$asDF$check == "Below")
assert_near(as.numeric(r$matrix$asDF$c1[2]), .7)
assert_near(r$screening$asDF$htmt2, .7)
assert_near(unlist(r$inference$asDF[c("htmt", "se", "lower", "upper")]),
            c(.704123186340,.038479642116,.628704473655,.779541899025))
s <- htmt2(d,groups,level=90,basis="cov")
assert_near(unlist(s$inference$asDF[c("htmt", "se", "lower", "upper")]),
            c(.709829616833,.038108533677,.647146656997,.772512576670))
assert_near(s$screening$asDF$htmt2, .7)
stopifnot(!htmt2(d,groups,showHTMT=FALSE)$inference$visible,
          htmt2(d)$guide$visible, htmt2(d,groups[1])$guide$visible,
          htmt2(d[0,],groups)$diagnostics$visible)
duplicated <- list(groups[[1]],list(label="eta2",vars=c("x11","x23")))
stopifnot(inherits(try(htmt2(d,duplicated),silent=TRUE),"try-error"))
d2 <- d
d2[1] <- 0
e <- htmt2(d2, groups)
stopifnot(e$diagnostics$visible, grepl("x11",e$diagnostics$asDF$reason))
d2 <- d
d2[4:6] <- -d2[4:6]
stopifnot(htmt2(d2,groups)$diagnostics$visible)
assert_near(htmt2(d2,groups,signed=TRUE)$screening$asDF$htmt2, -.7)
d3 <- d
d3[["new #1"]] <- d$x11 + d$x21
d3[["new #2"]] <- d$x12 + d$x22
d3[1:12,8] <- NA
three <- c(groups, list(list(label="Üçüncü", vars=names(d3)[7:8])))
result <- htmt2(d3, three, missing="byPair", threshold="cutoff85")
stopifnot(nrow(result$matrix$asDF)==3, nrow(result$inference$asDF)==3,
          all(result$screening$asDF$n == c(1000,988,988)),
          all(htmt2(d3, three)$screening$asDF$n == 988),
          result$matrix$asDF$construct[3]=="Üçüncü")
d4 <- d
d4$x11 <- cut(d$x11, breaks=5)
attr(d4$x11,"values") <- c(0,2,3,7,10)
x <- htmt2(d4, groups)$screening$asDF$htmt2
d4$x11 <- c(0,2,3,7,10)[as.integer(d4$x11)]
assert_near(x, htmt2(d4,groups)$screening$asDF$htmt2)
cat("jamovi result tables, defaults, input diagnostics and numeric ordinal conversion passed.\n")
