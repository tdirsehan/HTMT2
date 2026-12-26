# Use the R shipped with jamovi and include jamovi's modules/base/R in R_LIBS.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, file.exists(args[1]))
loc <- tempfile("htmt2-check-")
dir.create(loc)
files <- utils::unzip(args[1], list = TRUE)$Name
stopifnot(all(c("HTMT2/jamovi.yaml", "HTMT2/jamovi-full.yaml", "HTMT2/ui/htmt2.js",
                "HTMT2/data/HTMT2-example.csv", "HTMT2/R/HTMT2/DESCRIPTION") %in% files),
          !any(grepl("references/|[.]pdf$|[.][.]/|^/", files)))
utils::unzip(args[1], exdir = loc)
lib <- file.path(loc,"HTMT2","R")
.libPaths(c(lib, .libPaths()))
stopifnot(normalizePath(find.package("HTMT2")) == normalizePath(file.path(lib,"HTMT2")))
stopifnot(identical(unname(tools::md5sum(file.path(loc, "HTMT2/data/HTMT2-example.csv"))),
                    unname(tools::md5sum("data/HTMT2-example.csv"))))
source("tests/integration.R")
print(r$screening$asDF)
print(r$inference$asDF)
print(s$inference$asDF)
cat("Archive verified under", R.version.string, "with jmvcore", as.character(packageVersion("jmvcore")), "\n")
