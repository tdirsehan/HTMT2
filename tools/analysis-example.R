# Run using the R, jmvcore, RProtoBuf and jmvReadWrite bundled with jamovi.
# The built module's R directory must be on .libPaths().
library(HTMT2)
library(jmvReadWrite)
data <- htmt2_example()
groups <- list(list(label = "eta1", vars = names(data)[1:3]),
               list(label = "eta2", vars = names(data)[4:6]))
settings <- list(constructs = groups, threshold = "cutoff90", missing = "listwise",
                 signed = FALSE, showHTMT = TRUE, basis = "cor", level = 95)
params <- jmvReadWrite:::var2PB(settings)$c
run <- function(frame, pb) {
    opts <- htmt2Options$new()
    opts$fromProtoBuf(pb)
    a <- htmt2Class$new(opts, data = frame, analysisId = 2L, revision = 1L)
    a$run()
    a
}
a <- run(data, params)
out <- a$asProtoBuf(final = TRUE, includeState = FALSE)
stopifnot(out$ns == "HTMT2",out$name == "htmt2",length(out$options$names) == 7L)
attr(data, "protobuf") <- list("02 htmt2/analysis" = out)
x <- a$results$inference$asDF
attr(data, "HTML") <- c(
    '<!DOCTYPE html><html lang="en"><head><meta charset="UTF-8"><title>HTMT2 example</title>',
    '<style>body{margin:32px;font:15px/1.5 Helvetica,Arial,sans-serif;color:#182b3d}',
    'h1,h2{color:#245a92}h2{font-size:18px;margin-top:26px}table{border-collapse:collapse}',
    'td,th{padding:7px 14px;text-align:right;border-bottom:1px solid #abc}th{background:#eef4fa}</style>',
    '</head><body><h1>Discriminant Validity (HTMT2)</h1>',
    '<p>Simulated data, N = 1,000. Two reflective constructs with three indicators each.</p>',
    '<h2>HTMT2</h2><table><tr><th>Construct A</th><th>Construct B</th><th>HTMT2</th><th>Reference</th></tr>',
    sprintf('<tr><td>eta1</td><td>eta2</td><td>%.3f</td><td>0.90</td></tr></table>',a$results$screening$asDF$htmt2),
    '<h2>HTMT and 95% asymptotic confidence interval</h2>',
    '<table><tr><th>HTMT</th><th>SE</th><th>Lower</th><th>Upper</th></tr>',
    sprintf('<tr><td>%.4f</td><td>%.4f</td><td>%.4f</td><td>%.4f</td></tr></table>',x$htmt,x$se,x$lower,x$upper),
    '<p>Pearson correlations. The interval applies to HTMT only.</p>',
    '<p>HTMT2 0.1.0 · Taskin Dirsehan, Jason Berger and Florian Schuberth</p></body></html>')
dir.create("examples", showWarnings = FALSE)
path <- file.path("examples", "HTMT2-example.omv")
write_omv(data, path, wrtPtB=TRUE, frcWrt=TRUE)
# Reopen the archive and re-run the saved options against the restored columns.
restored <- read_omv(path, getSyn = TRUE, getHTM = TRUE)
pb <- attr(restored,"protobuf")[[1]]
stopifnot(pb$ns == "HTMT2", pb$name == "htmt2",
          identical(names(restored),names(data)), nrow(restored)==1000L)
r <- run(restored, pb$options)
stopifnot(abs(r$results$screening$asDF$htmt2 - 0.7) < 1e-10,
          abs(r$results$inference$asDF$htmt - x$htmt) < 1e-10,
          max(abs(r$results$inference$asDF$lower - x$lower)) < 1e-10,
          max(abs(r$results$inference$asDF$upper - x$upper)) < 1e-10)
print(r$results$screening$asDF)
print(r$results$inference$asDF)
