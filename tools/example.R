# Reproduce the model and seed in the two supplied examples.
# Run from the repository root. Only data generation needs lavaan.
suppressPackageStartupMessages(library(lavaan))
model <- "
  eta1 =~ 0.9*x11 + 0.8*x12 + 0.6*x13
  eta2 =~ 0.9*x21 + 0.7*x22 + 0.6*x23
  eta1 ~~ 0.7*eta2
"
set.seed(42)
d <- simulateData(model, sample.nobs = 1000, empirical = TRUE)
write.csv(d, file = "data/HTMT2-example.csv", row.names = FALSE, quote = FALSE)
