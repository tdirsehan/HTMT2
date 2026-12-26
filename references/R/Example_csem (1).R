# Example for csem code

#install.packages("cSEM")
#install.packages("lavaan")

library(lavaan)
library(cSEM)

# Simulate data
pop_model <- "
  eta1 =~ 0.9*x11 + 0.8*x12 + 0.6*x13
  eta2 =~ 0.9*x21 + 0.7*x22 + 0.6*x23
  eta1 ~~ 0.7*eta2
"
set.seed(42)
data <- simulateData(pop_model, sample.nobs = 1000, empirical = TRUE)

est_model <- "
  eta1 =~ x11 + x12 + x13
  eta2 =~ x21 + x22 + x23
  eta2 ~ eta1
"

res <- csem(.data = data, .model = est_model)

# HTMT with asymptotic (delta method)

htmt <- calculateHTMT(
  .object    = res,
  .type_htmt = "htmt",
  .inference = "asymptotic",
  .alpha     = 0.05,
  .absolute  = FALSE
)

htmt$htmts            # lower triangle: HTMT, upper triangle: upper CI limit
htmt$quantiles[, 2]   # lower and upper CI limit for the pair eta1 - eta2

# HTMT2

htmt2 <- calculateHTMT(
  .object    = res,
  .type_htmt = "htmt2",
  .inference = "none",
  .absolute  = FALSE
)

htmt2$htmts           # lower triangle: HTMT2

