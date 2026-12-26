# Example: HTMT with asymptotic confidence interval

library(lavaan)
source("HTMT_MC_sim.R")

pop_model <- "
  eta1 =~ 0.9*x11 + 0.8*x12 + 0.6*x13
  eta2 =~ 0.9*x21 + 0.7*x22 + 0.6*x23
  eta1 ~~ 0.7*eta2
"

set.seed(42)
data <- simulateData(pop_model, sample.nobs = 1000, empirical = TRUE)

HTMT(data, use_cor = TRUE, nindicator = 3)    # based on correlations
HTMT(data, use_cor = FALSE, nindicator = 3)   # based on covariances

# alpha is two-sided: 0.10 gives the 90% CI (covariance-based)
HTMTDM(data, nindicator = 3, alpha = 0.10)
