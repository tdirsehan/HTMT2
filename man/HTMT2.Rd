\name{assess_htmt}
\alias{assess_htmt}
\alias{htmt2}
\title{HTMT2 and asymptotic confidence intervals for HTMT}
\description{
Compares pairs of reflective constructs using geometric mean correlations
and the signed heterotrait-monotrait ratio. Only HTMT receives an interval.
}
\usage{
assess_htmt(data, constructs, basis = "cor", level = 95,
            missing = "listwise", signed = FALSE, threshold = 0.90,
            compare = TRUE)

htmt2(data,
      constructs = list(list(label = "Construct 1", vars = list()),
                        list(label = "Construct 2", vars = list())),
      threshold = "cutoff90", missing = "listwise", signed = FALSE,
      showHTMT = TRUE, basis = "cor", level = 95)
}
\arguments{
  \item{data}{A data frame with numeric indicators in columns. The core
  function also accepts numeric matrices.}
  \item{constructs}{For \code{assess_htmt}, a named list of character vectors.
  For \code{htmt2}, a list of lists containing \code{label} and \code{vars}.
  Each reflective construct needs at least two unique indicators.}
  \item{basis}{Use \code{"cor"} for signed Pearson HTMT or \code{"cov"} for
  covariance-based HTMT. HTMT2 always uses Pearson correlations.}
  \item{level}{Two-sided confidence level for HTMT in percent, 50 to 99.99.}
  \item{missing}{\code{"listwise"} for complete cases on all selected items,
  or \code{"byPair"} for complete cases on both constructs in each pair.}
  \item{signed}{Allow an all-negative between-construct block for HTMT2,
  returning a negative estimate. Within-construct correlations must be positive.}
  \item{threshold}{Descriptive cutoff for the magnitude of HTMT2.
  Use a number in (0, 1] for the core, and \code{"cutoff85"} or
  \code{"cutoff90"} for the jamovi wrapper.}
  \item{compare,showHTMT}{Include signed HTMT and its delta-method interval.}
}
\value{
\code{assess_htmt} returns a list with the HTMT2 matrix, a data frame of
pairwise results and settings. \code{htmt2} returns the jamovi results object.
}
\examples{
d <- htmt2_example()
g <- list(eta1 = names(d)[1:3], eta2 = names(d)[4:6])
assess_htmt(d, g)$pairs
}
\references{
Roemer, E., Schuberth, F., and Henseler, J. (2021).
HTMT2: An improved criterion for assessing discriminant validity in
structural equation modeling. \doi{10.1108/IMDS-02-2021-0082}.
}
