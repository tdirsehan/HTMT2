# HTMT2 0.1.0 validation

The development build uses jamovi 2.7.41 for macOS arm64, R 4.5.0, jmvcore 2.7.35 and jmvtools 28.3. The independent R package check used R 4.4.1 and jmvcore 2.4.7. The supplied R examples were used to specify a new simulation with lavaan 0.6-18. No respondent data were used.

## Numerical checks

| Check | Observed result |
| --- | --- |
| Figure 2 and equation 2 in Roemer et al. (2021) | HTMT rounds to 0.945. HTMT2 has the same value for this equal-correlation example. |
| Two-factor empirical simulation, seed 42 | HTMT2 = 0.700000. The expected value is 0.70. |
| Two, three and five indicators with heterogeneous loadings | The three HTMT2 estimates recover the imposed correlations 0.51, 0.87 and 0.64. |
| Correlation and covariance HTMT | Standard errors and CI limits agree with an independent numerical gradient and a full moment covariance matrix within 5 × 10⁻⁹ on the tested data. |
| Jamovi archive | The packaged R implementation reproduces both sets of estimates in the README. It also passes tests for empty selections, missing values, duplicated items, constant indicators, numeric ordinal conversion and negative correlations. |
| R CMD check without PDF manual or vignettes | Status OK. |

## Installation and saved example

The GitHub release was downloaded and its SHA-256 digest was compared to the tested file. The archive contents matched the local installation on macOS. The integration tests passed when loading HTMT2 from the installed user module directory.

The [saved jamovi analysis](examples/HTMT2-example.omv) was created using the installed module, jmvcore and jmvReadWrite. In a round-trip test, all six variables and 1,000 rows were read back. The saved options were used to rerun the analysis with identical HTMT2, HTMT and confidence limits within 10⁻¹⁰. The procedure is in [tools/analysis-example.R](tools/analysis-example.R).

## Calculation details

For two item sets A and B, let a and b be the arithmetic means of the unique within-set moments and c the mean across sets. Then h = c / √(ab). The gradient with respect to (a, b, c) is (−h/(2a), −h/(2b), 1/√(ab)). Each average weights its contributing moments equally.

With covariances, the module evaluates the sample covariances using n − 1 and the empirical central moments using n, matching the convention of the supplied Monte Carlo helpers. With correlations, it uses sample-standardized indicators, consistent with R's scale function. The score for correlation ij is zᵢzⱼ − rᵢⱼ(zᵢ² + zⱼ²)/2. The projected scores give the same quadratic form as the explicit covariance matrix, without storing a matrix of all pairs of moments. No normal-theory shortcut or clipping of CI limits is used.

The comparisons use independent numerical calculations. They do not claim a run of an unreleased cSEM package or a new Monte Carlo coverage study. The reference Monte Carlo gradient is hard-coded for two three-item constructs. The module uses actual block sizes. The included tests of other block sizes are separate numerical checks.

## Integrity

The SHA-256 digest of HTMT2_0.1.0_macos-arm64.jmo is `6be6c0d525b5850116cc16595a1dd3708faeadf691ac431280b2bed990fc2b02`. Rebuilding changes the archive timestamp. Checksums for the six original inputs are recorded separately in [references/SHA256SUMS](references/SHA256SUMS).
