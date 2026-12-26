# HTMT2 for jamovi

Taskin Dirsehan · Jason Berger · Florian Schuberth

[Download the ready-to-run jamovi example](https://github.com/tdirsehan/HTMT2/raw/refs/heads/main/examples/HTMT2-example.omv) · [Download HTMT2 0.1.0 for macOS · Apple Silicon](https://github.com/tdirsehan/HTMT2/releases/download/v0.1.0/HTMT2_0.1.0_macos-arm64.jmo)

This development build was tested with jamovi 2.7.41 for Apple Silicon and its bundled R 4.5.0. The installer contains the analysis and simulated data. The six [research files](references/) are stored separately.

[Review the R source code](R/) · [Download the full repository as a ZIP](https://github.com/tdirsehan/HTMT2/archive/refs/heads/main.zip)

## Installation

1. Download the .jmo file above. In jamovi desktop, open Modules (+), then jamovi library and Side-load.
2. Choose the downloaded .jmo file. Open Analyses → Factor → Validity → Discriminant Validity (HTMT2).
3. Assign at least two distinct numeric indicators to each reflective construct. Click Add construct for further groups. Reverse-code items where appropriate before estimation.

This build is specific to the tested Mac setup. For another operating system, architecture or jamovi series, [build from source](#development). The module has not been submitted to the public jamovi library.

## Try the included example

If the module is already installed, open [HTMT2-example.omv](https://github.com/tdirsehan/HTMT2/raw/refs/heads/main/examples/HTMT2-example.omv) in jamovi. It contains the data, both indicator assignments, the analysis settings and results. Double-click the output to change the analysis.

To reproduce the example from scratch, open the data library and select HTMT2 → HTMT2 example, or open the [simulated CSV](data/HTMT2-example.csv). Use the first three variables (x11, x12, x13) for eta1 and the last three (x21, x22, x23) for eta2. There are 1,000 simulated observations. The model has a latent correlation of 0.70.

| HTMT input | HTMT2 | HTMT | SE of HTMT | Two-sided CI for HTMT |
| --- | ---: | ---: | ---: | --- |
| Pearson correlations, 95% | 0.700000 | 0.704123 | 0.038480 | [0.628704, 0.779542] |
| Sample covariances, 90% | 0.700000 | 0.709830 | 0.038109 | [0.647147, 0.772513] |

The first row uses the defaults. For the second row, change HTMT input to Sample covariances and set Confidence level to 90.

## Reading the output

- HTMT2 uses geometric means of Pearson correlations. Each unordered within-construct pair is used once, and the diagonal is excluded. Log means keep the calculation stable for long scales.
- The default follows Roemer et al. (2021), equation 3. All contributing correlations must be positive. An optional extension follows the supplied cSEM helpers for uniformly negative between-construct correlations and retains their sign. It still requires positive within-construct correlations. Mixed signs or zeros in a cross-block produce an unavailable HTMT2 with a diagnostic.
- The reference check compares the unrounded magnitude of HTMT2 to 0.85 or 0.90. The cutoff is descriptive. Estimates above one are retained.
- HTMT uses signed arithmetic means. Select Pearson correlations or sample covariances. Its separate table gives the standard error and two-sided asymptotic interval using the delta method. No HTMT2 confidence interval is reported. The asymptotic method assumes independent observations, finite fourth moments and adequate sample size. The two within-construct means must be positive.
- Missing data default to complete rows across all selected indicators. The alternative uses complete rows within each construct pair, preserving one sample for every moment in that pair. N is shown for each pair. Numeric ordinal codes are treated as scores. Polychoric correlations, survey weights and higher-order models are outside the analysis.
- Original HTMT, the absolute-indicator HTMT+ variant and HTMT2 differ. This package can coexist with Validity HTMT+.

## Development

The base R calculation and its numerical tests run without jamovi or cSEM from the repository root.

```r
source("R/estimates.R")
d <- read.csv("data/HTMT2-example.csv")
g <- list(eta1 = names(d)[1:3], eta2 = names(d)[4:6])
assess_htmt(d, g)$pairs
assess_htmt(d, g, basis = "cov", level = 90)$pairs
```

With desktop jamovi, R and jmvtools available, use the following commands. On macOS the build script reads the installed version from the application. If needed, set JAMOVI_HOME to the local installation directory. The compiler generates the R headers and the .jmo package.

```sh
Rscript --vanilla tests/core.R
Rscript --vanilla tools/build.R
```

To check a build on macOS from the repository root, run the tests using jamovi's own R runtime.

```sh
app=/Applications/jamovi.app/Contents
R_LIBS="$app/Resources/modules/base/R" \
  "$app/Frameworks/R.framework/Resources/bin/R" --vanilla --slave \
  -f tools/verify-jmo.R --args HTMT2_0.1.0.jmo
```

The numerical tests compare the calculation with a separately constructed moment covariance matrix and finite-difference gradient. They cover the example in Roemer et al. (2021), Figure 2, unequal blocks of two, three and five items, variable scales, missing observations, negative and invalid correlations. The integration tests inspect the actual jamovi output tables. See [validation details](VALIDATION.md).

## References

- [Comparison of Confidence Intervals for the Heterotrait–Monotrait Ratio of Correlations](references/articles/main.pdf). Supplied manuscript, section 2. Author and date are absent from the supplied title page.
- Henseler, J., Ringle, C. M., & Sarstedt, M. (2015). [A new criterion for assessing discriminant validity in variance-based structural equation modeling](https://doi.org/10.1007/s11747-014-0403-8). Journal of the Academy of Marketing Science, 43, 115–135.
- jamovi project. [Distributing modules](https://dev.jamovi.org/tutorial/tuts0111-distributing-modules).
- Roemer, E., Schuberth, F., & Henseler, J. (2021). [HTMT2 – an improved criterion for assessing discriminant validity in structural equation modeling](https://doi.org/10.1108/IMDS-02-2021-0082). Industrial Management & Data Systems, 121(12), 2637–2650.
- Steiger, J. H., & Hakstian, A. R. (1982). [The asymptotic distribution of elements of a correlation matrix](https://doi.org/10.1111/j.2044-8317.1982.tb00653.x). British Journal of Mathematical and Statistical Psychology, 35(2), 208–215.
