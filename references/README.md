# Research materials

These six files are the unmodified research inputs. The jamovi installer contains the module and a simulated dataset. It excludes the papers and the reference scripts.

## Articles

- [Comparison of Confidence Intervals for the Heterotrait–Monotrait Ratio of Correlations](articles/main.pdf). Supplied manuscript. Its title page gives no author or publication date. Section 2, equations 1 and 4 to 7, defines HTMT and the covariance-based asymptotic interval. Keep this manuscript private unless distribution has been cleared.
- [Roemer, E., Schuberth, F., & Henseler, J. (2021)](articles/Roemer2021.pdf). HTMT2 – an improved criterion for assessing discriminant validity in structural equation modeling. Industrial Management & Data Systems, 121(12), 2637–2650. [DOI](https://doi.org/10.1108/IMDS-02-2021-0082). © Ellen Roemer, Florian Schuberth and Jörg Henseler. Published by Emerald Publishing Limited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Unchanged.

## Reference scripts

| File | Purpose |
| --- | --- |
| [Example_csem (1).R](R/Example_csem%20%281%29.R) | Two-factor simulation, correlation-based HTMT inference and HTMT2 |
| [Example_MC_sim.R](R/Example_MC_sim.R) | Two-factor simulation and a 90% interval using covariances |
| [HTMT_functions_in_csem.R](R/HTMT_functions_in_csem.R) | HTMT and HTMT2 helpers, correlation covariance matrix and asymptotic SE |
| [HTMT_MC_sim.R](R/HTMT_MC_sim.R) | Covariance-based delta method with a gradient specific to two blocks of three indicators |

The cSEM example expects a version supporting the asymptotic option. The packaged analysis does not require cSEM. The script [tools/example.R](../tools/example.R) regenerates the simulated dataset with lavaan. The simulation can differ at the observation level between R or linear algebra library versions.

The software license in DESCRIPTION applies to the new module code. The archived materials retain their original terms. Verify the copies from the repository root with `shasum -a 256 -c references/SHA256SUMS`.
