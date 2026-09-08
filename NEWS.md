# PrattIndex 0.0.4.9000

## Association testing

- Added `method = "Both"` to `PrattTest()`, `PrattIFTest()`, and
  `PrattTestSS()`. Wald results remain in `pval` and `log10pval`; saddlepoint
  results are returned in `pval_saddle` and `log10pval_saddle`.
- Documented Wald, saddlepoint, summary-statistic, and strict-null association
  tests in a new package vignette, including the distinction between the
  composite Pratt null and the ordinary interaction-coefficient null.
- Clarified that summary-statistic tests require joint-model coefficients,
  assume gene--environment independence, and use coefficient-based delta
  standard errors with predictor moments treated as plug-ins.

## Robustness and validation

- Fixed the closed-form interaction saddlepoint helper at the exact rank-one
  boundary, where the negative quadratic eigenvalue is zero and the CGF has
  no finite lower endpoint.
- Added clear validation for individual-level vector type, length, finiteness,
  sample size, and phenotype variance.
- Reject rank-deficient or numerically singular OLS designs instead of silently
  accepting an approximate solution.
- Validate genotype moments, MAF, sample size, and variance inputs for
  summary-statistic tests.
- Reject summary-statistic configurations that imply non-positive residual
  variance.
- Updated and extended unit tests for the current output schema, combined
  Wald/saddlepoint results, and malformed inputs.

## Data generation and documentation

- Added optional population standardization of binomial genotype dosage through
  `standardize_g` in `GenCovar()` and `GenData()`.
- Expanded the package description and README with interpretation, coding, and
  current model limitations.
- Added an agent-facing workspace guide and a detailed record of completed
  development, simulations, calibration findings, and open research questions.
