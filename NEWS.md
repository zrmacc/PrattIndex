# PrattIndex 0.0.7

* Compute saddlepoint eigenvalues and squared linear coefficients analytically in `PrattTest()`, `PrattIFTest()`, and `PrattTestSS()`.
* Preserve small nonzero eigenvalues and handle exact cancellation of the quadratic term in the Gaussian reference.
* Add regression tests for singular covariance matrices, the pairing of linear and quadratic coefficients, and invariance to outcome scaling.

# PrattIndex 0.0.6

* Evaluate log-scale Wald tails directly to preserve finite results when ordinary probabilities underflow.
* Hoist constant matrix products out of the influence-function loop.

# PrattIndex 0.0.5

## Saddlepoint reference

- `PrattTest()` and `PrattIFTest()` with `method = "Saddle"` or `"Both"` now
  use the joint Gaussian Taylor reference
  `T_N = (c0/s_Y^2) D_beta + D_beta D_gamma / s_Y^2 - c0 D_beta D_s / s_Y^4`
  in the estimated coefficient, covariance `Cov(Y, X_j)`, and outcome
  variance, for all G, E, and H rows. The previous frozen-covariance,
  coefficient-only reference omitted the variability of the estimated
  covariance driven by main effects and gave the wrong singular limit at
  `c0 = 0`. For example, the correct weights are (1.1151, -0.4484) rather than
  (0.9107, -0.2440) in the Study 1 second-order design.
- Plug-in choices are isolated in `.PrattJointPlugin()`: `c0` and the joint
  influence-function covariance are estimated under the reduced model (the
  empirical covariance of reduced-model influence scores), the observed
  outcome variance is used, and the `D_s` term is retained.
- Two-sided saddlepoint p-values are twice the smaller fitted tail. Both
  Lugannani--Rice tails are computed directly, including on the log scale.
- `kappa`, `se`, `chisq`, and Wald p-values are unchanged.
- `.PrattSaddleH()` now requires individual-level `y`, `g`, and `e`. The
  frozen reference remains available as `.PrattSaddleQuadratic()` and is still
  used by `PrattTestSS(method = "Saddle")`, which lacks the fourth moments the
  joint reference needs.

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
