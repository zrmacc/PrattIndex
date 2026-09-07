
## Description

This package estimates and tests the Pratt contributions of genotype
$G$, environment $E$, and their interaction $H = G \times E$ in a linear
model. See the [association-test
vignette](vignettes/association-tests.Rmd) for the estimand, complete
test inventory, assumptions, output contract, and GWAS-use limitations.

## Installation

``` r
remotes::install_github("zrmacc/PrattIndex", build_vignettes = TRUE)
```

## Simulate data

Simulates data with a phenotype $Y$ that depends on 3 factors: genotype
$G$, environment $E$, and the gene-by-environment interaction
$H = G \times E$. The phenotype is generated from the model: $$
Y = G\beta_{G} + E\beta_{E} + H\beta_{H} + \epsilon,
$$ where $\epsilon$ is normally distributed with mean 0 and variance
$\sigma_{\epsilon}^{2}$.

``` r
set.seed(101)
data <- PrattIndex::GenData(
  n = 1e3,
  beta_g = 0.5,
  beta_e = 0.5,
  beta_h = 0.5,
  var_resid = 0.5
)
head(data)
```

    ##   g           e          h           y
    ## 1 0 -1.27235813  0.0000000 -0.60459127
    ## 2 0 -0.66307158  0.0000000  0.07030683
    ## 3 1 -0.29654313 -0.2965431 -0.23086574
    ## 4 1 -0.57396643 -0.5739664  0.32733142
    ## 5 0 -0.02617408  0.0000000  0.11470254
    ## 6 0  0.25972722  0.0000000 -2.18571720

## Pratt test

The function `PrattTest` estimates the Pratt indices for $G$, $E$, and
$H = G \times E$, calculates standard errors using the empirical
influence function, and computes two-sided p-values against
$H_{0}: \kappa = 0$. By default these p-values use Wald tests. Set
`method = "Saddle"` to replace the p-values with Lugannani–Rice
saddlepoint approximations, or `method = "Both"` to retain Wald p-values
and append saddlepoint p-values in separate columns.

``` r
# Run the Pratt index test for interaction.
result <- PrattIndex::PrattTest(y = data$y, g = data$g, e = data$e)

# Here we expect a significant result because beta_h != 0.
show(result)
```

    ##   term method      kappa         se     chisq         pval log10pval
    ## 1    G   Wald 0.07195285 0.01184759  36.88380 1.253833e-09  -8.90176
    ## 2    E   Wald 0.36145429 0.02264090 254.87051 2.252503e-57 -56.64733
    ## 3    H   Wald 0.16958181 0.01853812  83.68107 5.813937e-20 -19.23553

In the output,

- `term` specifies the coefficient for which the Pratt index is being
  estimated.

- `kappa` is the estimated Pratt index and `se` its standard error.

- `chisq = (kappa/se)^2` is the $\chi^2$ statistic, `pval` the
  corresponding two-sided p-value, and `log10pval` its base-10
  logarithm.

The interaction Pratt null is composite because
$\kappa_H = \beta_H\operatorname{Cov}(Y,H)/\operatorname{Var}(Y)$. It is
not identical to the ordinary regression null $\beta_H = 0$ at
covariance cancellation points. Wald is the maintained default;
completed simulations show that saddlepoint inference improves the most
severe near-degenerate cell but is not uniformly better calibrated in
regular cells.

## Pratt test from summary statistics

`PrattTestSS` performs tests of $H_{0}: \kappa = 0$ for the Pratt
indices of $G$, $E$, and $H$ starting from summary statistics. By
default it uses Wald tests; `method = "Saddle"` replaces their p-values
and `method = "Both"` returns both versions. The required inputs are:

1.  The joint-model coefficients $\hat{\beta}_G$, $\hat{\beta}_E$,
    $\hat{\beta}_H$.
2.  The mean and variance of the variant $G$.
3.  The mean and variance of the environment $E$.
4.  The marginal variance of $Y$.

``` r
# 1. Fit joint model and extract coefficients
fit <- lm(y ~ g + e + I(g * e), data = data)
bg  <- unname(coef(fit)["g"])
be  <- unname(coef(fit)["e"])
bh  <- unname(coef(fit)["I(g * e)"])

# 2. Summary statistics required by PrattTestSS
var_y  <- var(data$y)
mu_g   <- mean(data$g)
var_g  <- var(data$g)
mean_e <- mean(data$e)
var_e  <- var(data$e)

# 3. Run the test from summary statistics
result_ss <- PrattIndex::PrattTestSS(
  n = nrow(data),
  bg = bg,
  be = be,
  bh = bh,
  mu_g = mu_g,
  var_g = var_g,
  mean_e = mean_e,
  var_e = var_e,
  var_y = var_y
)
show(result_ss)
```

    ##   term method      kappa         se     chisq         pval  log10pval
    ## 1    G   Wald 0.06608985 0.01046576  39.87753 2.703963e-10  -9.567999
    ## 2    E   Wald 0.35569628 0.02698061 173.80218 1.093415e-39 -38.961215
    ## 3    H   Wald 0.16391260 0.02028920  65.26719 6.540135e-16 -15.184413

``` r
# Saddlepoint-based p-value calculation.
result_ss_saddle <- PrattIndex::PrattTestSS(
  n = nrow(data),
  bg = bg,
  be = be,
  bh = bh,
  mu_g = mu_g,
  var_g = var_g,
  mean_e = mean_e,
  var_e = var_e,
  var_y = var_y,
  method = "Saddle"
)
show(result_ss_saddle)
```

    ##   term method      kappa         se     chisq         pval log10pval
    ## 1    G Saddle 0.06608985 0.01046576  39.87753 4.578146e-36 -35.33931
    ## 2    E Saddle 0.35569628 0.02698061 173.80218 1.358194e-82 -81.86704
    ## 3    H Saddle 0.16391260 0.02028920  65.26719 5.265710e-25 -24.27854

#### Notes

- In order to minimize the number of inputs required, `PrattTestSS`
  makes the assumption that $G$ and $E$ are independent when
  reconstructing the covariance of $(G, E, H)$ from summary statistics.
  This applies to both Wald and saddlepoint p-values from summary
  statistics. The test starting from individual-level data uses the
  empirical covariance matrix and does not assume $G \perp E$.

- Minor allele frequency can be provided in place of the mean and
  variance of $G$. If provided, the mean and variance are calculated as
  `mu_g <- 2 * maf` and `var_g <- 2 * maf * (1 - maf)`.

- Coefficients must come from the joint model containing $G$, $E$, and
  $G\times E$; marginal GWAS coefficients are not interchangeable.
  Predictor moments must use the same coding and scaling as those
  coefficients.

- The installed inference model is OLS for a quantitative phenotype. The
  data generator can create a binary phenotype, but the package does not
  currently implement logistic or probit association inference.
