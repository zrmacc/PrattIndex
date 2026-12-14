# ------------------------------------------------------------------------------
# PrattIndex, PrattTest, PrattIFTest, PrattTestSS
# ------------------------------------------------------------------------------

local_edition(2)

test_that("PrattIndex returns expected structure", {
  set.seed(1)
  df <- GenData(n = 200, beta_h = 0, var_resid = 1)
  out <- PrattIndex(y = df$y, g = df$g, e = df$e)
  expect_named(out, c(
    "beta", "beta_null", "cov_xx", "cov_xx_inv", "kappa", "grad_kappa",
    "n", "var_beta", "var_beta_null", "var_kappa", "var_resid",
    "var_resid_null", "var_y"
  ))
  expect_equal(nrow(out$beta), 3L)
  expect_equal(rownames(out$beta), c("G", "E", "H"))
  expect_equal(length(out$kappa), 3L)
  expect_equal(out$n, 200L)
  expect_true(all(dim(out$cov_xx) == c(3L, 3L)))
})

test_that("PrattTest returns data.frame with expected columns", {
  set.seed(2)
  df <- GenData(n = 300, beta_h = 0)
  out <- PrattTest(df$y, df$g, df$e)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("term", "method", "kappa", "se", "chisq", "pval", "log10pval"))
  expect_equal(nrow(out), 3L)
  expect_equal(out$term, c("G", "E", "H"))
  expect_equal(out$method, rep("Wald", 3L))
  expect_gt(min(out$se), 0)
})

test_that("PrattTest matches PrattIFTest default", {
  set.seed(23)
  df <- GenData(n = 1000, beta_g = 0.2, beta_e = 0.3, beta_h = 0.1, var_resid = 1)
  out <- PrattTest(df$y, df$g, df$e)
  out_if <- PrattIFTest(df$y, df$g, df$e)
  expect_equal(out, out_if)
})

test_that("PrattTest(method='Saddle') updates all p-values and preserves Wald summaries", {
  set.seed(24)
  df <- GenData(n = 900, beta_h = 0, var_resid = 1)
  wald <- PrattTest(df$y, df$g, df$e, method = "Wald")
  sadd <- PrattTest(df$y, df$g, df$e, method = "Saddle")
  expect_equal(as.character(sadd$method), rep("Saddle", 3L))
  expect_equal(wald$kappa, sadd$kappa)
  expect_equal(wald$se, sadd$se)
  expect_equal(wald$chisq, sadd$chisq)
  expect_true(all(is.finite(sadd$pval)))
  expect_true(all(sadd$pval >= 0 & sadd$pval <= 1))
})
test_that("PrattTest under null gives kappa_H near zero", {
  set.seed(3)
  df <- GenData(n = 2000, beta_g = 0.05, beta_e = 0.1, beta_h = 0, var_resid = 1)
  out <- PrattTest(df$y, df$g, df$e)
  h <- out[out$term == "H", , drop = FALSE]
  expect_lt(abs(h$kappa), 0.05)
})

# ------------------------------------------------------------------------------
# PrattTestSS (summary-statistic Pratt test; delta/Wald)
# ------------------------------------------------------------------------------

test_that("PrattTestSS returns expected structure", {
  out <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0,
    var_y = 2,
    maf = 0.3,
    mean_e = 0,
    var_e = 1
  )
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3L)
  expect_equal(out$term, c("G", "E", "H"))
  expect_equal(out$method, rep("Wald", 3L))
  expect_named(out, c("term", "method", "kappa", "se", "chisq", "pval", "log10pval"))
})

test_that("PrattTestSS with bh=0 gives kappa_H=0 and pval_H=1", {
  out <- PrattTestSS(
    n = 500,
    bg = 0.1,
    be = 0.2,
    bh = 0,
    var_y = 2,
    maf = 0.25,
    mean_e = 0,
    var_e = 1
  )
  h <- out[out$term == "H", , drop = FALSE]
  expect_equal(h$kappa, 0)
  expect_gt(h$se, 0)
  expect_equal(h$pval, 1)
})

test_that("PrattTestSS kappa_H matches PrattIndex from same data", {
  set.seed(4)
  df <- GenData(n = 500, beta_g = 0.1, beta_e = 0.2, beta_h = 0.15, var_resid = 1)
  fit <- lm(y ~ g + e + I(g * e), data = df)
  bg <- unname(coef(fit)["g"])
  be <- unname(coef(fit)["e"])
  bh <- unname(coef(fit)["I(g * e)"])
  pi_full <- PrattIndex(df$y, df$g, df$e)
  kappa_h_full <- as.numeric(pi_full$kappa[3])
  out_ss <- PrattTestSS(
    n = nrow(df), bg = bg, be = be, bh = bh,
    var_y = var(df$y), maf = mean(df$g) / 2,
    mean_e = mean(df$e), var_e = var(df$e)
  )
  # Summary-statistic kappa_H matches full-data (sample vs population moments => relax tolerance)
  h <- out_ss[out_ss$term == "H", , drop = FALSE]
  expect_true(isTRUE(all.equal(h$kappa, kappa_h_full, tolerance = 0.02)))
})

test_that("PrattTestSS maf vs (mu_g, var_g) inputs are numerically equivalent", {
  out_maf <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.05,
    var_y = 2,
    maf = 0.3,
    mean_e = 0,
    var_e = 1
  )

  mu_g <- 2 * 0.3
  var_g <- 2 * 0.3 * (1 - 0.3)
  out_mom <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.05,
    var_y = 2,
    mu_g = mu_g,
    var_g = var_g,
    mean_e = 0,
    var_e = 1
  )

  expect_equal(out_maf, out_mom)
})

test_that("PrattTestSS Saddle aligns with PrattTest Saddle under GenData at large N", {
  set.seed(61)
  n <- 4000
  df <- GenData(n = n, beta_g = 0.09, beta_e = -0.04, beta_h = 0, var_resid = 1)
  pi_fit <- PrattIndex(df$y, df$g, df$e)
  ind <- PrattTest(df$y, df$g, df$e, method = "Saddle")
  bg <- unname(pi_fit$beta[1, 1])
  be <- unname(pi_fit$beta[2, 1])
  bh <- unname(pi_fit$beta[3, 1])
  out_ss <- PrattTestSS(
    n = nrow(df),
    bg = bg,
    be = be,
    bh = bh,
    var_y = as.numeric(pi_fit$var_y),
    mu_g = mean(df$g),
    var_g = stats::var(df$g),
    mean_e = mean(df$e),
    var_e = stats::var(df$e),
    method = "Saddle"
  )
  p_ind <- ind$pval[ind$term == "H"]
  p_ss <- out_ss$pval[out_ss$term == "H"]
  expect_lt(abs(as.numeric(p_ind) - as.numeric(p_ss)), 0.035)
})

test_that("PrattTestSS Saddle updates all p-values and preserves Wald summaries", {
  wald <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.05,
    var_y = 2,
    maf = 0.3,
    mean_e = 0,
    var_e = 1,
    method = "Wald"
  )
  sadd <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.05,
    var_y = 2,
    maf = 0.3,
    mean_e = 0,
    var_e = 1,
    method = "Saddle"
  )

  expect_equal(as.character(sadd$method), rep("Saddle", 3L))
  expect_equal(wald$kappa, sadd$kappa)
  expect_equal(wald$se, sadd$se)
  expect_equal(wald$chisq, sadd$chisq)
  expect_true(all(is.finite(sadd$pval)))
  expect_true(all(sadd$pval >= 0 & sadd$pval <= 1))
})

test_that("PrattTestSS frozen-Sigma H-row saddlepoint matches its closed forms", {
  n <- 4000
  ss <- getFromNamespace(".PrattSSMomentsIndep", ns = "PrattIndex")(
    n = n,
    bg = 0.09,
    be = -0.04,
    bh = 0.001,
    var_y = 2,
    mu_g = 0.5,
    sigma_gg = 0.375,
    mean_e = 3,
    var_e = 1
  )
  stub <- ss$saddle_stub

  sad_generic <- getFromNamespace(".PrattSaddleQuadratic", ns = "PrattIndex")(
    results = stub,
    row_index = 3L
  )

  # Closed forms of Development/notes/saddlepoint.tex for the H row.
  sigma_h_given_ge <- 1 / stub$cov_xx_inv[3, 3]
  r <- sqrt(stub$cov_xx[3, 3] / sigma_h_given_ge)
  alpha_prefactor <- stub$var_resid / (2 * n * stub$var_y)
  alpha_closed <- alpha_prefactor * c(1 + r, 1 - r)
  c_0 <- sum(stub$cov_xx[3, 1:2] * stub$beta_null)
  nu_prefactor <- (c_0^2 * stub$var_resid) /
    (2 * n * stub$var_y^2 * sigma_h_given_ge)
  nu_sq_closed <- nu_prefactor * c(1 + 1 / r, 1 - 1 / r)

  nonzero <- abs(sad_generic$alpha) > 1e-12 * max(abs(sad_generic$alpha))
  expect_equal(sort(sad_generic$alpha[nonzero]), sort(alpha_closed), tolerance = 1e-8)
  expect_equal(sad_generic$c_0, c_0, tolerance = 1e-10)
  expect_equal(sad_generic$nu_sq[c(1L, 3L)], nu_sq_closed, tolerance = 1e-10)
  expect_identical(sad_generic$nu_sq[[2L]], 0)

  public <- PrattTestSS(
    n = n,
    bg = 0.09,
    be = -0.04,
    bh = 0.001,
    var_y = 2,
    mu_g = 0.5,
    var_g = 0.375,
    mean_e = 3,
    var_e = 1,
    method = "Saddle"
  )
  expect_equal(public$pval[public$term == "H"], sad_generic$pval)
})

test_that("Frozen-Sigma H-row saddlepoint handles the exact rank-one boundary", {
  ss <- getFromNamespace(".PrattSSMomentsIndep", ns = "PrattIndex")(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.01,
    var_y = 2,
    mu_g = 0,
    sigma_gg = 1,
    mean_e = 0,
    var_e = 1
  )

  sad_generic <- getFromNamespace(".PrattSaddleQuadratic", ns = "PrattIndex")(
    results = ss$saddle_stub,
    row_index = 3L
  )
  public <- PrattTestSS(
    n = 1000,
    bg = 0.1,
    be = 0.2,
    bh = 0.01,
    var_y = 2,
    mu_g = 0,
    var_g = 1,
    mean_e = 0,
    var_e = 1,
    method = "Saddle"
  )

  # With mu_g = mean_e = 0, r = 1 and the negative eigenvalue is zero.
  expect_false(any(sad_generic$alpha < -1e-14))
  expect_equal(sum(abs(sad_generic$alpha) > 1e-14), 1L)
  expect_false(identical(sad_generic$method_used, "saddle root failed"))
  expect_true(is.finite(sad_generic$pval))
  expect_equal(public$pval[public$term == "H"], sad_generic$pval)
})

test_that("PrattTestSS Saddle agrees with Wald in row-wise large-N linear regimes", {
  n <- 1e8
  beta_cases <- list(
    c(bg = 2e-4, be = 0.2, bh = 0.05),
    c(bg = 0.1, be = 2e-4, bh = 0.05),
    c(bg = 0.1, be = 0.2, bh = 2e-4)
  )

  for (row_index in seq_along(beta_cases)) {
    beta_case <- beta_cases[[row_index]]
    wald <- PrattTestSS(
      n = n,
      bg = beta_case["bg"],
      be = beta_case["be"],
      bh = beta_case["bh"],
      var_y = 2,
      maf = 0.25,
      mean_e = 3,
      var_e = 1,
      method = "Wald"
    )
    sadd <- PrattTestSS(
      n = n,
      bg = beta_case["bg"],
      be = beta_case["be"],
      bh = beta_case["bh"],
      var_y = 2,
      maf = 0.25,
      mean_e = 3,
      var_e = 1,
      method = "Saddle"
    )

    expect_lt(abs(wald$pval[row_index] - sadd$pval[row_index]), 0.01)
  }
})

# ------------------------------------------------------------------------------
# PrattIFTest
# ------------------------------------------------------------------------------

test_that("PrattIFTest returns three rows (G, E, H)", {
  set.seed(5)
  df <- GenData(n = 250, beta_h = 0)
  out <- PrattIFTest(df$y, df$g, df$e)
  expect_equal(nrow(out), 3L)
  expect_equal(out$term, c("G", "E", "H"))
  expect_named(out, c("term", "method", "kappa", "se", "chisq", "pval", "log10pval"))
  expect_gt(min(out$se), 0)
  expect_gte(min(out$pval), 0)
  expect_lte(max(out$pval), 1)
})

test_that("PrattIFTest Saddle updates all rows and preserves Wald summaries", {
  set.seed(62)
  df <- GenData(n = 1200, beta_g = 0.08, beta_e = 0.12, beta_h = 0.03, var_resid = 1)
  wald <- PrattIFTest(df$y, df$g, df$e, method = "Wald")
  sadd <- PrattIFTest(df$y, df$g, df$e, method = "Saddle")

  expect_equal(as.character(sadd$method), rep("Saddle", 3L))
  expect_equal(wald$kappa, sadd$kappa)
  expect_equal(wald$se, sadd$se)
  expect_equal(wald$chisq, sadd$chisq)
  expect_true(all(is.finite(sadd$pval)))
  expect_true(all(sadd$pval >= 0 & sadd$pval <= 1))
})

test_that("PrattIFTest generic saddlepoint matches existing H-row helper", {
  set.seed(63)
  df <- GenData(n = 4000, beta_g = 0.09, beta_e = -0.04, beta_h = 0, var_resid = 1)
  pi_fit <- PrattIndex(df$y, df$g, df$e)
  sadd <- PrattIFTest(df$y, df$g, df$e, method = "Saddle")
  sad_h <- getFromNamespace(".PrattSaddleH", ns = "PrattIndex")(
    y = df$y,
    g = df$g,
    e = df$e,
    results = pi_fit
  )

  expect_equal(sadd$pval[sadd$term == "H"], sad_h$pval, tolerance = 1e-8)
})

test_that("PrattIFTest and PrattTestSS Saddle agree for large independent samples", {
  set.seed(64)
  df <- GenData(n = 12000, beta_g = 0.06, beta_e = 0.08, beta_h = 0.01, var_resid = 1)
  pi_fit <- PrattIndex(df$y, df$g, df$e)
  ind <- PrattIFTest(df$y, df$g, df$e, method = "Saddle")
  ss <- PrattTestSS(
    n = nrow(df),
    bg = unname(pi_fit$beta[1, 1]),
    be = unname(pi_fit$beta[2, 1]),
    bh = unname(pi_fit$beta[3, 1]),
    var_y = as.numeric(pi_fit$var_y),
    mu_g = mean(df$g),
    var_g = stats::var(df$g),
    mean_e = mean(df$e),
    var_e = stats::var(df$e),
    method = "Saddle"
  )

  expect_equal(ind$pval, ss$pval, tolerance = 0.12)
})

test_that("PrattIFTest Saddle does not require G and E independence", {
  set.seed(65)
  n <- 2000
  g <- stats::rbinom(n = n, size = 2, prob = 0.3)
  e <- 0.5 * as.numeric(scale(g)) + stats::rnorm(n = n)
  h <- g * e
  y <- 0.1 * g + 0.2 * e + 0.05 * h + stats::rnorm(n = n)
  pi_fit <- PrattIndex(y = y, g = g, e = e)
  out <- PrattIFTest(y = y, g = g, e = e, method = "Saddle")

  expect_gt(abs(pi_fit$cov_xx[1, 2]), 0.05)
  expect_equal(as.character(out$method), rep("Saddle", 3L))
  expect_true(all(is.finite(out$pval)))
  expect_true(all(out$pval >= 0 & out$pval <= 1))
})

test_that("PrattTestSS kappa matches PrattIndex from same data", {
  set.seed(6)
  df <- GenData(n = 400, beta_g = 0.08, beta_e = 0.15, beta_h = 0.1, var_resid = 1)
  fit <- lm(y ~ g + e + I(g * e), data = df)
  bg <- unname(coef(fit)["g"])
  be <- unname(coef(fit)["e"])
  bh <- unname(coef(fit)["I(g * e)"])
  pi_full <- PrattIndex(df$y, df$g, df$e)
  out_ss <- PrattTestSS(
    n = nrow(df), bg = bg, be = be, bh = bh,
    var_y = var(df$y), maf = mean(df$g) / 2,
    mean_e = mean(df$e), var_e = var(df$e)
  )
  expect_true(isTRUE(all.equal(as.numeric(pi_full$kappa), out_ss$kappa, tolerance = 0.02)))
})

# ------------------------------------------------------------------------------
# SecPrattTest
# ------------------------------------------------------------------------------

test_that("SecPrattTest returns expected structure", {
  set.seed(7)
  df <- GenData(n = 200, beta_h = 0)
  out <- SecPrattTest(df$y, df$g, df$e)
  expect_named(out, c("term", "method", "kappa", "test_stat", "lambda1", "lambda2", "pval"))
  expect_equal(out$term, "H")
  expect_equal(out$method, "MixChi2")
  expect_true(out$pval >= 0 && out$pval <= 1)
})

# ------------------------------------------------------------------------------
# GenData
# ------------------------------------------------------------------------------

test_that("GenData returns data.frame with g, e, h, y", {
  set.seed(8)
  df <- GenData(n = 100, beta_h = 0, var_resid = 1)
  expect_s3_class(df, "data.frame")
  expect_named(df, c("g", "e", "h", "y"))
  expect_equal(nrow(df), 100L)
  expect_equal(df$h, df$g * df$e)
})

test_that("PrattIFTest method Both returns Wald and saddle H-row p-values", {
  set.seed(21)
  df <- GenData(n = 800, beta_h = 0, var_resid = 1)
  both <- PrattIFTest(y = df$y, g = df$g, e = df$e, method = "Both")
  wald <- PrattIFTest(y = df$y, g = df$g, e = df$e, method = "Wald")
  saddle <- PrattIFTest(y = df$y, g = df$g, e = df$e, method = "Saddle")
  h <- both[both$term == "H", ]
  expect_true(all(c("pval_saddle", "log10pval_saddle") %in% names(h)))
  expect_equal(h$pval, wald$pval[wald$term == "H"])
  expect_equal(h$pval_saddle, saddle$pval[saddle$term == "H"])
})

test_that("PrattTestSS method Both retains Wald and adds saddle p-values", {
  both <- PrattTestSS(
    n = 1000, bg = 0.1, be = 0.2, bh = 0.01, var_y = 2,
    maf = 0.25, mean_e = 0, var_e = 1, method = "Both"
  )
  wald <- PrattTestSS(
    n = 1000, bg = 0.1, be = 0.2, bh = 0.01, var_y = 2,
    maf = 0.25, mean_e = 0, var_e = 1, method = "Wald"
  )
  saddle <- PrattTestSS(
    n = 1000, bg = 0.1, be = 0.2, bh = 0.01, var_y = 2,
    maf = 0.25, mean_e = 0, var_e = 1, method = "Saddle"
  )
  expect_equal(both$pval, wald$pval)
  expect_equal(both$pval_saddle, saddle$pval)
  expect_equal(both$method, rep("Wald", 3L))
})

test_that("public tests reject malformed inputs", {
  expect_error(PrattIndex(1:5, 1:4, 1:5), "same length")
  expect_error(PrattIndex(rep(1, 5), 1:5, 1:5), "positive sample variance")
  expect_error(
    PrattIndex(1:10, rep(0, 10), seq_len(10)),
    "rank deficient or numerically singular"
  )
  expect_error(
    PrattTestSS(
      n = 100, bg = 10, be = 10, bh = 10, var_y = 1,
      maf = 0.25, mean_e = 0, var_e = 1
    ),
    "non-positive residual variance"
  )
})

test_that("GenData standardize_g yields approximate mean 0 and variance 1 for G", {
  set.seed(14)
  df <- GenData(
    n = 5000,
    beta_h = 0,
    maf = 0.25,
    standardize_g = TRUE,
    var_resid = 1
  )
  expect_equal(df$h, df$g * df$e)
  expect_equal(mean(df$g), 0, tolerance = 0.05)
  expect_equal(stats::var(df$g), 1, tolerance = 0.05)
})

test_that("GenData is reproducible with set.seed", {
  set.seed(9)
  a <- GenData(n = 50, beta_h = 0)
  set.seed(9)
  b <- GenData(n = 50, beta_h = 0)
  expect_equal(a$y, b$y)
  expect_equal(a$g, b$g)
  expect_equal(a$e, b$e)
})

test_that("GenData with type_y = 'quant' returns continuous y", {
  set.seed(11)
  df <- GenData(n = 100, beta_h = 0, type_y = "quant", var_resid = 1)
  expect_true(is.numeric(df$y))
  expect_false(all(df$y %in% c(0, 1)))
})

test_that("GenData with type_y = 'binary' returns y in {0, 1}", {
  set.seed(12)
  df <- GenData(n = 500, beta_g = 0.1, beta_e = 0.2, beta_h = 0, type_y = "binary", var_resid = 1)
  expect_true(all(df$y %in% c(0L, 1L)))
  expect_true(is.integer(df$y))
})

test_that("GenData with type_y = 'binary' has reasonable prevalence", {
  set.seed(13)
  df <- GenData(n = 1000, beta_g = 0, beta_e = 0, beta_h = 0, type_y = "binary", var_resid = 1)
  prev <- mean(df$y)
  expect_true(prev > 0.1 && prev < 0.9)
})

test_that("GenData with type_y = 'binary' is reproducible with set.seed", {
  set.seed(14)
  a <- GenData(n = 100, beta_h = 0, type_y = "binary")
  set.seed(14)
  b <- GenData(n = 100, beta_h = 0, type_y = "binary")
  expect_equal(a$y, b$y)
  expect_equal(a$g, b$g)
  expect_equal(a$e, b$e)
})

test_that("GenData beta_0 = 0 gives binary prevalence near 50% when effects are 0", {
  set.seed(20)
  df <- GenData(
    n = 20000,
    beta_g = 0,
    beta_e = 0,
    beta_h = 0,
    beta_0 = 0,
    type_y = "binary",
    var_resid = 1
  )
  expect_true(abs(mean(df$y) - 0.5) < 0.02)
})

test_that("GenData beta_0 shifts binary prevalence (probit intercept)", {
  set.seed(21)
  low <- GenData(
    n = 40000,
    beta_g = 0,
    beta_e = 0,
    beta_h = 0,
    beta_0 = -0.5,
    type_y = "binary",
    var_resid = 1
  )
  set.seed(21)
  high <- GenData(
    n = 40000,
    beta_g = 0,
    beta_e = 0,
    beta_h = 0,
    beta_0 = 0.5,
    type_y = "binary",
    var_resid = 1
  )
  expect_true(mean(low$y) < 0.5)
  expect_true(mean(high$y) > 0.5)
  expect_true(mean(low$y) < mean(high$y))
})

test_that("GenData beta_0 shifts quantitative y by the intercept", {
  set.seed(22)
  a <- GenData(
    n = 5000,
    beta_0 = 0,
    beta_g = 0,
    beta_e = 0,
    beta_h = 0,
    type_y = "quant",
    var_resid = 1
  )
  set.seed(22)
  b <- GenData(
    n = 5000,
    beta_0 = 2,
    beta_g = 0,
    beta_e = 0,
    beta_h = 0,
    type_y = "quant",
    var_resid = 1
  )
  expect_equal(mean(b$y) - mean(a$y), 2, tolerance = 0.05)
})

# ------------------------------------------------------------------------------
# FitOLS, MatrixSqrt
# ------------------------------------------------------------------------------

test_that("FitOLS recovers coefficients for simple design", {
  set.seed(10)
  n <- 100
  X <- cbind(1, runif(n), runif(n))
  beta_true <- c(1, 0.5, -0.3)
  y <- X %*% beta_true + rnorm(n, 0, 0.5)
  out <- FitOLS(y, X)
  expect_true(isTRUE(all.equal(as.numeric(out$beta), beta_true, tolerance = 0.25)))
  expect_true(out$resid_var > 0)
  expect_equal(nrow(out$var_beta), 3L)
})

test_that("MatrixSqrt returns square root of sympd matrix", {
  S <- crossprod(matrix(rnorm(9), 3, 3)) + diag(3)
  sqrtS <- MatrixSqrt(S, eps = 1e-8)
  expect_equal(dim(sqrtS), c(3L, 3L))
  expect_true(isTRUE(all.equal(c(S), c(sqrtS %*% sqrtS), tolerance = 1e-7)))
})

test_that("MatrixSqrt errors on non-symmetric input", {
  A <- matrix(1:9, 3, 3)
  expect_error(MatrixSqrt(A, eps = 1e-8), "not symmetric")
})
