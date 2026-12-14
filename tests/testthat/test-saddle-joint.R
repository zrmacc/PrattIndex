# ------------------------------------------------------------------------------
# Joint Gaussian Taylor saddlepoint reference
# ------------------------------------------------------------------------------

local_edition(2)

joint_spectrum <- getFromNamespace(".PrattJointSpectrum", ns = "PrattIndex")
joint_plugin <- getFromNamespace(".PrattJointPlugin", ns = "PrattIndex")
saddle_tail <- getFromNamespace(".PrattSaddleTail", ns = "PrattIndex")
saddle_h <- getFromNamespace(".PrattSaddleH", ns = "PrattIndex")
saddle_joint <- getFromNamespace(".PrattSaddleJoint", ns = "PrattIndex")
saddle_frozen <- getFromNamespace(".PrattSaddleQuadratic", ns = "PrattIndex")

#' Population reference inputs for the Study 1/Study 3 design
#'
#' Independent \eqn{A, B \sim N(1, 1)}, \eqn{\varepsilon \sim N(0, 1)} and
#' \eqn{Y = \beta_A A + \beta_B B + \varepsilon}. Closed forms from the revised
#' Figure 3 plan, section 3.
#'
#' @param beta_a Main effect of A.
#' @param beta_b Main effect of B.
#' @return List with \code{c_0}, \code{var_y}, and \code{xi}.
PopulationReference <- function(beta_a, beta_b) {
  c_0 <- beta_a + beta_b
  var_y <- 1 + beta_a^2 + beta_b^2
  tau_sq <- 3 + 2.5 * (beta_a - beta_b)^2 + 3.5 * c_0^2
  xi <- matrix(
    c(
      1, 1, 0,
      1, tau_sq, 2 * c_0 * var_y,
      0, 2 * c_0 * var_y, 2 * var_y^2
    ),
    nrow = 3L,
    ncol = 3L
  )
  out <- list(c_0 = c_0, var_y = var_y, xi = xi)
  return(out)
}

#' Exact upper tail of a Gaussian quadratic-plus-linear form via Davies
#'
#' Completes the square in each nonzero-eigenvalue coordinate and passes any
#' purely linear coordinates as the normal component.
#'
#' @param x Evaluation point.
#' @param alpha Quadratic coefficients.
#' @param nu Linear coefficients aligned with \code{alpha}.
#' @return Upper-tail probability \eqn{\Pr(T > x)}.
DaviesUpperTail <- function(x, alpha, nu) {
  nonzero <- alpha != 0
  shift <- sum(nu[nonzero]^2 / (4 * alpha[nonzero]))
  davies_out <- CompQuadForm::davies(
    q = x + shift,
    lambda = alpha[nonzero],
    h = rep(1, sum(nonzero)),
    delta = (nu[nonzero] / (2 * alpha[nonzero]))^2,
    sigma = sqrt(sum(nu[!nonzero]^2)),
    acc = 1e-10,
    lim = 1e7
  )
  expect_equal(davies_out$ifault, 0L)
  out <- davies_out$Qq
  return(out)
}

#' Simulate the fixed-design outcome and factors
#'
#' @param n Sample size.
#' @param beta_a Main effect of A.
#' @param beta_b Main effect of B.
#' @return List with \code{y}, \code{a}, and \code{b}.
SimulateDesign <- function(n, beta_a, beta_b) {
  a <- stats::rnorm(n = n, mean = 1)
  b <- stats::rnorm(n = n, mean = 1)
  y <- beta_a * a + beta_b * b + stats::rnorm(n = n)
  out <- list(y = y, a = a, b = b)
  return(out)
}

test_that("joint reference reproduces the singular weights with main effects", {
  n <- 1000
  pop <- PopulationReference(beta_a = 0.5, beta_b = -0.5)
  spec <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  expect_equal(pop$var_y, 1.5)
  expect_equal(pop$xi[2, 2], 5.5)

  # Prop. 4: (sigma^2 +/- {sigma^2 (Sigma^{-1})_HH tau^2}^{1/2}) / (2 s_Y^2).
  weights_prop4 <- (1 + c(1, -1) * sqrt(5.5)) / (2 * 1.5)
  weights_joint <- n * spec$alpha[c(1L, 3L)]
  expect_equal(weights_joint, weights_prop4, tolerance = 1e-8)
  expect_equal(weights_joint, c(1.1151, -0.4484), tolerance = 1e-3)
  expect_equal(spec$alpha[2L], 0)
  expect_equal(spec$nu_sq, rep(0, 3L))

  # The frozen-Sigma reference gives different, incorrect weights here.
  cov_xx <- matrix(c(1, 0, 1, 0, 1, 1, 1, 1, 3), nrow = 3L, ncol = 3L)
  stub <- list(
    beta = c(0.5, -0.5, 0),
    cov_xx = cov_xx,
    cov_xx_inv = solve(cov_xx),
    var_resid = 1,
    var_y = 1.5,
    n = n,
    kappa = c(0, 0, 0)
  )
  frozen <- saddle_frozen(results = stub, row_index = 3L)
  weights_frozen <- n * sort(frozen$alpha, decreasing = TRUE)[c(1L, 3L)]
  expect_equal(weights_frozen, c(0.9107, -0.2440), tolerance = 1e-3)
  expect_gt(max(abs(weights_joint - weights_frozen)), 0.2)
})

test_that("joint reference gives (1 +/- sqrt(3)) / 2 at the global null", {
  n <- 1000
  pop <- PopulationReference(beta_a = 0, beta_b = 0)
  spec <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  expect_equal(
    n * spec$alpha[c(1L, 3L)],
    (1 + c(1, -1) * sqrt(3)) / 2,
    tolerance = 1e-8
  )
})

test_that("joint reference moments and bivariate reduction are consistent", {
  n <- 1000
  c_0 <- 10 / sqrt(n)
  pop <- PopulationReference(beta_a = 0.5 + c_0 / 2, beta_b = -0.5 + c_0 / 2)
  spec <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  expect_equal(spec$mean, sum(diag(spec$b_mat %*% pop$xi)) / n, tolerance = 1e-10)
  expect_equal(abs(spec$alpha[2L]), 0, tolerance = 1e-12)
  expect_lt(spec$alpha[3L], 0)
  expect_gt(spec$alpha[1L], 0)

  # Dropping D_s gives the bivariate weights (c +/- sqrt(a b)) / (2 s_Y^2).
  spec_biv <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n,
    include_ds = FALSE
  )
  weights_biv <- (1 + c(1, -1) * sqrt(pop$xi[2, 2])) / (2 * pop$var_y)
  expect_equal(n * spec_biv$alpha[c(1L, 3L)], weights_biv, tolerance = 1e-8)
})

test_that("linear coefficients are paired with the correct quadratic weights", {
  # With k = 1/2, the two factors have variances 4 and 9 and covariance -3.
  xi <- matrix(c(4, -2, 2, -2, 10, 2, 2, 2, 4), 3L)
  n <- 137
  spec <- joint_spectrum(c_0 = 1, var_y = 2, xi = xi, n = n)
  expect_equal(n * spec$alpha, c(0.75, 0, -2.25), tolerance = 1e-13)
  expect_equal(n * spec$nu_sq, c(0.25, 0, 0.75), tolerance = 1e-13)
  expect_equal(spec$nu^2, spec$nu_sq, tolerance = 1e-13)

  # Scaling Y by h scales the three scores by h, h, and h^2.
  for (h in c(1e-8, -1e8)) {
    scale <- c(h, h, h^2)
    scaled <- joint_spectrum(
      c_0 = h, var_y = 2 * h^2, xi = xi * outer(scale, scale), n = n
    )
    expect_equal(scaled$alpha, spec$alpha, tolerance = 1e-13)
    expect_equal(scaled$nu_sq, spec$nu_sq, tolerance = 1e-13)
  }
})

test_that("interaction saddlepoint p-values are invariant to outcome scaling", {
  # Balanced design with c_0 = 0 and a single nonzero quadratic weight.
  dat <- expand.grid(g = c(-1, 1), e = c(-1, 1), y = c(-1, 0, 0, 1), i = 1:8)
  y <- dat$y + dat$g * dat$e / 8
  interaction_p <- function(h) {
    fit <- PrattTest(h * y, dat$g, dat$e, method = "Both")
    fit$pval_saddle[fit$term == "H"]
  }
  reference <- interaction_p(1)
  expect_true(is.finite(reference) && reference > 0 && reference < 1)
  for (h in c(2^24, 2^-24, -1e8)) {
    expect_equal(interaction_p(h), reference, tolerance = 1e-10)
  }
})

test_that("joint reference handles singular influence-function covariance", {
  n <- 137

  # Independent centered A, B, and Y under the strict global null give
  # phi_beta = phi_gamma = ABY and hence a rank-one quadratic reference.
  xi_rank_one <- matrix(
    c(1, 1, 0, 1, 1, 0, 0, 0, 2),
    nrow = 3L,
    ncol = 3L
  )
  spec_rank_one <- joint_spectrum(
    c_0 = 0,
    var_y = 1,
    xi = xi_rank_one,
    n = n
  )
  expect_equal(spec_rank_one$alpha, c(1 / n, 0, 0), tolerance = 1e-12)
  expect_equal(spec_rank_one$nu_sq, rep(0, 3L), tolerance = 1e-12)

  # Here phi_gamma = phi_s and c_0 = var_y. The quadratic term cancels
  # and the reference is purely normal with variance 40 / (9 n).
  xi_normal <- matrix(
    c(
      40 / 9, 1, 1,
      1, 59 / 8, 59 / 8,
      1, 59 / 8, 59 / 8
    ),
    nrow = 3L,
    ncol = 3L
  )
  spec_normal <- joint_spectrum(
    c_0 = 7 / 2,
    var_y = 7 / 2,
    xi = xi_normal,
    n = n
  )
  expect_identical(spec_normal$alpha, numeric(3L))
  expect_equal(sum(spec_normal$nu_sq), 40 / (9 * n), tolerance = 1e-12)
  expect_equal(spec_normal$mean, 0, tolerance = 1e-12)
  expect_equal(spec_normal$var, 40 / (9 * n), tolerance = 1e-12)

  # Cancellation must still be exact when the two scores use different units.
  for (h in c(-10, 1e7)) {
    scale <- c(h, h, h^2)
    scaled <- joint_spectrum(
      c_0 = h * 7 / 2, var_y = h^2 * 7 / 2,
      xi = xi_normal * outer(scale, scale), n = n
    )
    expect_identical(scaled$alpha, numeric(3L))
    expect_equal(scaled$nu_sq, spec_normal$nu_sq, tolerance = 1e-13)
  }

  tail_normal <- saddle_tail(
    x = 2 * sqrt(spec_normal$var),
    alpha = spec_normal$alpha,
    nu_sq = spec_normal$nu_sq
  )
  expect_equal(tail_normal$pval, 2 * stats::pnorm(-2), tolerance = 1e-10)
})

test_that("joint spectrum retains numerically resolved small eigenvalues", {
  # At c_0 = 0 with Xi[1:2, 1:2] = ((1, rho), (rho, 1)), the
  # nonzero quadratic eigenvalues are (rho + 1) / 2 and (rho - 1) / 2.
  # The smaller value below is genuine and well above roundoff.
  rho_resolved <- 1 - 2e-12
  xi_resolved <- matrix(
    c(1, rho_resolved, 0, rho_resolved, 1, 0, 0, 0, 1),
    nrow = 3L,
    ncol = 3L
  )
  spec_resolved <- joint_spectrum(
    c_0 = 0,
    var_y = 1,
    xi = xi_resolved,
    n = 1
  )
  expected <- c((1 + rho_resolved) / 2, 0, (rho_resolved - 1) / 2)
  expect_equal(spec_resolved$alpha, expected, tolerance = 5e-14)
  expect_lt(abs(spec_resolved$alpha[[3L]]), 1e-10 * max(abs(spec_resolved$alpha)))
  expect_lt(spec_resolved$alpha[[3L]], 0)

  # A correlation within roundoff of one gives a rank-one reference.
  rho_roundoff <- 1 - 2 * .Machine$double.eps
  xi_roundoff <- matrix(
    c(1, rho_roundoff, 0, rho_roundoff, 1, 0, 0, 0, 1),
    nrow = 3L,
    ncol = 3L
  )
  spec_roundoff <- joint_spectrum(
    c_0 = 0,
    var_y = 1,
    xi = xi_roundoff,
    n = 1
  )
  expect_identical(spec_roundoff$alpha, c(1, 0, 0))
})

test_that("Lugannani-Rice tails agree with Davies for the joint reference", {
  n <- 1000

  # Relative tolerances: the pure indefinite quadratic at c_0 = 0 is the
  # hardest case for Lugannani-Rice (observed errors up to about 6.3%).
  cases <- list(
    list(
      pop = PopulationReference(beta_a = 0.5, beta_b = -0.5),
      rel_tol = 0.08
    ),
    list(
      pop = PopulationReference(
        beta_a = 0.5 + 5 / sqrt(n),
        beta_b = -0.5 + 5 / sqrt(n)
      ),
      rel_tol = 0.02
    )
  )
  for (case in cases) {
    spec <- joint_spectrum(
      c_0 = case$pop$c_0,
      var_y = case$pop$var_y,
      xi = case$pop$xi,
      n = n
    )
    for (k in c(-6, -3, 3, 6)) {
      x <- spec$mean + k * sqrt(spec$var)
      tail <- saddle_tail(x = x, alpha = spec$alpha, nu_sq = spec$nu_sq)
      if (k > 0) {
        exact <- DaviesUpperTail(x = x, alpha = spec$alpha, nu = spec$nu)
        approx <- tail$p_upper
      } else {
        # Lower tail by reflection: Pr(T < x) = Pr(-T > -x).
        exact <- DaviesUpperTail(x = -x, alpha = -spec$alpha, nu = -spec$nu)
        approx <- tail$p_lower
      }
      expect_gt(exact, 0)
      expect_lt(abs(approx / exact - 1), case$rel_tol)
    }
  }

  # Chi-square(1) check of the Lugannani-Rice sign: exact tail 0.05 at 3.84.
  chisq_tail <- saddle_tail(x = 3.841459, alpha = 1, nu_sq = 0)
  expect_equal(chisq_tail$p_upper, 0.05, tolerance = 0.01)
})

test_that("joint saddlepoint p-values follow the equal-tail convention", {
  n <- 1000
  pop <- PopulationReference(beta_a = 0.5 + 0.1, beta_b = -0.5 + 0.1)
  spec <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  sd_t <- sqrt(spec$var)
  for (k in c(-8, -4, -1, 1, 4, 8)) {
    tail <- saddle_tail(
      x = spec$mean + k * sd_t,
      alpha = spec$alpha,
      nu_sq = spec$nu_sq
    )
    expect_identical(tail$method_used, "Lugannani-Rice")
    expect_gt(tail$pval, 0)
    expect_lte(tail$pval, 1)
    p_equal_tail <- min(1, 2 * min(tail$p_lower, tail$p_upper))
    expect_lt(abs(tail$pval / p_equal_tail - 1), 1e-10)
    expect_equal(tail$log10pval, log10(p_equal_tail), tolerance = 1e-10)
    expect_equal(tail$p_lower + tail$p_upper, 1, tolerance = 1e-12)
  }

  # Near the mean the centered Gaussian fallback is used and p is close to 1.
  center <- saddle_tail(x = spec$mean, alpha = spec$alpha, nu_sq = spec$nu_sq)
  expect_identical(center$method_used, "Gaussian fallback")
  expect_equal(center$pval, 1)
  expect_equal(center$log10pval, 0)

  # Extreme statistics remain positive on the log scale.
  extreme <- saddle_tail(
    x = spec$mean + 60 * sd_t,
    alpha = spec$alpha,
    nu_sq = spec$nu_sq
  )
  expect_true(is.finite(extreme$log10pval))
  expect_lt(extreme$log10pval, -8)
})

test_that("joint plug-in uses the reduced model and is consistent", {
  set.seed(101)
  n <- 1e5
  c_0 <- 0.3
  beta_a <- 0.5 + c_0 / 2
  beta_b <- -0.5 + c_0 / 2
  dat <- SimulateDesign(n = n, beta_a = beta_a, beta_b = beta_b)
  fit <- PrattIndex(y = dat$y, g = dat$a, e = dat$b)
  plugin <- joint_plugin(
    y = dat$y,
    g = dat$a,
    e = dat$b,
    results = fit,
    row_index = 3L
  )

  # c_0 = gamma_hat - v_hat beta_hat, with v = 1 / (Sigma^{-1})_HH.
  gamma_hat <- stats::cov(dat$y, dat$a * dat$b)
  c_0_identity <- gamma_hat - fit$beta[3] / fit$cov_xx_inv[3, 3]
  expect_equal(plugin$c_0, as.numeric(c_0_identity), tolerance = 1e-10)
  expect_equal(plugin$var_y, as.numeric(fit$var_y))
  expect_true(plugin$include_ds)

  pop <- PopulationReference(beta_a = beta_a, beta_b = beta_b)
  expect_equal(plugin$c_0, pop$c_0, tolerance = 0.05)
  expect_equal(c(plugin$xi), c(pop$xi), tolerance = 0.05)

  spec_hat <- joint_spectrum(
    c_0 = plugin$c_0,
    var_y = plugin$var_y,
    xi = plugin$xi,
    n = n
  )
  spec_pop <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  alpha_ratio <- spec_hat$alpha[c(1L, 3L)] / spec_pop$alpha[c(1L, 3L)]
  expect_lt(max(abs(alpha_ratio - 1)), 0.05)
})

test_that("joint saddlepoint covers all rows and rejects legacy calls", {
  set.seed(102)
  dat <- SimulateDesign(n = 800, beta_a = 0.5, beta_b = -0.5)
  fit <- PrattIndex(y = dat$y, g = dat$a, e = dat$b)
  for (row_index in 1:3) {
    sad <- saddle_joint(
      y = dat$y,
      g = dat$a,
      e = dat$b,
      row_index = row_index,
      results = fit
    )
    expect_true(is.finite(sad$pval))
    expect_gt(sad$pval, 0)
    expect_lte(sad$pval, 1)
  }
  sad_h <- saddle_h(y = dat$y, g = dat$a, e = dat$b)
  sad_row <- saddle_joint(y = dat$y, g = dat$a, e = dat$b, row_index = 3L)
  expect_equal(sad_h$pval, sad_row$pval)
  expect_error(saddle_h(results = fit), "individual-level")
})

test_that("joint saddlepoint is calibrated in small null simulations", {
  n <- 500
  reps <- 2000

  # Oracle reference at the singular fixed-contrast design.
  set.seed(103)
  pop <- PopulationReference(beta_a = 0.5, beta_b = -0.5)
  spec <- joint_spectrum(
    c_0 = pop$c_0,
    var_y = pop$var_y,
    xi = pop$xi,
    n = n
  )
  p_oracle <- vapply(seq_len(reps), function(i) {
    dat <- SimulateDesign(n = n, beta_a = 0.5, beta_b = -0.5)
    fit <- PrattIndex(y = dat$y, g = dat$a, e = dat$b)
    tail <- saddle_tail(
      x = as.numeric(fit$kappa[3]),
      alpha = spec$alpha,
      nu_sq = spec$nu_sq
    )
    return(tail$pval)
  }, numeric(1L))
  expect_true(all(p_oracle > 0 & p_oracle <= 1))
  expect_gt(mean(p_oracle < 0.05), 0.035)
  expect_lt(mean(p_oracle < 0.05), 0.065)

  # Complete plug-in procedure in a regular design (c_0 = 0.5).
  set.seed(104)
  p_plugin <- vapply(seq_len(reps), function(i) {
    dat <- SimulateDesign(n = n, beta_a = 0.75, beta_b = -0.25)
    sad <- saddle_h(y = dat$y, g = dat$a, e = dat$b)
    return(sad$pval)
  }, numeric(1L))
  expect_true(all(p_plugin > 0 & p_plugin <= 1))
  expect_gt(mean(p_plugin < 0.05), 0.025)
  expect_lt(mean(p_plugin < 0.05), 0.07)
})
