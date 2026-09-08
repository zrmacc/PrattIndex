#' Pratt Index
#' 
#' @param y Phenotype.
#' @param g Genotype.
#' @param e Environment.
#' @return List of results.
#' @export 
PrattIndex <- function(y, g, e) {

  inputs <- list(y = y, g = g, e = e)
  is_numeric_vector <- vapply(
    inputs,
    function(x) is.numeric(x) && is.atomic(x) && is.null(dim(x)),
    logical(1)
  )
  if (!all(is_numeric_vector)) {
    stop("y, g, and e must be numeric vectors.", call. = FALSE)
  }
  input_lengths <- vapply(inputs, length, integer(1))
  if (length(unique(input_lengths)) != 1L) {
    stop("y, g, and e must have the same length.", call. = FALSE)
  }
  if (input_lengths[[1L]] <= 4L) {
    stop("At least five observations are required for the joint model.", call. = FALSE)
  }
  if (any(!vapply(inputs, function(x) all(is.finite(x)), logical(1)))) {
    stop("y, g, and e must contain only finite, non-missing values.", call. = FALSE)
  }
  if (stats::var(y) <= 0) {
    stop("y must have positive sample variance.", call. = FALSE)
  }
  
  # Calculate in C++.
  results <- PrattIndexCpp(y = y, g = g, e = e)
  
  # Add labeling.
  rownames(results$beta) <- c("G", "E", "H")
  rownames(results$beta_null) <- c("G", "E")
  
  dimnames(results$cov_xx) <- list(c("G", "E", "H"), c("G", "E", "H"))

  dimnames(results$var_beta) <- list(c("bG", "bE", "bH"), c("bG", "bE", "bH"))
  dimnames(results$var_beta_null) <- list(c("bG", "bE"), c("bG", "bE"))
  
  rownames(results$kappa) <- c("G", "E", "H")
  dimnames(results$grad_kappa) <- list(c("G", "E", "H"), c("dkG", "dkE", "dkH"))
  rownames(results$var_kappa) <- c("kG", "kE", "kH")
  
  # Output.
  return(results)
}


#' Pratt Test
#'
#' Performs tests for the Pratt indices of \eqn{G}, \eqn{E}, and \eqn{H = G\cdot E}.
#' With \code{method = "Wald"}, all rows use influence-function Wald
#' chi-square tests. With \code{method = "Saddle"}, all rows keep the same
#' \code{kappa}, \code{se}, and \code{chisq} columns, but replace \code{pval}
#' with row-specific Lugannani--Rice saddlepoint \eqn{p}-values.
#'
#' @param y Phenotype (length \eqn{n} numeric vector).
#' @param g Genotype (length \eqn{n} numeric vector).
#' @param e Environment (length \eqn{n} numeric vector).
#' @param method Either \dQuote{Wald} (default IF chi-square tests for all rows),
#'   \dQuote{Saddle} (saddlepoint \eqn{p}-values), or \dQuote{Both} (Wald in
#'   \code{pval} plus \code{pval_saddle} / \code{log10pval_saddle}).
#' @return Data frame with columns \code{term}, \code{method}, \code{kappa},
#'   \code{se}, \code{chisq}, \code{pval}, and \code{log10pval}. With
#'   \code{method = "Both"}, the result also contains \code{pval_saddle} and
#'   \code{log10pval_saddle}; \code{pval} remains the Wald p-value.
#' @export
PrattTest <- function(y, g, e, method = c("Wald", "Saddle", "Both")) {
  method <- match.arg(method)
  return(PrattIFTest(y = y, g = g, e = e, method = method))
}


# ------------------------------------------------------------------------------


#' Second Order Pratt Test
#' 
#' Performs the Pratt test for the interaction between G and E.
#' 
#' @param y Phenotype.
#' @param g Genotype.
#' @param e Environment.
#' @return Data.frame of results.
#' @export 
SecPrattTest <- function(y, g, e) {
  
  # Pratt components.
  results <- PrattIndex(y = y, g = g, e = e)

  # Test statistic.
  n <- length(y)
  kappa_h <- results$kappa[3]
  test_stat <- n * kappa_h
  
  # Calculate eigenvalues.
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  lambda1 <- 0.5 * (1 + sqrt(cov_xx[3, 3] * cov_xx_inv[3, 3]))
  lambda2 <- 0.5 * (1 - sqrt(cov_xx[3, 3] * cov_xx_inv[3, 3]))
  
  # Calculate p-value.
  pval <- CompQuadForm::davies(
    q = test_stat,
    lambda = c(lambda1, lambda2)
  )$Qq
  
  # Output.
  out <- data.frame(
    term = "H",
    method = "MixChi2",
    kappa = kappa_h,
    test_stat = test_stat,
    lambda1 = lambda1,
    lambda2 = lambda2,
    pval = pval
  )
  return(out)
}


# ------------------------------------------------------------------------------


#' Saddlepoint p-value for the Pratt index of \eqn{H = G \cdot E}
#'
#' Lugannani--Rice saddlepoint approximation to the null distribution of
#' \eqn{\hat{\kappa}_{H}} under \eqn{H_{0}: \beta_{H} = 0} with
#' \eqn{(\beta_{G}, \beta_{E})} unrestricted. The derivation in
#' \code{Development/notes/saddlepoint.tex} reduces \eqn{\hat{\kappa}_{H}}
#' to a sum of two independent \eqn{(\alpha w^{2} + \nu w)} terms in
#' standard normals, with closed-form coefficients:
#' \deqn{\alpha_{\pm} = \frac{\hat{\sigma}^{2}_{\mathrm{resid}}}{2 N \hat{\sigma}^{2}_{Y}}\bigl(1 \pm r\bigr),
#'       \quad \nu_{\pm}^{2} = \frac{c_{0}^{2}\,\hat{\sigma}^{2}_{\mathrm{resid}}}{2 N \hat{\sigma}^{4}_{Y}\,\hat{\sigma}_{H \mid GE}}\bigl(1 \pm 1/r\bigr),
#'       \quad r = \sqrt{\hat{\sigma}_{HH}/\hat{\sigma}_{H \mid GE}}.}
#' The CGF \eqn{K(t) = -\tfrac{1}{2}\sum_{\sigma \in \pm}\log(1 - 2 t \alpha_{\sigma})
#' + \tfrac{t^{2}}{2}\sum_{\sigma \in \pm}\nu_{\sigma}^{2}/(1 - 2 t \alpha_{\sigma})}
#' is closed-form on \eqn{(1/(2 \alpha_{-}), 1/(2 \alpha_{+}))}; the saddle
#' \eqn{\hat{t}} solves \eqn{K'(\hat{t}) = \hat{\kappa}_{H}} and the
#' Lugannani--Rice formula returns the upper-tail probability. The
#' two-sided p-value doubles the smaller of the two fitted tails.
#'
#' @param results Output of \code{PrattIndex(y, g, e)}; must contain
#'   \code{kappa}, \code{cov_xx}, \code{cov_xx_inv}, \code{var_resid},
#'   \code{var_y}, \code{beta_null}, and \code{n}.
#' @param kappa_h Optional override for the observed test statistic;
#'   defaults to \code{as.numeric(results$kappa[3])}.
#' @param eps_t Fractional contraction of the saddle-search interval to
#'   keep it strictly inside the CGF's convergence radius.
#' @param w_floor Threshold on \eqn{|w|} below which the Lugannani--Rice
#'   formula is replaced by a Gaussian-tail fallback (avoids \eqn{0/0} in
#'   \eqn{1/w - 1/u}).
#' @return Named list with components: \code{pval} (two-sided),
#'   \code{p_upper}, \code{t_hat}, \code{K_t_hat}, \code{Kpp_t_hat},
#'   \code{alpha_pos}, \code{alpha_neg}, \code{nu_sq_pos},
#'   \code{nu_sq_neg}, \code{c_0}, \code{r}, and \code{method_used}
#'   (\dQuote{Lugannani-Rice}, \dQuote{Gaussian fallback}, or
#'   \dQuote{saddle root failed}).
#' @keywords internal
.PrattSaddleH <- function(
    results,
    kappa_h = NULL,
    eps_t = 1e-6,
    w_floor = 1e-2
) {
  if (is.null(kappa_h)) {
    kappa_h <- as.numeric(results$kappa[3])
  }
  n <- as.numeric(results$n)

  # Plug-in moments from the joint OLS fit.
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  var_resid <- as.numeric(results$var_resid)
  var_y <- as.numeric(results$var_y)
  beta_null <- as.numeric(results$beta_null)

  sigma_gh <- cov_xx[3, 1]
  sigma_eh <- cov_xx[3, 2]
  sigma_hh <- cov_xx[3, 3]
  sigma_h_given_ge <- 1 / cov_xx_inv[3, 3]

  # c_0 plug-in from the reduced (no-H) model. Cf. saddlepoint.tex Prop. 2.
  c_0 <- beta_null[1] * sigma_gh + beta_null[2] * sigma_eh

  # Eigenvalue scalings alpha_+- and squared linear projections nu_+-^2.
  # Cf. saddlepoint.tex eq. (alpha-final) and eq. (nu-final).
  r <- sqrt(sigma_hh / sigma_h_given_ge)
  alpha_prefactor <- var_resid / (2 * n * var_y)
  alpha_pos <- alpha_prefactor * (1 + r)
  alpha_neg <- alpha_prefactor * (1 - r)

  nu_prefactor <- (c_0^2 * var_resid) / (2 * n * var_y^2 * sigma_h_given_ge)
  nu_sq_pos <- nu_prefactor * (1 + 1 / r)
  nu_sq_neg <- nu_prefactor * (1 - 1 / r)

  # Numerical floor for nu_sq_neg (rank-1 limit r -> 1 makes (1 - 1/r) -> 0+
  # but plug-in noise can produce a tiny negative).
  if (nu_sq_neg < 0 && abs(nu_sq_neg) < 1e-12) {
    nu_sq_neg <- 0
  }

  alpha <- c(alpha_pos, alpha_neg)
  nu_sq <- c(nu_sq_pos, nu_sq_neg)

  # Closed-form K, K', K'' from saddlepoint.tex Section 7. Each is a sum
  # over the two non-zero eigenvalue indices of (V/N)^{1/2} M (V/N)^{1/2}.
  K_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- -0.5 * sum(log(1 - 2 * t * alpha)) + 0.5 * t^2 * sum(nu_sq * rho)
    return(out)
  }

  Kp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(alpha * rho) + t * sum(nu_sq * rho * (1 - t * alpha) * rho)
    return(out)
  }

  Kpp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(2 * alpha^2 * rho^2) +
      sum(nu_sq * rho^2 * (1 + 2 * t * alpha * rho))
    return(out)
  }

  # CGF convergence interval. At the rank-one boundary r = 1, alpha_neg = 0
  # and the lower endpoint is -Inf rather than 1 / (2 * alpha_neg).
  alpha_tol <- 1e-14
  t_lo <- if (alpha_neg < -alpha_tol) {
    1 / (2 * alpha_neg)
  } else {
    -Inf
  }
  t_hi <- if (alpha_pos > alpha_tol) {
    1 / (2 * alpha_pos)
  } else {
    Inf
  }
  t_lo_safe <- if (is.finite(t_lo)) t_lo * (1 - eps_t) else t_lo
  t_hi_safe <- if (is.finite(t_hi)) t_hi * (1 - eps_t) else t_hi

  # Mean and variance of kappa_H under H_0 (saddle = 0 limit).
  k_p_0 <- alpha_pos + alpha_neg
  k_pp_0 <- 2 * (alpha_pos^2 + alpha_neg^2) + nu_sq_pos + nu_sq_neg

  # Solve K'(t_hat) = kappa_h on the contracted interval. Replace an infinite
  # rank-one endpoint by a finite bracket found by expansion.
  lower_bound <- t_lo_safe
  if (!is.finite(lower_bound)) {
    lower_bound <- -1
    while ((Kp_fn(lower_bound) - kappa_h) > 0) {
      lower_bound <- 2 * lower_bound
      if (lower_bound < -1e12) break
    }
  }

  upper_bound <- t_hi_safe
  if (!is.finite(upper_bound)) {
    upper_bound <- 1
    while ((Kp_fn(upper_bound) - kappa_h) < 0) {
      upper_bound <- 2 * upper_bound
      if (upper_bound > 1e12) break
    }
  }

  saddle <- tryCatch(
    {
      stats::uniroot(
        f = function(t) {
          return(Kp_fn(t) - kappa_h)
        },
        interval = c(lower_bound, upper_bound),
        tol = 1e-10,
        extendInt = "no"
      )
    },
    error = function(err) {
      return(NULL)
    }
  )

  if (is.null(saddle)) {
    out_fail <- list(
      pval = NA_real_,
      log10pval = NA_real_,
      p_upper = NA_real_,
      t_hat = NA_real_,
      K_t_hat = NA_real_,
      Kpp_t_hat = NA_real_,
      alpha_pos = alpha_pos,
      alpha_neg = alpha_neg,
      nu_sq_pos = nu_sq_pos,
      nu_sq_neg = nu_sq_neg,
      c_0 = c_0,
      r = r,
      method_used = "saddle root failed"
    )
    return(out_fail)
  }

  t_hat <- saddle$root
  k_t_hat <- K_fn(t_hat)
  kpp_t_hat <- Kpp_fn(t_hat)

  # Lugannani-Rice scaffolding (saddlepoint.tex eq. (LR)).
  w_arg <- 2 * (t_hat * kappa_h - k_t_hat)
  if (w_arg <= 0) {
    w_val <- 0
  } else {
    w_val <- sign(t_hat) * sqrt(w_arg)
  }
  u_val <- t_hat * sqrt(max(0, kpp_t_hat))

  if (abs(w_val) < w_floor || abs(u_val) < w_floor) {
    # Gaussian fallback near the saddle root = 0 (kappa_h ~ E[kappa_H]).
    p_upper <- stats::pnorm(
      q = (kappa_h - k_p_0) / sqrt(k_pp_0),
      lower.tail = FALSE
    )
    method_used <- "Gaussian fallback"
  } else {
    p_upper <- stats::pnorm(q = w_val, lower.tail = FALSE) -
      stats::dnorm(x = w_val) * (1 / w_val - 1 / u_val)
    p_upper <- max(0, min(1, p_upper))
    method_used <- "Lugannani-Rice"
  }

  # Two-sided p-value (mirror of upper tail).
  if (is.na(p_upper)) {
    pval <- NA_real_
    log10pval <- NA_real_
  } else if (p_upper <= 0.5) {
    # Prefer log-space tail to support GWAS-scale p-values.
    log_p_upper <- stats::pnorm(q = w_val, lower.tail = FALSE, log.p = TRUE)
    if (!is.finite(log_p_upper) || p_upper > 0) {
      log_p_upper <- log(p_upper)
    }
    log_pval <- log(2) + log_p_upper
    pval <- exp(log_pval)
    log10pval <- log_pval / log(10)
  } else {
    pval <- 2 * (1 - p_upper)
    log10pval <- log(pval) / log(10)
  }

  out <- list(
    pval = pval,
    log10pval = log10pval,
    p_upper = p_upper,
    t_hat = t_hat,
    K_t_hat = k_t_hat,
    Kpp_t_hat = kpp_t_hat,
    alpha_pos = alpha_pos,
    alpha_neg = alpha_neg,
    nu_sq_pos = nu_sq_pos,
    nu_sq_neg = nu_sq_neg,
    c_0 = c_0,
    r = r,
    method_used = method_used
  )
  return(out)
}


#' Null coefficients for one omitted Pratt-test row
#'
#' Projects the full joint-model coefficient of one predictor onto the
#' remaining predictors, producing the population reduced-model coefficients
#' under \eqn{H_0: \beta_j = 0}.
#'
#' @param beta_vec Length-three joint-model coefficient vector.
#' @param cov_xx Covariance matrix of \eqn{(G,E,H)}.
#' @param row_index Index of the omitted row.
#' @return Length-three coefficient vector with \code{row_index} set to zero.
#' @keywords internal
.PrattRowNullBeta <- function(beta_vec, cov_xx, row_index) {
  keep <- setdiff(seq_along(beta_vec), row_index)
  beta_null <- beta_vec
  beta_null[row_index] <- 0
  projection <- solve(
    cov_xx[keep, keep, drop = FALSE],
    cov_xx[keep, row_index]
  )
  beta_null[keep] <- beta_vec[keep] + as.numeric(projection * beta_vec[row_index])
  return(beta_null)
}


#' Generic saddlepoint p-value for a Pratt index row
#'
#' Under the row-specific null, \eqn{\hat{\kappa}_j} is represented as a
#' linear-plus-quadratic form in the asymptotic Gaussian joint-model
#' coefficient error. This helper evaluates the closed-form CGF after
#' whitening and spectral decomposition, then applies the Lugannani--Rice
#' upper-tail approximation mirrored to a two-sided p-value.
#'
#' @param results Output of \code{PrattIndex(y, g, e)} or a summary-statistic
#'   stand-in with \code{beta}, \code{kappa}, \code{cov_xx},
#'   \code{cov_xx_inv}, \code{var_resid}, \code{var_y}, and \code{n}.
#' @param row_index Row of \eqn{(G,E,H)} to test.
#' @param kappa Optional observed \eqn{\hat{\kappa}_j}; defaults to
#'   \code{results$kappa[row_index]}.
#' @param eps_t Fractional contraction of finite saddle-search endpoints.
#' @param w_floor Threshold on \eqn{|w|} and \eqn{|u|} below which a Gaussian
#'   fallback is used.
#' @return Named list with \code{pval}, \code{p_upper}, saddle diagnostics,
#'   eigenvalue coefficients, the row-specific \code{c_0}, and
#'   \code{method_used}.
#' @keywords internal
.PrattSaddleQuadratic <- function(
    results,
    row_index,
    kappa = NULL,
    eps_t = 1e-6,
    w_floor = 1e-2
) {
  if (is.null(kappa)) {
    kappa <- as.numeric(results$kappa[row_index])
  }

  beta_vec <- as.numeric(results$beta)
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  var_resid <- as.numeric(results$var_resid)
  var_y <- as.numeric(results$var_y)
  n <- as.numeric(results$n)

  beta_null <- .PrattRowNullBeta(
    beta_vec = beta_vec,
    cov_xx = cov_xx,
    row_index = row_index
  )
  c_0 <- as.numeric(cov_xx[row_index, , drop = FALSE] %*% beta_null)

  omega <- (var_resid / n) * cov_xx_inv
  chol_omega <- chol(omega)
  omega_sqrt <- t(chol_omega)

  unit_row <- rep(0, length(beta_vec))
  unit_row[row_index] <- 1
  linear_coef <- (c_0 / var_y) * unit_row
  quad_coef <- (
    outer(unit_row, cov_xx[row_index, ]) +
      outer(cov_xx[row_index, ], unit_row)
  ) / (2 * var_y)

  quad_white <- t(omega_sqrt) %*% quad_coef %*% omega_sqrt
  eig <- eigen(quad_white, symmetric = TRUE)
  alpha <- as.numeric(eig$values)
  nu <- as.numeric(t(eig$vectors) %*% t(omega_sqrt) %*% linear_coef)
  nu_sq <- pmax(0, nu^2)

  K_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- -0.5 * sum(log(1 - 2 * t * alpha)) + 0.5 * t^2 * sum(nu_sq * rho)
    return(out)
  }

  Kp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(alpha * rho) + t * sum(nu_sq * rho * (1 - t * alpha) * rho)
    return(out)
  }

  Kpp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(2 * alpha^2 * rho^2) +
      sum(nu_sq * rho^2 * (1 + 2 * t * alpha * rho))
    return(out)
  }

  alpha_tol <- 1e-14
  neg_alpha <- alpha < -alpha_tol
  pos_alpha <- alpha > alpha_tol
  t_lo <- if (any(neg_alpha)) {
    max(1 / (2 * alpha[neg_alpha]))
  } else {
    -Inf
  }
  t_hi <- if (any(pos_alpha)) {
    min(1 / (2 * alpha[pos_alpha]))
  } else {
    Inf
  }
  t_lo_safe <- if (is.finite(t_lo)) {
    t_lo * (1 - eps_t)
  } else {
    t_lo
  }
  t_hi_safe <- if (is.finite(t_hi)) {
    t_hi * (1 - eps_t)
  } else {
    t_hi
  }

  k_p_0 <- sum(alpha)
  k_pp_0 <- 2 * sum(alpha^2) + sum(nu_sq)

  lower_bound <- t_lo_safe
  if (!is.finite(lower_bound)) {
    lower_bound <- -1
    while ((Kp_fn(lower_bound) - kappa) > 0) {
      lower_bound <- 2 * lower_bound
      if (lower_bound < -1e12) {
        break
      }
    }
  }

  upper_bound <- t_hi_safe
  if (!is.finite(upper_bound)) {
    upper_bound <- 1
    while ((Kp_fn(upper_bound) - kappa) < 0) {
      upper_bound <- 2 * upper_bound
      if (upper_bound > 1e12) {
        break
      }
    }
  }

  saddle <- tryCatch(
    {
      stats::uniroot(
        f = function(t) {
          return(Kp_fn(t) - kappa)
        },
        interval = c(lower_bound, upper_bound),
        tol = 1e-10,
        extendInt = "no"
      )
    },
    error = function(err) {
      return(NULL)
    }
  )

  if (is.null(saddle)) {
    out_fail <- list(
      pval = NA_real_,
      log10pval = NA_real_,
      p_upper = NA_real_,
      t_hat = NA_real_,
      K_t_hat = NA_real_,
      Kpp_t_hat = NA_real_,
      alpha = alpha,
      nu_sq = nu_sq,
      c_0 = c_0,
      method_used = "saddle root failed"
    )
    return(out_fail)
  }

  t_hat <- saddle$root
  k_t_hat <- K_fn(t_hat)
  kpp_t_hat <- Kpp_fn(t_hat)
  w_arg <- 2 * (t_hat * kappa - k_t_hat)
  if (w_arg <= 0) {
    w_val <- 0
  } else {
    w_val <- sign(t_hat) * sqrt(w_arg)
  }
  u_val <- t_hat * sqrt(max(0, kpp_t_hat))

  if (abs(w_val) < w_floor || abs(u_val) < w_floor) {
    p_upper <- stats::pnorm(
      q = (kappa - k_p_0) / sqrt(k_pp_0),
      lower.tail = FALSE
    )
    method_used <- "Gaussian fallback"
  } else {
    p_upper <- stats::pnorm(q = w_val, lower.tail = FALSE) -
      stats::dnorm(x = w_val) * (1 / w_val - 1 / u_val)
    p_upper <- max(0, min(1, p_upper))
    method_used <- "Lugannani-Rice"
  }

  if (is.na(p_upper)) {
    pval <- NA_real_
    log10pval <- NA_real_
  } else if (p_upper <= 0.5) {
    log_p_upper <- stats::pnorm(q = w_val, lower.tail = FALSE, log.p = TRUE)
    if (!is.finite(log_p_upper) || p_upper > 0) {
      log_p_upper <- log(p_upper)
    }
    log_pval <- log(2) + log_p_upper
    pval <- exp(log_pval)
    log10pval <- log_pval / log(10)
  } else {
    pval <- 2 * (1 - p_upper)
    log10pval <- log(pval) / log(10)
  }

  out <- list(
    pval = pval,
    log10pval = log10pval,
    p_upper = p_upper,
    t_hat = t_hat,
    K_t_hat = k_t_hat,
    Kpp_t_hat = kpp_t_hat,
    alpha = alpha,
    nu_sq = nu_sq,
    c_0 = c_0,
    method_used = method_used
  )
  return(out)
}


# ------------------------------------------------------------------------------


#' Pratt Influence Function Test
#'
#' Equivalent to calling \code{\link{PrattTest}} when only per-row inference is
#' required; the latter is preferred as the headline API for Pratt testing from
#' phenotypes, genotype, and exposure jointly. When \code{method = "Saddle"},
#' all rows use row-specific Lugannani--Rice saddlepoint \eqn{p}-values
#' computed from the empirical joint covariance of \eqn{(G, E, H)}. The
#' \code{kappa}, IF SE, and chi-square columns are left unchanged so that the
#' reported effect size and standard error continue to match the standard Pratt
#' statistic.
#'
#' @param y (n x 1) numeric vector. Phenotype.
#' @param g (n x 1) numeric vector. Genotype.
#' @param e (n x 1) numeric vector. Environment.
#' @param method Either \dQuote{Wald} (default; chi-square Wald via the
#'   IF SE), \dQuote{Saddle} (Lugannani--Rice saddlepoint applied to all rows),
#'   or \dQuote{Both} (Wald in \code{pval}; saddlepoint in \code{pval_saddle}).
#' @return Data.frame of results with columns \code{term}, \code{method},
#'   \code{kappa}, \code{se}, \code{chisq}, \code{pval}, \code{log10pval}, and
#'   (when \code{method = "Both"}) \code{pval_saddle}, \code{log10pval_saddle}.
#' @export
PrattIFTest <- function(y, g, e, method = c("Wald", "Saddle", "Both")) {
  method <- match.arg(method)

  # Pratt components.
  results <- PrattIndex(y = y, g = g, e = e)

  # Influence function (always retained as the reported standard error).
  psi <- PrattInfluenceCpp(y = y, g = g, e = e)

  n <- nrow(psi)
  var_kappa_if <- colSums(psi^2) / (n^2)
  se <- sqrt(var_kappa_if)

  out <- data.frame(
    term = c("G", "E", "H"),
    method = c("Wald", "Wald", "Wald"),
    kappa = as.numeric(results$kappa),
    se = as.numeric(se),
    stringsAsFactors = FALSE
  )

  out$chisq <- (out$kappa / out$se)^2
  out$pval <- stats::pchisq(q = out$chisq, df = 1, lower.tail = FALSE)
  out$log10pval <- log(out$pval) / log(10)

  # Degenerate variance: if se is 0 or non-finite, p-value is undefined.
  bad <- (!is.finite(out$se)) | (out$se == 0)
  out$chisq[bad] <- NA_real_
  out$pval[bad] <- NA_real_
  out$log10pval[bad] <- NA_real_

  if (method == "Both") {
    out$pval_saddle <- NA_real_
    out$log10pval_saddle <- NA_real_
  }

  if (method %in% c("Saddle", "Both")) {
    for (row_index in seq_len(nrow(out))) {
      saddle <- .PrattSaddleQuadratic(
        results = results,
        row_index = row_index
      )
      if (method == "Saddle") {
        out$method[row_index] <- "Saddle"
        out$pval[row_index] <- saddle$pval
        out$log10pval[row_index] <- saddle$log10pval
      } else {
        out$pval_saddle[row_index] <- saddle$pval
        out$log10pval_saddle[row_index] <- saddle$log10pval
      }
    }
    # chisq column is preserved as the IF Wald reference; pval comes from
    # the saddlepoint when method = "Saddle". Decoupling kappa/SE from pval
    # is intentional.
  }

  return(out)
}


# ------------------------------------------------------------------------------


#' Resolve genotype moments from summary-stat inputs
#'
#' Helper used by summary-statistic functions to resolve \code{mu_g} and
#' \code{var_g} either from \code{maf} (assuming additive coding 0, 1, 2) or
#' directly from user-provided moments.
#'
#' @param maf Minor allele frequency of G (additive coding 0, 1, 2 assumed).
#' @param mu_g Marginal mean of G under additive coding (0, 1, 2 assumed).
#' @param var_g Marginal variance of G under additive coding (0, 1, 2 assumed).
#' @return List with \code{mu_g} and \code{var_g}.
#' @keywords internal
.ResolveGMoments <- function(maf = NULL, mu_g = NULL, var_g = NULL) {
  if (!is.null(maf)) {
    if (!is.null(mu_g) || !is.null(var_g)) {
      stop("Provide either maf, or mu_g and var_g (not both).")
    }
    if (length(maf) != 1L || !is.numeric(maf) || !is.finite(maf) ||
        maf <= 0 || maf >= 1) {
      stop("maf must be one finite number strictly between 0 and 1.")
    }
    mu_g_out <- 2 * maf
    var_g_out <- 2 * maf * (1 - maf)
    return(list(mu_g = mu_g_out, var_g = var_g_out))
  }

  if (is.null(mu_g) || is.null(var_g)) {
    stop("Must provide either maf, or both mu_g and var_g.")
  }

  if (length(mu_g) != 1L || !is.numeric(mu_g) || !is.finite(mu_g)) {
    stop("mu_g must be one finite number.")
  }
  if (length(var_g) != 1L || !is.numeric(var_g) || !is.finite(var_g) ||
      var_g <= 0) {
    stop("var_g must be one finite positive number.")
  }

  return(list(mu_g = mu_g, var_g = var_g))
}


#' Moments and deltas for Pratt tests under \eqn{G \perp E}
#'
#' Reconstructs the third-order covariance of \eqn{(G,E,H)}, joint-model
#' Pratt indices \eqn{(\kappa_G,\kappa_E,\kappa_H)}, and delta-method SEs using
#' the same population-moment approximation as \code{PrattTestSS}. Plug-in
#' moments and \eqn{N} are threaded into the saddlepoint helpers via a minimal
#' stand-in object when \code{method = "Saddle"} from summary statistics.
#'
#' @param n Sample size.
#' @param bg,be,bh Joint OLS slopes for centered \eqn{G}, \eqn{E}, \eqn{H=G\cdot E}.
#' @param var_y Marginal phenotype variance \eqn{\sigma_Y^2}.
#' @param mu_g Mean of \eqn{G} under additive coding.
#' @param sigma_gg Variance of \eqn{G} under additive coding.
#' @param mean_e,var_e Mean and variance of \eqn{E}.
#' @return Named list suitable for assembling \code{.PrattSaddleH} inputs and
#'   Wald variances (\code{kappa}, \code{sigma_xx}, etc.).
#' @keywords internal
.PrattSSMomentsIndep <- function(n, bg, be, bh, var_y, mu_g, sigma_gg, mean_e, var_e) {

  scalar_input_list <- list(
    n = n, bg = bg, be = be, bh = bh, var_y = var_y,
    mu_g = mu_g, sigma_gg = sigma_gg, mean_e = mean_e, var_e = var_e
  )
  valid_scalars <- vapply(
    scalar_input_list,
    function(x) is.numeric(x) && length(x) == 1L,
    logical(1)
  )
  if (!all(valid_scalars)) {
    stop("All summary-statistic inputs must be numeric scalars.", call. = FALSE)
  }
  scalar_inputs <- unlist(scalar_input_list, use.names = TRUE)
  if (any(!is.finite(scalar_inputs))) {
    stop("All summary-statistic inputs must be finite.", call. = FALSE)
  }
  if (length(n) != 1L || n <= 4 || n != floor(n)) {
    stop("n must be an integer greater than 4.", call. = FALSE)
  }
  if (var_y <= 0 || sigma_gg <= 0 || var_e <= 0) {
    stop("var_y, the genotype variance, and var_e must be positive.", call. = FALSE)
  }

  sigma_ge <- 0
  sigma_ee <- var_e
  mu_e_val <- mean_e
  sigma_gh <- sigma_gg * mu_e_val
  sigma_eh <- sigma_ee * mu_g
  sigma_hh <- sigma_gg * sigma_ee + sigma_ee * (mu_g^2) + sigma_gg * (mu_e_val^2)

  sigma_xx <- matrix(c(
    sigma_gg, sigma_ge, sigma_gh,
    sigma_ge, sigma_ee, sigma_eh,
    sigma_gh, sigma_eh, sigma_hh
  ), 3L, 3L)

  beta_vec <- c(bg, be, bh)
  cov_yx <- as.numeric(sigma_xx %*% beta_vec)

  # Pratt indices κ_j = β_j * cov(Y,X_j) / var(Y)
  kappa_vals <- (beta_vec * cov_yx) / var_y

  explained_var <- as.numeric(t(beta_vec) %*% sigma_xx %*% beta_vec)
  var_resid <- var_y - explained_var
  variance_tol <- sqrt(.Machine$double.eps) * max(1, var_y, explained_var)
  if (var_resid <= variance_tol) {
    stop(
      "The supplied coefficients and predictor moments imply non-positive residual variance.",
      call. = FALSE
    )
  }

  sigma_xx_inv <- solve(sigma_xx)
  var_beta_mat <- (var_resid / n) * sigma_xx_inv

  grad_kappa <- matrix(0, 3L, 3L)
  for (j in 1:3) {
    term <- rep(0, 3)
    term[j] <- cov_yx[j]
    term <- term + beta_vec[j] * sigma_xx[j, ]
    grad_kappa[, j] <- term / var_y
  }

  var_kappa <- numeric(3L)
  for (j in 1:3) {
    var_kappa[j] <- as.numeric(t(grad_kappa[, j]) %*% var_beta_mat %*% grad_kappa[, j])
  }

  bg_null <- bg + mu_e_val * bh
  be_null <- be + mu_g * bh

  saddle_stub <- list(
    beta = beta_vec,
    cov_xx = sigma_xx,
    cov_xx_inv = sigma_xx_inv,
    var_resid = var_resid,
    var_y = var_y,
    beta_null = c(bg_null, be_null),
    n = as.numeric(n),
    kappa = kappa_vals
  )

  return(list(saddle_stub = saddle_stub, var_kappa = var_kappa, kappa_vals = kappa_vals))
}


#' Pratt test from summary statistics
#'
#' Assuming \eqn{G \perp E}, rebuilds covariance among \eqn{(G,E,H)},
#' joint Pratt indices \eqn{(\kappa_G,\kappa_E,\kappa_H)}, and delta-method Wald
#' standard errors analogous to influence-function summaries from individual-level data.
#'
#' With \code{method = "Wald"}, all rows use delta-method Wald chi-square
#' \eqn{p}-values. With \code{method = "Saddle"}, all rows keep the same
#' \code{kappa}, \code{se}, and \code{chisq} columns, but replace \code{pval}
#' with row-specific Lugannani--Rice saddlepoint \eqn{p}-values computed from
#' the same summary-statistic moment reconstruction.
#'
#' @param n Sample size.
#' @param bg Coefficient of G from the joint model Y ~ G + E + H.
#' @param be Coefficient of E from the joint model Y ~ G + E + H.
#' @param bh Coefficient of H (interaction) from the joint model Y ~ G + E + H.
#' @param var_y Marginal variance of the phenotype Y.
#' @param maf Minor allele frequency of G (additive coding 0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param mu_g Marginal mean of G under additive coding (0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param var_g Marginal variance of G under additive coding (0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param mean_e Marginal mean of E.
#' @param var_e Marginal variance of E.
#' @param method Either \dQuote{Wald}, \dQuote{Saddle}, or \dQuote{Both}
#'   (Wald in \code{pval}; saddlepoint in \code{pval_saddle} when \code{Both}).
#'
#' @return Data.frame with \code{term} (G, E, H), \code{method}, \code{kappa}, \code{se},
#'   \code{chisq}, \code{pval}, and \code{log10pval}. With
#'   \code{method = "Both"}, the result also contains \code{pval_saddle} and
#'   \code{log10pval_saddle}; \code{pval} remains the Wald p-value.
#' @export
PrattTestSS <- function(
    n,
    bg,
    be,
    bh,
    var_y,
    maf = NULL,
    mu_g = NULL,
    var_g = NULL,
    mean_e,
    var_e,
    method = c("Wald", "Saddle", "Both")
) {

  # 1. Inference mode: Wald chi-square everywhere vs row-specific saddlepoint p-values.
  method <- match.arg(method)

  # 2. Genotype summaries: μ_G and σ²_G from MAF or direct inputs (additive 0/1/2).
  gm <- .ResolveGMoments(maf = maf, mu_g = mu_g, var_g = var_g)

  # 3. Under G ⊥ E, build Σ_xx for (G,E,H), fitted κ, δ-method Var(κ), and a list
  # that mirrors PrattIndex(...) fields so .PrattSaddleH can reuse the same CGF.
  ss <- .PrattSSMomentsIndep(
    n = n,
    bg = bg,
    be = be,
    bh = bh,
    var_y = var_y,
    mu_g = gm$mu_g,
    sigma_gg = gm$var_g,
    mean_e = mean_e,
    var_e = var_e
  )

  # 4. Delta-method SEs → standard Wald statistic (κ/SE)² and two-sided χ²₁ p-values.
  se <- sqrt(ss$var_kappa)

  out <- data.frame(
    term = c("G", "E", "H"),
    method = rep("Wald", 3L),
    kappa = as.numeric(ss$kappa_vals),
    se = se,
    stringsAsFactors = FALSE
  )
  out$chisq <- (out$kappa / out$se)^2
  out$pval <- stats::pchisq(q = out$chisq, df = 1L, lower.tail = FALSE)
  out$log10pval <- log(out$pval) / log(10)

  # 5. If Var(κ) is zero or unstable, Wald ratio and p-value are undefined.
  bad <- (!is.finite(out$se)) | (out$se == 0)
  out$chisq[bad] <- NA_real_
  out$pval[bad] <- NA_real_
  out$log10pval[bad] <- NA_real_

  if (method == "Both") {
    out$pval_saddle <- NA_real_
    out$log10pval_saddle <- NA_real_
  }

  # 6. Optional all-row saddlepoint p-values (kappa, SE, and chisq unchanged).
  if (method %in% c("Saddle", "Both")) {
    for (row_index in seq_len(nrow(out))) {
      sad <- .PrattSaddleQuadratic(
        results = ss$saddle_stub,
        row_index = row_index
      )
      if (method == "Saddle") {
        out$method[row_index] <- "Saddle"
        out$pval[row_index] <- sad$pval
        out$log10pval[row_index] <- sad$log10pval
      } else {
        out$pval_saddle[row_index] <- sad$pval
        out$log10pval_saddle[row_index] <- sad$log10pval
      }
    }
  }

  return(out)
}
