# File R/tvdt_fit.R
#
# Random-effects fit of per-study tumour volume doubling time (TVDT) data.
# Each study reports counts in TVDT bands (own cut-offs, months) and sometimes
# a median. Study i has location mu_i ~ Normal(M, tau^2); within a study
# log T ~ Normal(mu_i, sigma^2) (lognormal family) or the growth rate 1/T is
# Gamma(alpha, beta_i) with log beta_i ~ Normal(B, tau^2) (gamma family).
# The likelihood is multinomial band counts plus the reported median
# (log m_i ~ Normal(mu_i, pi/2 sigma^2 / N_i)); means, SDs and quartiles never
# enter it. The study location is integrated out by Gauss-Hermite quadrature
# (adaptive rule, nodes by the Golub-Welsch method) and the marginal NLL is minimised by
# multi-start BFGS.
#
# Parameter vector (unconstrained): c(M, log tau, log sigma [, beta]) where, for
# the gamma family, M is B and sigma is the shape alpha. beta is the slope on a
# study covariate (fraction, e.g. hbv / 100) when one is given.
#
# Deterministic (no RNG), base R only.

TVDT_DAYS_PER_MONTH <- 30.4375 # days to months

# ----- Reader -----------------------------------------------------------------

#' Read and validate the per-study TVDT table.
#'
#' Returns every row (also those not in the base set); callers subset on
#' `hcv_majority` and `include`. Stops when a cell is inconsistent: columns,
#' unique ids, cut-offs strictly increasing, one count per band for rows with
#' cut-offs.
#'
#' Ref: papers/stochastic/data/tvdt_studies.csv (Nathani 2021, Tables 1-2;
#' Rich 2020).
tvdt_studies <- function(
  path = here::here("papers", "stochastic", "data", "tvdt_studies.csv")
) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  need <- c(
    "id",
    "cut1",
    "cut2",
    "cut3",
    "n1",
    "n2",
    "n3",
    "n4",
    "median",
    "hbv",
    "hcv_majority",
    "include"
  )
  miss <- setdiff(need, names(d))
  if (length(miss) > 0) {
    stop("tvdt_studies: missing columns: ", paste(miss, collapse = ", "))
  }
  if (anyDuplicated(d$id) > 0) {
    stop("tvdt_studies: duplicated ids")
  }
  tvdt_check_rows(d[!is.na(d$cut1), ])
  d
}

# Validate rows that carry cut-offs (shared by the reader and the fit entry).
tvdt_check_rows <- function(d) {
  cuts <- as.matrix(d[c("cut1", "cut2", "cut3")])
  cnt <- as.matrix(d[c("n1", "n2", "n3", "n4")])
  for (i in seq_len(nrow(d))) {
    ci <- cuts[i, ][!is.na(cuts[i, ])]
    ni <- cnt[i, ][!is.na(cnt[i, ])]
    if (any(ci <= 0) || any(diff(ci) <= 0)) {
      stop("tvdt: cut-offs not positive and increasing: ", d$id[i])
    }
    if (length(ni) != length(ci) + 1 || any(ni < 0)) {
      stop("tvdt: counts do not match cut-offs: ", d$id[i])
    }
  }
  invisible(d)
}

# Rows -> list of per-study records (cut-offs, counts, total, median, covariate).
tvdt_prepare <- function(data, covariate = NULL) {
  if (nrow(data) == 0 || any(is.na(data$cut1))) {
    stop("tvdt: every row needs at least one cut-off")
  }
  if (!is.null(covariate)) {
    data <- data[!is.na(data[[covariate]]), ]
  }
  tvdt_check_rows(data)
  lapply(seq_len(nrow(data)), function(i) {
    ci <- unlist(data[i, c("cut1", "cut2", "cut3")])
    ni <- unlist(data[i, c("n1", "n2", "n3", "n4")])
    ci <- unname(ci[!is.na(ci)])
    ni <- unname(ni[!is.na(ni)])
    list(
      id = data$id[i],
      cuts = ci,
      n = ni,
      N = sum(ni),
      med = data$median[i],
      x = if (is.null(covariate)) 0 else data[[covariate]][i] / 100
    )
  })
}

# ----- Quadrature -------------------------------------------------------------

#' Gauss-Hermite nodes and weights for a standard normal weight.
#'
#' Golub-Welsch: eigenvalues of the Jacobi matrix of the probabilists' Hermite
#' polynomials. Weights sum to 1, so sum(w * f(z)) approximates E f(Z).
#'
#' Ref: Golub and Welsch 1969, Math. Comp. 23:221-230.
tvdt_gh_nodes <- function(n = 40) {
  k <- seq_len(n - 1)
  jac <- matrix(0, n, n)
  jac[cbind(k, k + 1)] <- sqrt(k)
  jac[cbind(k + 1, k)] <- sqrt(k)
  e <- eigen(jac, symmetric = TRUE)
  ord <- order(e$values)
  list(z = e$values[ord], w = e$vectors[1, ord]^2)
}

# Gamma rate from its log, kept finite so extreme trial values give a poor
# likelihood instead of NaN.
tvdt_rate <- function(log_rate) exp(pmin(pmax(log_rate, -200), 200))

# ----- Band probabilities -----------------------------------------------------

#' Band probabilities of TVDT given cut-offs.
#'
#' `loc` is a vector (one value per quadrature node or study); returns a matrix
#' with one row per element of `loc` and length(cuts) + 1 columns (fastest band
#' first). Lognormal: loc = mu, scale = sigma. Gamma on the growth rate 1/T:
#' loc = log beta (rate), scale = shape alpha.
#'
#' Ref: Nathani 2021 (band definitions); Rich 2020 (cut-offs in days).
tvdt_band_probs <- function(cuts, loc, scale, family = c("lognormal", "gamma")) {
  family <- match.arg(family)
  cum <- vapply(
    cuts,
    function(cc) {
      if (family == "lognormal") {
        stats::pnorm((log(cc) - loc) / scale)
      } else {
        stats::pgamma(1 / cc, shape = scale, rate = tvdt_rate(loc), lower.tail = FALSE)
      }
    },
    numeric(length(loc))
  )
  cum <- matrix(cum, nrow = length(loc))
  p <- cbind(cum, 1) - cbind(0, cum)
  pmax(p, 1e-300)
}

# Log-likelihood of one study at each location value (quadrature node).
tvdt_study_loglik <- function(st, loc, scale, family, use_median) {
  p <- tvdt_band_probs(st$cuts, loc, scale, family)
  ll <- as.vector(log(p) %*% st$n)
  if (use_median && !is.na(st$med)) {
    if (family == "lognormal") {
      mean_log <- loc
      sd_log <- sqrt(pi / 2) * scale / sqrt(st$N)
    } else {
      rate <- tvdt_rate(loc)
      r <- stats::qgamma(0.5, shape = scale, rate = rate)
      mean_log <- -log(r)
      sd_log <- 1 / (2 * sqrt(st$N) * stats::dgamma(r, scale, rate = rate) * r)
    }
    ll <- ll + stats::dnorm(log(st$med), mean_log, sd_log, log = TRUE)
  }
  ll
}

# Study locations at standardised positions z: M + beta x_i + tau z.
tvdt_locs <- function(st, par, z) {
  par[[1]] + (if (length(par) >= 4) par[[4]] * st$x else 0) + exp(par[[2]]) * z
}

# Adaptive Gauss-Hermite rule for one study. The study log-likelihood is much
# narrower than the Normal(0, 1) prior on z for large studies, so the standard
# nodes are centred on the posterior mode of z and scaled by its curvature.
# Returns the log quadrature weights (including prior, proposal and scale
# terms) and the log-likelihood at the adapted nodes: the marginal likelihood
# is logsumexp(logw + ll).
tvdt_study_rule <- function(st, par, family, use_median, gh) {
  scale <- exp(par[[3]])
  h <- function(z) {
    v <- tvdt_study_loglik(st, tvdt_locs(st, par, z), scale, family, use_median) +
      stats::dnorm(z, log = TRUE)
    if (is.finite(v)) v else -1e300
  }
  z0 <- stats::optimize(h, c(-10, 10), maximum = TRUE, tol = 1e-9)$maximum
  eps <- 1e-3
  curv <- (h(z0 + eps) - 2 * h(z0) + h(z0 - eps)) / eps^2
  s <- 1 / sqrt(max(-curv, 1e-6))
  z <- z0 + s * gh$z
  list(
    z = z,
    logw = log(gh$w) +
      stats::dnorm(z, log = TRUE) -
      stats::dnorm(gh$z, log = TRUE) +
      log(s),
    ll = tvdt_study_loglik(st, tvdt_locs(st, par, z), scale, family, use_median)
  )
}

#' Marginal negative log-likelihood of the random-effects model.
#'
#' `par` = c(M, log tau, log sigma [, beta]); `data` is a data frame of study
#' rows (see tvdt_studies); `covariate` names a column in percent (used as a
#' fraction; rows with NA are dropped). The study location is integrated out by
#' adaptive Gauss-Hermite quadrature (`n_nodes` nodes per study) with
#' log-sum-exp.
#'
#' Ref: Nathani 2021; Rich 2020 (data); Golub and Welsch 1969 (quadrature);
#' Pinheiro and Bates 1995, J. Comput. Graph. Stat. 4:12-35 (adaptive rule).
tvdt_nll <- function(
  par,
  data,
  family = c("lognormal", "gamma"),
  use_median = TRUE,
  covariate = NULL,
  n_nodes = 40,
  gh = tvdt_gh_nodes(n_nodes)
) {
  family <- match.arg(family)
  studies <- if (is.list(data) && is.null(names(data))) {
    data
  } else {
    tvdt_prepare(data, covariate)
  }
  total <- 0
  for (st in studies) {
    r <- tvdt_study_rule(st, par, family, use_median, gh)
    v <- r$logw + r$ll
    mx <- max(v)
    total <- total + mx + log(sum(exp(v - mx)))
  }
  -total
}

# ----- Fit --------------------------------------------------------------------

# Deterministic starts: (location, log tau, log scale[, beta]).
tvdt_starts <- function(family, covariate) {
  med <- c(2, 3, 4.5, 6, 8, 4)
  tau <- c(0.2, 0.5, 0.3, 0.8, 0.4, 0.6)
  if (family == "lognormal") {
    s <- cbind(log(med), log(tau), log(c(0.8, 1, 1.2, 0.9, 1.1, 1)))
  } else {
    alpha <- c(1, 1.5, 2, 3, 1, 2)
    s <- cbind(log(alpha * med), log(tau), log(alpha))
  }
  if (!is.null(covariate)) {
    s <- cbind(s, 0)
  }
  s
}

tvdt_par_names <- function(family, covariate) {
  c(
    if (family == "lognormal") c("M", "tau", "sigma") else c("B", "tau", "alpha"),
    if (!is.null(covariate)) "beta"
  )
}

#' Fit the random-effects TVDT model.
#'
#' Multi-start BFGS (six deterministic starts) on the marginal NLL. With
#' `tau_fixed` set, tau is held at that value and only (location, scale) are
#' estimated (used for a single study). Returns the best fit, the NLL and
#' convergence code of every start, and the eigenvalues of the Hessian of the
#' NLL on the unconstrained scale at the best start.
#'
#' Ref: Nathani 2021; Rich 2020 (data); Nocedal and Wright 2006, ch. 6 (BFGS).
fit_tvdt <- function(
  data,
  family = c("lognormal", "gamma"),
  use_median = TRUE,
  covariate = NULL,
  n_nodes = 40,
  tau_fixed = NULL
) {
  family <- match.arg(family)
  studies <- tvdt_prepare(data, covariate)
  gh <- tvdt_gh_nodes(n_nodes)
  starts <- tvdt_starts(family, covariate)
  free <- if (is.null(tau_fixed)) {
    seq_len(ncol(starts))
  } else {
    setdiff(seq_len(ncol(starts)), 2)
  }
  expand <- function(p) {
    full <- numeric(ncol(starts))
    full[free] <- p
    if (!is.null(tau_fixed)) {
      full[2] <- log(tau_fixed)
    }
    full
  }
  obj <- function(p) {
    v <- tvdt_nll(expand(p), studies, family, use_median, covariate, gh = gh)
    if (is.finite(v)) v else 1e10
  }
  runs <- lapply(seq_len(nrow(starts)), function(s) {
    stats::optim(
      starts[s, free],
      obj,
      method = "BFGS",
      hessian = TRUE,
      control = list(maxit = 1000, reltol = 1e-13)
    )
  })
  nlls <- vapply(runs, function(r) r$value, numeric(1))
  best <- runs[[which.min(nlls)]]
  full <- expand(best$par)
  nm <- tvdt_par_names(family, covariate)
  est <- c(full[1], exp(full[2]), exp(full[3]), full[-(1:3)])
  names(est) <- nm
  names(full) <- c(nm[1], "log_tau", paste0("log_", nm[3]), nm[-(1:3)])
  list(
    family = family,
    use_median = use_median,
    covariate = covariate,
    n_nodes = n_nodes,
    tau_fixed = tau_fixed,
    data = data,
    est = est,
    par = full,
    nll = best$value,
    starts = data.frame(
      start = seq_along(runs),
      nll = nlls,
      convergence = vapply(runs, function(r) r$convergence, numeric(1))
    ),
    convergence = best$convergence,
    hessian = best$hessian,
    hessian_eigen = eigen(best$hessian, symmetric = TRUE, only.values = TRUE)$values,
    n_studies = length(studies),
    n_tumours = sum(vapply(studies, function(s) s$N, numeric(1)))
  )
}

#' Profile-likelihood intervals for the fitted parameters.
#'
#' For each parameter in `which` (M or B, tau, sigma or alpha, beta) the
#' parameter is fixed on a grid and the others re-optimised; the interval is
#' where the profile NLL is within `delta` (1.92 = 95%) of the minimum, found
#' by root-finding. tau has a lower limit of 0, reported when the profile at a
#' negligible tau stays inside the interval.
#'
#' Ref: Pawitan 2001, In All Likelihood, ch. 9 (profile likelihood).
profile_tvdt <- function(fit, which = c("M", "tau", "sigma"), delta = 1.92) {
  nm <- names(fit$est)
  which <- vapply(
    which,
    function(w) {
      if (w == "M" && nm[1] == "B") {
        "B"
      } else if (w == "sigma" && nm[3] == "alpha") {
        "alpha"
      } else {
        w
      }
    },
    character(1)
  )
  studies <- tvdt_prepare(fit$data, fit$covariate)
  gh <- tvdt_gh_nodes(fit$n_nodes)
  log_scale <- c(FALSE, TRUE, TRUE, FALSE)[seq_along(nm)]
  # value on the natural scale -> profile NLL
  prof <- function(k, value) {
    start <- fit$par
    free <- setdiff(seq_along(start), k)
    if (!is.null(fit$tau_fixed)) {
      free <- setdiff(free, 2)
    }
    obj <- function(p) {
      full <- start
      full[free] <- p
      full[k] <- if (log_scale[k]) log(value) else value
      v <- tvdt_nll(full, studies, fit$family, fit$use_median, fit$covariate, gh = gh)
      if (is.finite(v)) v else 1e10
    }
    stats::optim(
      start[free],
      obj,
      method = "BFGS",
      control = list(maxit = 500, reltol = 1e-12)
    )$value
  }
  one <- function(w) {
    k <- match(w, nm)
    est <- fit$est[[k]]
    g <- function(v) prof(k, v) - fit$nll - delta
    side <- function(dir) {
      if (log_scale[k]) {
        lo_floor <- if (dir < 0 && nm[k] == "tau") 1e-4 else NA
        step <- 0.15
        v <- est
        for (i in 1:60) {
          nxt <- exp(log(v) + dir * step)
          if (dir < 0 && !is.na(lo_floor) && nxt < lo_floor) {
            return(
              if (g(lo_floor) < 0) {
                0
              } else {
                stats::uniroot(g, c(lo_floor, v), tol = 1e-6)$root
              }
            )
          }
          if (g(nxt) > 0) {
            return(stats::uniroot(g, sort(c(nxt, v)), tol = 1e-6)$root)
          }
          v <- nxt
        }
        return(NA_real_)
      }
      step <- 0.1
      v <- est
      for (i in 1:60) {
        nxt <- v + dir * step
        if (g(nxt) > 0) {
          return(stats::uniroot(g, sort(c(nxt, v)), tol = 1e-6)$root)
        }
        v <- nxt
      }
      NA_real_
    }
    data.frame(parameter = w, estimate = est, lower = side(-1), upper = side(1))
  }
  do.call(rbind, lapply(which, one))
}

#' Fitted against observed band shares and medians, per study.
#'
#' The study location is its posterior mean given the study data and the fitted
#' (M, tau, sigma): the node-weighted mean of mu_i (log beta_i for the gamma
#' family). Fitted shares and median are evaluated at that location. Returns a
#' list with `bands` (one row per study and band) and `medians`.
#'
#' Ref: Nathani 2021; Rich 2020 (observed counts and medians).
tvdt_fitted_shares <- function(fit) {
  studies <- tvdt_prepare(fit$data, fit$covariate)
  gh <- tvdt_gh_nodes(fit$n_nodes)
  scale <- exp(fit$par[[3]])
  bands <- list()
  meds <- list()
  for (st in studies) {
    r <- tvdt_study_rule(st, fit$par, fit$family, fit$use_median, gh)
    lw <- r$logw + r$ll
    post <- exp(lw - max(lw))
    post <- post / sum(post)
    loc_i <- sum(post * tvdt_locs(st, fit$par, r$z))
    p <- tvdt_band_probs(st$cuts, loc_i, scale, fit$family)[1, ]
    bands[[st$id]] <- data.frame(
      id = st$id,
      band = seq_along(st$n),
      observed = st$n / st$N,
      fitted = p
    )
    fitted_med <- if (fit$family == "lognormal") {
      exp(loc_i)
    } else {
      1 / stats::qgamma(0.5, shape = scale, rate = tvdt_rate(loc_i))
    }
    meds[[st$id]] <- data.frame(
      id = st$id,
      N = st$N,
      observed = st$med,
      fitted = fitted_med
    )
  }
  list(bands = do.call(rbind, unname(bands)), medians = do.call(rbind, unname(meds)))
}

#' Exact two-quantile lognormal from band counts at two cut-offs.
#'
#' For a study with counts `n` in three bands cut at `cuts` (months), the
#' lognormal whose cumulative probabilities at the two cut-offs equal the
#' observed cumulative shares: sigma = (log c2 - log c1) / (z2 - z1) and
#' mu = log c1 - sigma z1, with z the standard normal quantiles of the cumulative
#' shares. Returns the median exp(mu) and sigma.
#'
#' Ref: Rich 2020, Table 1 (band counts by aetiology).
tvdt_two_band_lognormal <- function(n, cuts) {
  if (length(n) != 3 || length(cuts) != 2 || any(n <= 0) || cuts[[2]] <= cuts[[1]]) {
    stop(
      "tvdt_two_band_lognormal: need three positive counts and two increasing cut-offs"
    )
  }
  z <- stats::qnorm(cumsum(n)[1:2] / sum(n))
  sigma <- (log(cuts[[2]]) - log(cuts[[1]])) / (z[[2]] - z[[1]])
  mu <- log(cuts[[1]]) - sigma * z[[1]]
  c(median = exp(mu), sigma = sigma)
}
