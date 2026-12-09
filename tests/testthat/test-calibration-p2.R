# Paper-2 likelihood (R/calibration_p2.R); MODEL_NOTES N-04, N-06.

p2_base <- p2_base_params()
p2_par <- unlist(p2_base[P2_PAR_NAMES])

test_that("p2_base_params has the documented growth types and mortality", {
  gt <- p2_growth_types()
  expect_equal(unlist(p2_base[names(gt)]), gt)
  expect_equal(p2_base$Mu_bg, 0.00168)
  expect_equal(unlist(p2_base[MORT_HCC_NAMES]), setNames(rep(0, 4), MORT_HCC_NAMES))
  expect_equal(p2_base$Conf_p, 1)
  pis <- unname(round(gt[c("Pi_Fast", "Pi_Int", "Pi_Slow")], 4))
  expect_equal(pis, c(0.1351, 0.3904, 0.4745))
})

test_that("single-type medians are bit-identical to loglik_medians()", {
  p5 <- csv_par[1:5]
  expect_identical(
    loglik_medians_p2(list(p5), 1, calibration_data$stage$med),
    loglik_medians(csv_par, calibration_data$stage$med)
  )
})

test_that("dmixhypogeom is a density and reduces to dhypogeom", {
  pl <- list(c(0.3, 0.2), c(0.6, 0.4), c(0.15, 0.1))
  w <- c(0.3, 0.5, 0.2)
  x <- 0:400
  d <- vapply(x, dmixhypogeom, numeric(1), probs_list = pl, w = w)
  expect_equal(sum(d), 1, tolerance = 1e-8)
  i <- c(1, 10, 50)
  expect_equal(
    cumsum(d)[i],
    vapply(x[i], pmixhypogeom, numeric(1), probs_list = pl, w = w)
  )
  expect_identical(
    dmixhypogeom(7, list(c(0.3, 0.2)), 1),
    exp(hypogeom::dhypogeom(7, c(0.3, 0.2), log = TRUE))
  )
  expect_equal(dmixhypogeom(7, pl, w, log = TRUE), log(dmixhypogeom(7, pl, w)))
})

test_that("exact median pmf matches enumeration of the order statistic", {
  pl <- list(c(0.5, 0.4), c(0.8, 0.6))
  w <- c(0.4, 0.6)
  n <- 5
  j <- 3
  # P(X_(3) = x): a draws below x, b at x, with a < 3 <= a + b (n = 5)
  brute <- function(x) {
    lo <- pmixhypogeom(x - 1, pl, w)
    eq <- dmixhypogeom(x, pl, w)
    hi <- 1 - lo - eq
    tot <- 0
    for (a in 0:(n - 1)) {
      for (b in 0:(n - a)) {
        if (a < 3 && a + b >= 3) {
          tot <- tot + dmultinom(c(a, b, n - a - b), prob = c(lo, eq, hi))
        }
      }
    }
    tot
  }
  xs <- 0:40
  ex <- vapply(
    xs,
    p2_exact_median_pmf,
    numeric(1),
    probs_list = pl,
    w = w,
    mlen = n,
    j = j
  )
  expect_equal(ex, vapply(xs, brute, numeric(1)), tolerance = 1e-10)
  expect_equal(sum(ex), 1, tolerance = 1e-6)
})

test_that("nll_p2 reproduces neg_log_lik() with types off and paper-1 terms", {
  p8 <- csv_par
  par11 <- c(
    p8[1:7],
    Sens_B = 0.84,
    Sym_A = p8[[8]],
    Sym_B = SYM_B_RATIO * p8[[8]],
    Sym_C = 0.3
  )
  names(par11) <- P2_PAR_NAMES
  v <- nll_p2(par11, terms = c("medians", "khalili", "hong_analytic"), types = FALSE)
  expect_equal(as.numeric(v), neg_log_lik(p8, n_sym = 156), tolerance = 1e-10)
  expect_named(attr(v, "terms"), c("medians", "khalili", "hong_analytic"))
})

test_that("nll_p2 returns NaN outside [0, 1]", {
  bad <- p2_par
  bad[["Sym_C"]] <- 1.1
  expect_true(is.nan(nll_p2(bad)))
  bad[["Sym_C"]] <- -0.1
  expect_true(is.nan(nll_p2(bad)))
})

test_that("stage-mix predictions are proportions with sensible ordering", {
  pr <- p2_stage_mix_pred(p2_par)
  expect_equal(
    nrow(pr),
    nrow(read.csv(here::here("papers/stochastic/data/stage_mix_targets.csv")))
  )
  expect_true(all(pr$pred >= 0 & pr$pred <= 1))
  key <- paste(pr$dataset, pr$group)
  expect_equal(
    as.vector(tapply(pr$pred, key, sum)),
    rep(1, length(unique(key))),
    tolerance = 1e-10
  )
  # consistent6 (Huang S) has a larger 0/A share than none (Haq never_enrolled)
  early <- function(d, g) {
    sum(pr$pred[pr$dataset == d & pr$group == g & pr$stage %in% c("0", "A", "0A")])
  }
  expect_gt(early("Huang 2018", "S"), early("Haq 2021", "never_enrolled"))
  expect_gt(early("Huang 2018", "S"), early("Huang 2018", "NS"))
})

test_that("nll_p2 full evaluation is finite; timing and median_lik difference", {
  t0 <- Sys.time()
  v <- nll_p2(p2_par)
  message(
    "nll_p2 evaluation: ",
    round(as.numeric(Sys.time() - t0, units = "secs"), 3),
    " s"
  )
  expect_true(is.finite(v))
  expect_equal(sum(attr(v, "terms")), as.numeric(v))
  ve <- nll_p2(p2_par, terms = "medians", median_lik = "exact")
  expect_true(is.finite(ve))
})

test_that("smoke fit: Nelder-Mead from two starts runs and is finite", {
  skip_on_cran()
  starts <- list(p2_par, pmin(pmax(p2_par * 0.8, 1e-3), 1 - 1e-3))
  obj <- function(x) {
    v <- nll_p2(setNames(x, P2_PAR_NAMES), base = p2_base)
    if (is.finite(v)) as.numeric(v) else 1e10
  }
  for (st in starts) {
    fit <- optim(st, obj, method = "Nelder-Mead", control = list(maxit = 200))
    expect_true(is.finite(fit$value))
    expect_true(all(is.finite(fit$par)))
    message("smoke fit: start NLL ", round(obj(st), 3), " -> ", round(fit$value, 3))
  }
})
