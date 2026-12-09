# Structure checks for papers/stochastic/data/tvdt_studies.csv.

tvdt <- read.csv(
  here::here("papers", "stochastic", "data", "tvdt_studies.csv"),
  stringsAsFactors = FALSE
)
count_cols <- c("n1", "n2", "n3", "n4")
cut_cols <- c("cut1", "cut2", "cut3")
subset_ids <- c("rich_2020_primary_viral", "rich_2020_primary_nonviral")
main <- tvdt[!tvdt$id %in% subset_ids, ]

test_that("columns are exactly as specified", {
  expect_identical(
    names(tvdt),
    c(
      "id",
      "source",
      "site",
      "western",
      "modality",
      "year",
      "cut1",
      "cut2",
      "cut3",
      "n1",
      "n2",
      "n3",
      "n4",
      "median",
      "mean",
      "sd",
      "hcv",
      "hbv",
      "hcv_majority",
      "include",
      "note"
    )
  )
  expect_false(anyDuplicated(tvdt$id) > 0)
  expect_identical(nrow(tvdt), 24L)
  expect_type(tvdt$western, "logical")
  expect_type(tvdt$hcv_majority, "logical")
  expect_type(tvdt$include, "logical")
})

test_that("band counts reproduce the Nathani Table 2 totals", {
  expect_identical(sum(main$n1), 418L)
  expect_identical(sum(as.matrix(main[count_cols]), na.rm = TRUE), 1196L)
  multi <- main[!is.na(main$cut2), ]
  expect_identical(sum(multi$n1), 269L)
  expect_identical(sum(as.matrix(multi[count_cols]), na.rm = TRUE), 861L)
})

test_that("the two verification rows sum to 49/96/31", {
  ver <- tvdt[tvdt$id %in% c("rich_2020_ucsf", "rich_2020_birmingham"), ]
  expect_equal(colSums(ver[c("n1", "n2", "n3")]), c(n1 = 49, n2 = 96, n3 = 31))
})

test_that("cut-offs are strictly increasing", {
  for (i in seq_len(nrow(tvdt))) {
    cuts <- unlist(tvdt[i, cut_cols])
    cuts <- cuts[!is.na(cuts)]
    expect_true(all(diff(cuts) > 0), info = tvdt$id[i])
  }
})

test_that("filled count columns equal the number of cut-offs plus one", {
  has_cut <- main[!is.na(main$cut1), ]
  n_cuts <- rowSums(!is.na(has_cut[cut_cols]))
  n_counts <- rowSums(!is.na(has_cut[count_cols]))
  expect_identical(n_counts, n_cuts + 1)
  expect_identical(sum(is.na(tvdt$cut1)), 1L)
  expect_identical(tvdt$id[is.na(tvdt$cut1)], "rowe_2014")
})

test_that("hcv_majority is consistent with hcv >= 50", {
  known <- tvdt[!is.na(tvdt$hcv), ]
  expect_identical(known$hcv_majority, known$hcv >= 50)
})

# ----- Fit code (R/tvdt_fit.R) ------------------------------------------------

base_set <- tvdt[tvdt$hcv_majority & tvdt$include, ]

# Study rows in the data-file layout from counts (cut-offs in months).
make_rows <- function(ids, cuts, counts, medians = NA_real_) {
  n_band <- length(cuts) + 1
  cut_df <- as.data.frame(t(c(cuts, rep(NA, 3 - length(cuts)))))
  names(cut_df) <- c("cut1", "cut2", "cut3")
  cnt <- as.data.frame(counts)
  names(cnt) <- c("n1", "n2", "n3", "n4")[seq_len(n_band)]
  for (nm in c("n1", "n2", "n3", "n4")) {
    if (is.null(cnt[[nm]])) cnt[[nm]] <- NA_integer_
  }
  data.frame(
    id = ids,
    cut_df[rep(1, length(ids)), ],
    cnt[c("n1", "n2", "n3", "n4")],
    median = medians,
    hbv = NA_real_,
    row.names = NULL
  )
}

test_that("the reader returns the file and rejects bad rows", {
  d <- tvdt_studies()
  expect_identical(d$id, tvdt$id)
  expect_identical(sum(d$hcv_majority & d$include), 10L)
  bad <- base_set
  bad$cut2[1] <- 2
  expect_error(tvdt_prepare(bad), "increasing")
  bad <- base_set
  bad$n3[1] <- NA
  expect_error(tvdt_prepare(bad), "counts do not match")
  expect_error(tvdt_prepare(tvdt[tvdt$id == "rowe_2014", ]), "cut-off")
})

test_that("Gauss-Hermite nodes integrate Normal moments", {
  gh <- tvdt_gh_nodes(40)
  expect_equal(sum(gh$w), 1, tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$z^2), 1, tolerance = 1e-10)
  expect_equal(sum(gh$w * gh$z^4), 3, tolerance = 1e-9)
})

test_that("band probabilities sum to one in both families", {
  for (fam in c("lognormal", "gamma")) {
    p <- tvdt_band_probs(c(1.5, 3, 9), c(0.5, 1.5), 1.2, fam)
    expect_equal(rowSums(p), c(1, 1), tolerance = 1e-12)
    expect_true(all(p > 0))
  }
})

test_that("a single study with tau fixed matches the two-quantile solution", {
  cuts <- c(2, 5)
  counts <- rbind(c(30, 50, 20))
  d <- make_rows("one", cuts, counts)
  fit <- fit_tvdt(d, use_median = FALSE, tau_fixed = 1e-6)
  z <- qnorm(c(0.3, 0.8))
  sigma <- (log(5) - log(2)) / (z[2] - z[1])
  mu <- log(2) - sigma * z[1]
  expect_equal(fit$est[["M"]], mu, tolerance = 1e-4)
  expect_equal(fit$est[["sigma"]], sigma, tolerance = 1e-4)
})

test_that("40 and 80 quadrature nodes agree on the NLL", {
  for (fam in c("lognormal", "gamma")) {
    par <- if (fam == "lognormal") {
      c(1.4, log(0.55), log(0.94))
    } else {
      c(1.4, log(0.5), log(1.4))
    }
    expect_equal(
      tvdt_nll(par, base_set, fam, n_nodes = 40),
      tvdt_nll(par, base_set, fam, n_nodes = 80),
      tolerance = 1e-9
    )
  }
})

test_that("simulated studies recover M, tau and sigma within 2 SE", {
  set.seed(20261207)
  cuts <- c(1.5, 3, 9)
  m_true <- log(4)
  tau_true <- 0.5
  sigma_true <- 1
  mu_i <- rnorm(30, m_true, tau_true)
  counts <- t(vapply(
    mu_i,
    function(m) {
      rmultinom(1, 200, tvdt_band_probs(cuts, m, sigma_true)[1, ])[, 1]
    },
    numeric(4)
  ))
  d <- make_rows(paste0("s", 1:30), cuts, counts)
  fit <- fit_tvdt(d, use_median = FALSE)
  se <- sqrt(diag(solve(fit$hessian)))
  truth <- c(m_true, log(tau_true), log(sigma_true))
  expect_true(all(abs(fit$par - truth) < 2 * se))
})

test_that("the base-set fit converges from every start to one optimum", {
  fit <- fit_tvdt(base_set)
  expect_true(all(fit$starts$convergence == 0))
  expect_lt(diff(range(fit$starts$nll)), 1e-4)
  expect_true(all(fit$hessian_eigen > 0))
  expect_identical(fit$n_studies, 10L)
  expect_gte(exp(fit$est[["M"]]), 3.0)
  expect_lte(exp(fit$est[["M"]]), 5.5)
  expect_gte(fit$est[["tau"]], 0.2)
  expect_lte(fit$est[["tau"]], 0.9)
  expect_gte(fit$est[["sigma"]], 0.7)
  expect_lte(fit$est[["sigma"]], 1.3)
})

test_that("the gamma family fits the base set from every start", {
  fit <- fit_tvdt(base_set, family = "gamma")
  expect_true(all(fit$starts$convergence == 0))
  expect_lt(diff(range(fit$starts$nll)), 1e-4)
  expect_true(all(fit$hessian_eigen > 0))
})

test_that("the covariate and counts-only variants fit", {
  all_in <- tvdt[tvdt$include & !is.na(tvdt$cut1), ]
  all_in <- all_in[!all_in$id %in% subset_ids, ]
  fit <- fit_tvdt(all_in, covariate = "hbv")
  expect_named(fit$est, c("M", "tau", "sigma", "beta"))
  expect_true(all(fit$starts$convergence == 0))
  fit0 <- fit_tvdt(base_set, use_median = FALSE)
  expect_true(all(fit0$starts$convergence == 0))
})

test_that("fitted shares and medians have the study layout", {
  fit <- fit_tvdt(base_set)
  sh <- tvdt_fitted_shares(fit)
  expect_identical(nrow(sh$medians), 10L)
  per_study <- tapply(sh$bands$fitted, sh$bands$id, sum)
  expect_equal(as.numeric(per_study), rep(1, 10), tolerance = 1e-10)
})

test_that("profile intervals bracket the estimates", {
  fit <- fit_tvdt(base_set)
  pr <- profile_tvdt(fit)
  expect_true(all(pr$lower < pr$estimate & pr$estimate < pr$upper))
})

# ----- Type mapping (R/growth_types.R) ----------------------------------------

test_that("lognormal types: Pi sums to 1 and the band means add to the mean", {
  fit <- fit_tvdt(base_set)
  M <- fit$est[["M"]]
  s <- fit$est[["sigma"]]
  for (kappa in c(0, 0.5, 1)) {
    for (shift in c(1, 15.4 / 5.3)) {
      g <- growth_types_from(M, s, "lognormal", kappa, shift)
      mu_on <- M + log(shift) - kappa * s^2
      pi_k <- g[c("Pi_Fast", "Pi_Int", "Pi_Slow")]
      mt <- g[c("mT_Fast", "mT_Int", "mT_Slow")]
      expect_equal(sum(pi_k), 1, tolerance = 1e-12)
      expect_equal(sum(pi_k * mt), exp(mu_on + s^2 / 2), tolerance = 1e-10)
      expect_equal(g[["Theta_Fast"]], g[["mT_Int"]] / g[["mT_Fast"]])
      expect_equal(g[["Theta_Slow"]], g[["mT_Int"]] / g[["mT_Slow"]])
      expect_gt(g[["Theta_Fast"]], 1)
      expect_lt(g[["Theta_Slow"]], 1)
      expect_equal(
        g[["sojourn_mult"]],
        sum(pi_k / c(g[["Theta_Fast"]], 1, g[["Theta_Slow"]])),
        tolerance = 1e-12
      )
    }
  }
})

test_that("kappa = 0, shift = 1 reproduces the fitted band shares", {
  M <- 1.3
  s <- 0.9
  g <- growth_types_from(M, s, "lognormal")
  expect_equal(
    unname(g[c("Pi_Fast", "Pi_Int", "Pi_Slow")]),
    diff(c(0, stats::plnorm(c(3, 9), M, s), 1)),
    tolerance = 1e-12
  )
  gg <- growth_types_from(log(2), 2.5, "gamma")
  expect_equal(
    unname(gg[c("Pi_Fast", "Pi_Int", "Pi_Slow")]),
    tvdt_band_probs(c(3, 9), log(2), 2.5, "gamma")[1, ],
    tolerance = 1e-12
  )
})

test_that("kappa and shift commute for the lognormal", {
  M <- 1.3
  s <- 0.9
  a <- growth_types_from(M, s, "lognormal", kappa = 0.7, shift = 1.7)
  b <- growth_types_from(M + log(1.7), s, "lognormal", kappa = 0.7, shift = 1)
  d <- growth_types_from(M - 0.7 * s^2, s, "lognormal", kappa = 0, shift = 1.7)
  expect_equal(a, b, tolerance = 1e-12)
  expect_equal(a, d, tolerance = 1e-12)
})

test_that("gamma types: bands, band means and the moment checks", {
  alpha <- 2.4
  B <- log(alpha / 4)
  for (kappa in c(0, 0.5, 1)) {
    for (shift in c(1, 1.7)) {
      g <- growth_types_from(B, alpha, "gamma", kappa, shift)
      a2 <- alpha + kappa
      rate <- exp(B) * shift
      pi_k <- g[c("Pi_Fast", "Pi_Int", "Pi_Slow")]
      mt <- g[c("mT_Fast", "mT_Int", "mT_Slow")]
      expect_equal(sum(pi_k), 1, tolerance = 1e-12)
      # E[1 / R] = rate / (shape - 1) for R ~ Gamma(shape, rate)
      expect_equal(sum(pi_k * mt), rate / (a2 - 1), tolerance = 1e-8)
      # mean of 1/R over the Slow band by the closed form
      slow <- rate / (a2 - 1) * stats::pgamma(1 / 9, a2 - 1, rate)
      expect_equal(g[["mT_Slow"]], slow / g[["Pi_Slow"]], tolerance = 1e-8)
      expect_true(mt[[1]] < 3 && mt[[2]] > 3 && mt[[2]] < 9 && mt[[3]] > 9)
    }
  }
  # shift multiplies the rate of R = 1 / T, i.e. the location of T by shift
  expect_equal(
    growth_types_from(B, alpha, "gamma", 0.5, 1.7),
    growth_types_from(B + log(1.7), alpha, "gamma", 0.5, 1),
    tolerance = 1e-10
  )
  expect_gt(
    growth_types_from(B, alpha, "gamma", 0, 1.7)[["Pi_Slow"]],
    growth_types_from(B, alpha, "gamma", 0, 1)[["Pi_Slow"]]
  )
  # a larger kappa moves mass to faster tumours
  expect_gt(
    growth_types_from(B, alpha, "gamma", 1)[["Pi_Fast"]],
    growth_types_from(B, alpha, "gamma", 0)[["Pi_Fast"]]
  )
  # infinite slow-band mean when the shape is at most 1
  expect_identical(growth_types_from(0, 0.8, "gamma")[["mT_Slow"]], Inf)
})

test_that("variants table has one row per variant with consistent values", {
  all_in <- tvdt[tvdt$include, ]
  rich <- grepl("^rich_2020_(primary|ucsf|birmingham)$", base_set$id)
  fits <- list(
    base = fit_tvdt(base_set),
    no_rich = fit_tvdt(base_set[base_set$id != "rich_2020_primary", ]),
    counts_only = fit_tvdt(base_set, use_median = FALSE),
    gamma = fit_tvdt(base_set, family = "gamma"),
    hbv = fit_tvdt(all_in[!is.na(all_in$hbv), ], covariate = "hbv"),
    western = fit_tvdt(base_set[base_set$western, ]),
    rich_viral = fit_tvdt(rbind(
      base_set[base_set$id != "rich_2020_primary", ],
      tvdt[tvdt$id == "rich_2020_primary_viral", ]
    )),
    validation = fit_tvdt(base_set[!rich, ])
  )
  v <- growth_variants(fits, kappa = 0.4)
  expect_identical(v$variant, c("base", paste0("V", 1:11), "validation_no_rich"))
  expect_equal(rowSums(v[, c("Pi_Fast", "Pi_Int", "Pi_Slow")]), rep(1, 13))
  expect_identical(v$kappa[v$variant %in% c("base", "V3")], c(0.4, 0.4))
  expect_identical(v$kappa[v$variant %in% c("V1", "V2")], c(0, 1))
  expect_identical(v$family[v$variant == "V8"], "gamma")
  expect_equal(v$shift[v$variant == "V3"], 1)
  expect_equal(v$shift[v$variant == "V5"], 11.7 / 6.9)
  expect_equal(v$shift[v$variant == "base"], 15.4 / 5.3)
  expect_equal(
    v$shift[v$variant == "V4"],
    exp(v$sigma[1] * (qnorm(1 - 0.321) - qnorm(1 - 0.509)))
  )
  expect_error(growth_variants(fits[-1], 0), "missing fits")
})

test_that("detected type shares equal the onset shares when all Theta are 1", {
  ty <- growth_types_from(1.3, 0.9)
  ty[c("Theta_Fast", "Theta_Slow")] <- 1
  expect_equal(
    growth_detected_shares(ty, t = 120),
    stats::setNames(unname(ty[c("Pi_Fast", "Pi_Int", "Pi_Slow")]), TYPE_IDS),
    tolerance = 1e-12
  )
  # the trial types override Pi and Theta carried by the base list
  p <- p2_base_params()
  p[c("Pi_Fast", "Pi_Int", "Pi_Slow")] <- list(0.2, 0.3, 0.5)
  expect_equal(
    growth_detected_shares(ty, p, t = 120),
    growth_detected_shares(ty, t = 120)
  )
  # faster tumours leave the detectable stages sooner, so they are under-represented
  real <- growth_types_from(1.3, 0.9)
  expect_lt(growth_detected_shares(real, t = 120)[["Fast"]], real[["Pi_Fast"]])
})

test_that("kappa_model is interior and the objective is unimodal", {
  skip_on_cran()
  f <- fit_tvdt(base_set)
  k <- growth_kappa_model(f$est[[1]], f$est[[3]])
  expect_gt(k$kappa, 0)
  expect_lt(k$kappa, 1.5)
  expect_identical(nrow(k$grid), 31L)
  d <- diff(k$grid$kl)
  expect_identical(sum(diff(sign(d)) != 0), 1L) # one turn: down then up
  expect_equal(sum(k$detected), 1)
  expect_equal(growth_kl(k$observed, k$detected), k$objective, tolerance = 1e-6)
  expect_lte(k$objective, min(k$grid$kl) + 1e-8)
})

test_that("re-running the fits reproduces growth_types_fit.csv", {
  skip_on_cran() # about 30 s
  # The tool selects the stochastic paper; restore the suite's paper afterwards.
  withr::local_options(hcc.paper = getOption("hcc.paper"))
  e <- new.env(parent = globalenv())
  sys.source(here::here("tools", "fit_growth_types.R"), envir = e)
  saved <- read.csv(
    here::here("papers", "stochastic", "data", "growth_types_fit.csv"),
    stringsAsFactors = FALSE
  )
  stored_kappa <- saved$kappa[saved$variant == "base"]
  res <- e$run_growth_fits(kappa = stored_kappa)
  expect_identical(names(saved), names(res$variants))
  expect_identical(saved$variant, res$variants$variant)
  expect_identical(saved$family, res$variants$family)
  num <- vapply(saved, is.numeric, logical(1))
  for (nm in names(saved)[num]) {
    expect_equal(saved[[nm]], res$variants[[nm]], tolerance = 1e-6, info = nm)
  }
  expect_true(all(vapply(res$fits, function(f) f$convergence == 0, logical(1))))
  expect_identical(res$variants$variant[1], "base")
  expect_equal(res$variants$kappa[1], stored_kappa)
  # kappa_model depends on p_0..p_D, which are fitted given the types: the
  # stored kappa is checked against a recomputation with the current parameters
  expect_lte(abs(res$kappa_model$kappa - stored_kappa), 0.02)
})

test_that("growth_types() returns the base row of the variants file", {
  tab <- read.csv(here::here("papers", "stochastic", "data", "growth_types_fit.csv"))
  base <- tab[tab$variant == "base", ]
  gt <- growth_types()
  expect_identical(
    names(gt),
    c("Pi_Fast", "Pi_Int", "Pi_Slow", "Theta_Fast", "Theta_Slow")
  )
  expect_equal(
    unname(gt),
    unlist(
      base[c("Pi_Fast", "Pi_Int", "Pi_Slow", "Theta_Fast", "Theta_Slow")],
      use.names = FALSE
    ),
    tolerance = 1e-12
  )
  expect_equal(sum(gt[1:3]), 1, tolerance = 1e-12)
})

test_that("tvdt_two_band_lognormal() matches the cumulative shares", {
  n <- c(47, 70, 60)
  cuts <- c(90, 365) / TVDT_DAYS_PER_MONTH
  q <- tvdt_two_band_lognormal(n, cuts)
  p <- stats::pnorm((log(cuts) - log(q[["median"]])) / q[["sigma"]])
  expect_equal(p, cumsum(n)[1:2] / sum(n), tolerance = 1e-12)
  expect_error(tvdt_two_band_lognormal(c(1, 2), cuts), "three positive counts")
})

test_that("growth_types() and p2_base_params() read the given files", {
  tab <- read.csv(here::here("papers", "stochastic", "data", "growth_types_fit.csv"))
  tmp <- withr::local_tempfile(fileext = ".csv")
  tab$Pi_Fast[tab$variant == "base"] <- 0.25
  write.csv(tab, tmp, row.names = FALSE)
  expect_identical(growth_types(path = tmp)[["Pi_Fast"]], 0.25)
  expect_identical(p2_base_params(growth_csv = tmp)$Pi_Fast, 0.25)
  expect_identical(p2_base_params()$Pi_Fast, growth_types()[["Pi_Fast"]])
})

test_that("kappa_fixed_point() iterates to the tolerance and stops at the limit", {
  withr::local_options(hcc.paper = getOption("hcc.paper"))
  e <- new.env(parent = globalenv())
  sys.source(here::here("tools", "fit_kappa_fixed_point.R"), envir = e)
  # contraction towards 0.4
  step <- function(k) list(kappa = 0.4 + 0.1 * (k - 0.4), nll = 1)
  r <- e$kappa_fixed_point(step, 0.9, tol = 0.005)
  expect_true(r$converged)
  expect_identical(nrow(r$path), 3L)
  expect_lt(abs(r$kappa - 0.4), 0.005)
  expect_identical(names(r$path), c("round", "kappa_in", "kappa_out", "nll"))
  # no convergence within the round limit
  r2 <- e$kappa_fixed_point(function(k) list(kappa = k + 0.1), 0, max_rounds = 4)
  expect_false(r2$converged)
  expect_identical(nrow(r2$path), 4L)
  expect_equal(r2$kappa, 0.4)
})
