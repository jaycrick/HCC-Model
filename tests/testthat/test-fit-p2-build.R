# Building blocks of the paper-2 fit (R/fit_p2.R).

test_that("the profile crossing recovers the limits of an exact quadratic", {
  m <- 0.3
  s <- 0.05
  v <- seq(0.05, 0.6, by = 0.005)
  d <- (v - m)^2 / (2 * s^2)
  half <- s * sqrt(2 * P2_PROFILE_DELTA)
  lo <- v[v <= m]
  hi <- v[v >= m]
  expect_equal(p2_profile_crossing(lo, d[v <= m], "lower"), m - half, tolerance = 1e-3)
  expect_equal(p2_profile_crossing(hi, d[v >= m], "upper"), m + half, tolerance = 1e-3)
  # linear in the value: the interpolation is exact
  expect_equal(p2_profile_crossing(c(0, 1, 2), c(0, 1, 3), "upper", 2), 1.5)
  # no crossing before the end of the grid
  expect_true(is.na(p2_profile_crossing(c(0, 1, 2), c(0, 0.5, 1), "upper")))
})

test_that("p2_profile_intervals finds both sides per parameter", {
  v <- seq(0, 1, by = 0.01)
  prof <- data.frame(param = "a", value = v, delta = (v - 0.5)^2 / (2 * 0.1^2))
  iv <- p2_profile_intervals(prof, c(a = 0.5), "a")
  half <- 0.1 * sqrt(2 * P2_PROFILE_DELTA)
  expect_equal(unname(iv["a", ]), c(0.5 - half, 0.5 + half), tolerance = 1e-3)
})

test_that("the start design is deterministic, inside the box and free of the centre", {
  free <- setdiff(P2_PAR_NAMES, "Sens_B")
  zb <- p2_z_bounds(free)
  z0 <- setNames(seq(-1, 1, length.out = length(free)), free)
  a <- p2_start_design(z0, zb$lo, zb$hi)
  b <- p2_start_design(z0, zb$lo, zb$hi)
  expect_identical(a, b)
  expect_length(a$starts, 8 + P2_N_DISPERSED_STARTS)
  expect_identical(a$labels[1:2], c("csv", "perturb1"))
  expect_identical(a$starts[[1]], z0)
  for (z in a$starts) {
    expect_identical(names(z), free)
    expect_true(all(z >= zb$lo & z <= zb$hi))
  }
  far <- a$starts[9:length(a$starts)]
  expect_true(all(vapply(
    far,
    function(z) all(abs(z) <= P2_START_Z_HALF_WIDTH),
    logical(1)
  )))
  # the dispersed starts do not move with the centre
  z1 <- z0 + 2
  expect_identical(p2_start_design(z1, zb$lo, zb$hi)$starts[9:16], far)
  # and they are distinct
  expect_equal(nrow(unique(do.call(rbind, far))), P2_N_DISPERSED_STARTS)
})

test_that("p2_halton gives the van der Corput values in base 2 and 3", {
  h <- p2_halton(4, 2)
  expect_equal(h[, 1], c(1 / 2, 1 / 4, 3 / 4, 1 / 8))
  expect_equal(h[, 2], c(1 / 3, 2 / 3, 1 / 9, 4 / 9))
  expect_identical(p2_halton(3, 2, skip = 1L), h[2:4, 1:2][1:3, ] * 1)
})

stored_fit <- function() {
  readRDS(here::here("papers", "stochastic", "data-derived", "p2_nh_fit.rds"))
}

test_that("draw_p2_datasets is deterministic under the seed and keeps the RNG state", {
  fit <- stored_fit()
  base <- p2_base_params()
  set.seed(99)
  state <- .Random.seed
  a <- draw_p2_datasets(2, fit$mle, base, P2_NH_SEED, base_fixed = fit$base_fixed)
  expect_identical(.Random.seed, state)
  b <- draw_p2_datasets(2, fit$mle, base, P2_NH_SEED, base_fixed = fit$base_fixed)
  expect_identical(a, b)
  expect_length(a, 2)
  expect_named(a[[1]], c("meds", "dx", "mix_counts", "nathani_centre"))
  expect_identical(attr(a, "recipe")$seed, P2_NH_SEED)
})

test_that("draw_p2_datasets counts follow the fitted multinomials", {
  fit <- stored_fit()
  base <- p2_base_params()
  B <- 200
  d <- draw_p2_datasets(B, fit$mle, base, P2_NH_SEED)
  pred <- p2_stage_mix_pred(fit$mle, base)
  pred <- pred[pred$use == "fit", ]
  cnt <- do.call(rbind, lapply(d, `[[`, "mix_counts"))
  expect_equal(ncol(cnt), nrow(pred))
  sd_mean <- sqrt(pred$n * pred$pred * (1 - pred$pred) / B)
  z <- (colMeans(cnt) - pred$n * pred$pred) / pmax(sd_mean, 1e-9)
  expect_true(all(abs(z) < 4.5))
  # each group's counts sum to its n
  key <- paste(pred$dataset, pred$group)
  for (g in unique(key)) {
    expect_true(all(rowSums(cnt[, key == g, drop = FALSE]) == pred$n[key == g][1]))
  }
  # Khalili cells: Dx_0 binomial around n * absorb[1]
  ab <- p2_absorb(fit$mle, base)
  dx0 <- vapply(d, function(x) x$dx[["Dx_0"]], numeric(1))
  n_early <- d[[1]]$dx[["n_early"]]
  expect_lt(
    abs(mean(dx0) - n_early * ab[1]),
    4.5 * sqrt(n_early * ab[1] * (1 - ab[1]) / B)
  )
  # the Nathani centre is lognormal around the fitted sojourn
  pt <- p2_par_types(fit$mle, base)
  soj <- sum(pt$w / vapply(pt$types, function(p) p[[1]], numeric(1)))
  lc <- log(vapply(d, `[[`, numeric(1), "nathani_centre"))
  expect_lt(abs(mean(lc) - log(soj)), 4.5 * P2_NATHANI_SD / sqrt(B))
  expect_lt(abs(sd(lc) / P2_NATHANI_SD - 1), 0.3)
})

fake_fit <- function(profile = TRUE) {
  set.seed(1)
  free <- c("p_0", "p_D")
  draws <- cbind(p_0 = runif(100, 0.1, 0.3), p_D = runif(100, 0.12, 0.2))
  fit <- list(mle = c(p_0 = 0.2, p_D = 0.16), free = free, boot = list(draws = draws))
  if (profile) {
    fit$profiles <- list(
      interval = rbind(
        p_0 = c(lower = 0.11, upper = 0.31),
        p_D = c(lower = 0.134, upper = 0.187)
      )
    )
  }
  fit
}

test_that("p2_param_rows uses percentiles except for the profile-interval parameters", {
  fit <- fake_fit()
  rows <- p2_param_rows(fit)
  expect_identical(rows$PARAMETER, c("p_0", "p_D"))
  expect_equal(rows$POINT, c(0.2, 0.16))
  q <- unname(quantile(fit$boot$draws[, "p_0"], c(0.025, 0.975)))
  expect_equal(c(rows$LOWER[1], rows$UPPER[1]), q)
  expect_equal(c(rows$LOWER[2], rows$UPPER[2]), c(0.134, 0.187))
  expect_identical(P2_PROFILE_INTERVAL_PARAMS, "p_D")
})

test_that("p2_param_rows stops clearly without the profile or the bootstrap", {
  expect_error(
    p2_param_rows(fake_fit(profile = FALSE)),
    "profile-likelihood interval of p_D"
  )
  open_side <- fake_fit()
  open_side$profiles$interval["p_D", "upper"] <- NA
  expect_error(p2_param_rows(open_side), "p_D")
  no_boot <- fake_fit()
  no_boot$boot <- NULL
  expect_error(p2_param_rows(no_boot), "bootstrap")
  # a fit that does not free p_D needs no profile
  fit <- fake_fit(profile = FALSE)
  fit$free <- "p_0"
  fit$boot$draws <- fit$boot$draws[, "p_0", drop = FALSE]
  expect_identical(p2_param_rows(fit)$PARAMETER, "p_0")
})

test_that("p2_write_param_rows changes only the named rows and keeps the BOM", {
  tmp <- withr::local_tempfile(fileext = ".csv")
  txt <- paste0(
    "\ufeffPARAMETER,POINT,LOWER,UPPER\n",
    "p_HCC,0.022,0.004,0.04\n",
    "p_0,0.1,0.05,0.2\n",
    "Sens_A,0.5,0.4,0.6\n",
    "Mu_bg,0.00168,0.00084,0.0029\n"
  )
  writeBin(charToRaw(txt), tmp)
  rows <- data.frame(
    PARAMETER = c("Sens_A", "p_0"),
    POINT = c(0.6797491421526, 0.1474963664828),
    LOWER = c(0.46121601369236, 0.07929874954235),
    UPPER = c(0.83999916, 0.2685541026745)
  )
  p2_write_param_rows(tmp, rows)
  got <- readBin(tmp, "raw", file.info(tmp)$size)
  want <- paste0(
    "﻿PARAMETER,POINT,LOWER,UPPER\np_HCC,0.022,0.004,0.04\n",
    "p_0,0.1474963665,0.07929874954,0.2685541027\n",
    "Sens_A,0.6797491422,0.4612160137,0.83999916\n",
    "Mu_bg,0.00168,0.00084,0.0029\n"
  )
  expect_identical(got, charToRaw(want))
  expect_identical(got[1:3], as.raw(c(0xef, 0xbb, 0xbf)))
  expect_error(
    p2_write_param_rows(
      tmp,
      data.frame(PARAMETER = "nope", POINT = 1, LOWER = 1, UPPER = 1)
    ),
    "not found"
  )
})

test_that("p2_write_param_rows keeps CRLF line endings", {
  tmp <- withr::local_tempfile(fileext = ".csv")
  writeBin(charToRaw("PARAMETER,POINT,LOWER,UPPER\r\np_0,1,0,2\r\np_A,3,2,4\r\n"), tmp)
  p2_write_param_rows(
    tmp,
    data.frame(PARAMETER = "p_0", POINT = 0.5, LOWER = 0.25, UPPER = 0.75)
  )
  expect_identical(
    rawToChar(readBin(tmp, "raw", file.info(tmp)$size)),
    "PARAMETER,POINT,LOWER,UPPER\r\np_0,0.5,0.25,0.75\r\np_A,3,2,4\r\n"
  )
})

test_that("rewriting Parameters.csv from the stored rows leaves it byte-identical", {
  csv <- here::here("papers", "stochastic", "data", "Parameters.csv")
  tmp <- withr::local_tempfile(fileext = ".csv")
  file.copy(csv, tmp)
  fit <- stored_fit()
  skip_if(is.null(fit$param_rows), "p2_nh_fit.rds has no param_rows")
  p2_write_param_rows(tmp, fit$param_rows)
  expect_identical(
    readBin(tmp, "raw", file.info(tmp)$size),
    readBin(csv, "raw", file.info(csv)$size)
  )
  # the rows are what p2_param_rows() builds from the stored fit
  expect_equal(p2_param_rows(fit), fit$param_rows)
})
