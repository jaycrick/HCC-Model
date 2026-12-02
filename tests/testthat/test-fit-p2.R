# Data overrides of nll_p2() used by the bootstrap (tools/fit_p2_natural_history.R).

fit_base <- p2_base_params()
fit_par <- unlist(fit_base[P2_PAR_NAMES])

test_that("nll_p2 data overrides default to the observed data", {
  cal <- calibration_data_for("stochastic")
  fit_rows <- p2_stage_mix_pred(fit_par, fit_base)
  fit_rows <- fit_rows[fit_rows$use == "fit", ]
  expect_identical(
    nll_p2(fit_par, base = fit_base),
    nll_p2(
      fit_par,
      base = fit_base,
      meds = cal$stage$med,
      dx = cal$dx,
      mix_counts = fit_rows$count
    )
  )
})

test_that("nll_p2 data overrides change the matching terms only", {
  cal <- calibration_data_for("stochastic")
  ref <- attr(nll_p2(fit_par, base = fit_base), "terms")
  dx <- cal$dx
  dx[["Dx_0"]] <- dx[["Dx_0"]] + 3
  new <- attr(
    nll_p2(fit_par, base = fit_base, meds = cal$stage$med + 1, dx = dx),
    "terms"
  )
  expect_false(isTRUE(all.equal(new[["medians"]], ref[["medians"]])))
  expect_false(isTRUE(all.equal(new[["khalili"]], ref[["khalili"]])))
  expect_equal(new[["stage_mix"]], ref[["stage_mix"]])
  expect_equal(new[["nathani"]], ref[["nathani"]])
})

test_that("p2_absorb is a probability vector with positive Dx_0 and Dx_A cells", {
  ab <- p2_absorb(fit_par, fit_base)
  expect_equal(sum(ab), 1)
  expect_true(all(ab[1:2] > 0))
})

test_that("nll_p2 exclude drops a stage-mix fit group and nothing else", {
  ref <- attr(nll_p2(fit_par, base = fit_base), "terms")
  ex <- attr(nll_p2(fit_par, base = fit_base, exclude = "Huang 2018|NS"), "terms")
  expect_lt(ex[["stage_mix"]], ref[["stage_mix"]])
  expect_equal(ex[["medians"]], ref[["medians"]])
  pred <- p2_stage_mix_pred(fit_par, fit_base)
  keep <- pred[
    pred$use == "fit" & !(pred$dataset == "Huang 2018" & pred$group == "NS"),
  ]
  expect_equal(ex[["stage_mix"]], p2_stage_mix_nll(pred, exclude = "Huang 2018|NS"))
  expect_equal(nrow(keep), 9)
})

chain_fixed <- c(fit_par, Sens_C = 0.9, Sens_D = 0.95, Sym_D = 1)
free_default <- setdiff(P2_PAR_NAMES, "Sens_B")
free_sets <- list(
  free_default,
  P2_PAR_NAMES,
  c("p_0", "Sens_A", "Sym_B"),
  c("Sens_0", "Sens_B", "Sym_A", "Sym_C")
)
chain_ok <- function(p, fixed, free) {
  all_v <- fixed
  all_v[names(p)] <- p
  all(diff(all_v[c("Sens_0", "Sens_A", "Sens_B", "Sens_C", "Sens_D")]) >= 0) &&
    all(diff(all_v[c("Sym_A", "Sym_B", "Sym_C", "Sym_D")]) >= 0)
}

test_that("p2_par_to_z and p2_z_to_par round-trip for any free subset", {
  for (free in free_sets) {
    p <- fit_par[free]
    z <- p2_par_to_z(p, free, chain_fixed)
    expect_equal(p2_z_to_par(z, free, chain_fixed), p, tolerance = 1e-12)
  }
})

test_that("the ordering holds for random z", {
  set.seed(1)
  for (free in free_sets) {
    for (i in 1:250) {
      z <- setNames(rnorm(length(free), 0, 4), free)
      p <- p2_z_to_par(z, free, chain_fixed)
      expect_true(all(p >= 1e-6) && all(p <= 1))
      expect_true(chain_ok(p, chain_fixed, free))
    }
  }
})

test_that("a pinned chain member keeps the pin and the ordering", {
  free <- free_default
  nm <- "Sens_A"
  fr <- setdiff(free, nm)
  set.seed(2)
  for (v in c(0.05, 0.3, 0.8)) {
    fx <- chain_fixed
    fx[[nm]] <- v
    for (i in 1:50) {
      p <- p2_z_to_par(setNames(rnorm(length(fr), 0, 4), fr), fr, fx)
      all_v <- c(p, fx[setdiff(names(fx), names(p))])
      expect_equal(all_v[[nm]], v)
      expect_lte(all_v[["Sens_0"]], v)
      expect_true(chain_ok(p, fx, fr))
    }
  }
  # pinning Sens_0 pushes Sens_A above the pin
  fx <- chain_fixed
  fx[["Sens_0"]] <- 0.4
  fr <- setdiff(free, "Sens_0")
  p <- p2_z_to_par(setNames(rnorm(length(fr), 0, 4), fr), fr, fx)
  expect_gt(p[["Sens_A"]], 0.4)
  expect_equal(p2_feasible("Sens_A", free, chain_fixed), c(1e-6, 0.84 - 1e-6))
})

test_that("nathani_centre moves only the Nathani term", {
  ref <- attr(nll_p2(fit_par, base = fit_base), "terms")
  alt <- attr(nll_p2(fit_par, base = fit_base, nathani_centre = 10), "terms")
  same <- setdiff(names(ref), "nathani")
  expect_equal(alt[same], ref[same])
  expect_false(isTRUE(all.equal(alt[["nathani"]], ref[["nathani"]])))
  expect_equal(
    nll_p2(fit_par, base = fit_base, nathani_centre = P2_NATHANI_CENTRE),
    nll_p2(fit_par, base = fit_base)
  )
})
