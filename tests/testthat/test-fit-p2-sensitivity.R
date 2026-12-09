# Sensitivity table of the natural-history fit
# (papers/stochastic/data/nh_fit_sensitivity.csv, tools/fit_p2_sensitivity.R).

sens_csv <- here::here("papers", "stochastic", "data", "nh_fit_sensitivity.csv")
sens_fit <- here::here("papers", "stochastic", "data-derived", "p2_nh_fit.rds")

test_that("the run list covers base, V1, V2, V3, V5, V6 and the penalty runs", {
  runs <- p2_sensitivity_runs()
  expect_identical(
    runs$label,
    c("base", "V1", "V2", "V3", "V5", "V6", "no_sojourn_penalty", "centre_x_shift")
  )
  expect_false(grepl("nathani", runs$terms[runs$label == "no_sojourn_penalty"]))
  shift <- utils::read.csv(do.call(here::here, as.list(GROWTH_FIT_CSV)))
  shift <- shift$shift[shift$variant == "base"]
  expect_equal(runs$nathani_centre[8], P2_NATHANI_CENTRE * shift)
})

test_that("p2_base_params() reads the growth types of a variant", {
  v1 <- p2_base_params(variant = "V1")
  tab <- utils::read.csv(do.call(here::here, as.list(GROWTH_FIT_CSV)))
  expect_equal(v1$Pi_Slow, tab$Pi_Slow[tab$variant == "V1"])
  expect_false(isTRUE(all.equal(v1$Pi_Slow, p2_base_params()$Pi_Slow)))
})

test_that("the base row of the sensitivity CSV equals the stored fit to 1e-6", {
  skip_if_not(file.exists(sens_csv), "nh_fit_sensitivity.csv not present")
  tab <- utils::read.csv(sens_csv)
  fit <- readRDS(sens_fit)
  row <- tab[tab$label == "base", ]
  expect_equal(nrow(row), 1L)
  expect_lt(max(abs(unlist(row[fit$free]) - fit$mle[fit$free])), 1e-6)
  expect_lt(abs(row$nll - fit$nll), 1e-6)
  expect_gte(row$start_agreement, 1)
  expect_true(all(tab$start_agreement >= 1))
})

test_that("p2_sensitivity_row() builds the sojourn columns from a fit", {
  fit <- readRDS(sens_fit)
  row <- p2_sensitivity_row(fit, p2_sensitivity_runs()[1, ])
  expect_equal(
    row$soj0_mixture,
    sum(unlist(fit$base_fixed$Pi) * c(row$soj0_Fast, row$soj0_Int, row$soj0_Slow))
  )
  expect_equal(row$start_agreement, 8L)
})
