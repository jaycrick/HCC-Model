# Helpers of papers/stochastic/analysis/03_validate_natural_history.R
old <- options(hcc.skip_report = TRUE)
env <- new.env(parent = globalenv())
source(
  here::here("papers", "stochastic", "analysis", "03_validate_natural_history.R"),
  local = env
)
options(old)

test_that("nh_status applies the 95% band rule", {
  expect_equal(
    env$nh_status(c(1, 3, NA), c(0, 0, 0), c(2, 2, 2)),
    c("pass", "flag", "flag")
  )
  expect_equal(env$nh_status(1, NA, 2), "flag")
})

test_that("nh_band returns column quantiles", {
  b <- env$nh_band(cbind(a = 0:100, b = 100:200))
  expect_equal(b[1, ], c(2.5, 97.5))
  expect_equal(b[2, ], c(102.5, 197.5))
})

test_that("Worthington hazards convert to monthly probabilities", {
  expect_equal(env$nh_monthly_prob(0.2091), 1 - exp(-0.2091 / 12))
  expect_lt(env$nh_monthly_prob(1.4887), 0.12)
})

test_that("nh_sojourn: Int type is 1/p_0 and the mixture is Pi-weighted", {
  th <- c(Fast = 3, Int = 1, Slow = 0.5)
  pi_k <- c(0.3, 0.3, 0.4)
  s <- env$nh_sojourn(0.1, th, pi_k)
  expect_equal(unname(s[1, "Int"]), 10)
  expect_equal(unname(s[1, "Mixture"]), sum(pi_k * s[1, 1:3]))
})

test_that("nh_sim_counts gives counts summing to n, reproducibly, and keeps RNG", {
  p <- cbind(c(0.2, 0.8, 0.5, 0.3, 0.2), c(0.4, 0.6, 0.1, 0.1, 0.8))
  grp <- c("a", "a", "b", "b", "b")
  n <- c(50, 50, 40, 40, 40)
  kind <- c(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  set.seed(1)
  before <- runif(1)
  set.seed(1)
  x1 <- env$nh_sim_counts(p, grp, n, 7L, kind)
  expect_equal(runif(1), before)
  x2 <- env$nh_sim_counts(p, grp, n, 7L, kind)
  expect_equal(x1, x2)
  expect_equal(colSums(x1[1:2, ]), c(50, 50))
  expect_equal(colSums(x1[3:5, ]), c(40, 40))
})

test_that("chi-square helpers", {
  expect_equal(env$nh_chisq(c(10, 20), c(15, 15)), 25 / 15 * 2)
  expect_equal(env$nh_pred_p(2, c(1, 2, 3, 4)), 0.75)
})
