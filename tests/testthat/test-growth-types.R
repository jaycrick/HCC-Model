# Tests for the tumour growth-type mixture (paper 2; MODEL_NOTES N-01):
# R/model_core.R (types_params, scale_type_p, mix_types_mat and the engines) and
# R/simulation.R. Not in the publication. The suite runs under paper 1, whose
# Parameters.csv has none of the type parameters, so every test supplies them.

source(here::here("R", "simulation.R"))

# Paper-1 parameters plus the adherence classes, the work-up step and types.
type_pars <- function(..., types = TRUE, conf = FALSE) {
  base <- c(
    params_def,
    list(Pi_Low = 0.3, Pi_Med = 0.45, Pi_High = 0.25),
    list(Att_Low = 0.02, Att_Med = 0.2, Att_High = 0.6)
  )
  if (types) {
    base <- c(
      base,
      list(
        Pi_Fast = 0.3495,
        Pi_Int = 0.2742,
        Pi_Slow = 0.3763,
        Theta_Fast = 3,
        Theta_Slow = 0.5
      )
    )
  }
  if (conf) {
    base <- modify_params(
      base,
      c(
        list(Spec_US = 0.9, Spec_Conf = 0.95, Conf_delay = 1),
        setNames(as.list(seq(0.6, 0.95, length.out = 5)), STAGE_CONF_NAMES)
      )
    )
  }
  modify_params(base, list(...))
}

n_total <- function(res) {
  sum(res$dx) + sum(res$undiagnosed) + sum(res$in_recall) + sum(res$false_dx)
}

test_that("types_params() is NULL when absent or Pi_Int = 1, validates otherwise", {
  expect_null(types_params(params_def))
  expect_null(types_params(type_pars(Pi_Fast = 0, Pi_Int = 1, Pi_Slow = 0)))
  tp <- types_params(type_pars())
  expect_equal(unlist(tp$theta), c(3, 1, 0.5))
  expect_error(types_params(type_pars(Pi_Slow = 0.5)), "must equal 1")
  expect_error(types_params(c(params_def, list(Pi_Fast = 1))), "require")
  expect_error(modify_params(params_def, list(Pi_Fas = 1)), "unknown parameter")
  expect_silent(modify_params(params_def, list(Theta_Fast = 2)))
})

test_that("scale_type_p() scales p_0..p_C only; theta = 1 is exact", {
  p <- scale_type_p(params_def, 3)
  expect_equal(p$p_0, 1 - (1 - params_def$p_0)^3)
  expect_equal(p$p_C, 1 - (1 - params_def$p_C)^3)
  expect_identical(p$p_D, params_def$p_D)
  expect_identical(scale_type_p(params_def, 1), params_def)
})

test_that("Pi_Int = 1 is bit-identical to no mixture (both engines, adherence)", {
  pars <- type_pars(Pi_Fast = 0, Pi_Int = 1, Pi_Slow = 0)
  ref <- type_pars(types = FALSE)
  for (m in c(1, 6)) {
    expect_identical(
      screen_cohort_mat(0.37, pars, 100, 60, m),
      screen_cohort_mat(0.37, ref, 100, 60, m)
    )
    expect_identical(
      screen_cohort_due_mat(0.2, pars, 100, 60, m),
      screen_cohort_due_mat(0.2, ref, 100, 60, m)
    )
  }
  for (adh in c("scheduled", "due")) {
    expect_identical(
      screen_by_adherence_mat(pars, 100, 60, 6, adh, detail = TRUE),
      screen_by_adherence_mat(ref, 100, 60, 6, adh, detail = TRUE)
    )
  }
})

test_that("all theta = 1 equals no mixture (tolerance 1e-12)", {
  pars <- type_pars(Theta_Fast = 1, Theta_Slow = 1)
  ref <- type_pars(types = FALSE)
  for (cf in c(FALSE, TRUE)) {
    a <- type_pars(Theta_Fast = 1, Theta_Slow = 1, conf = cf)
    b <- type_pars(types = FALSE, conf = cf)
    for (adh in c("scheduled", "due")) {
      x <- screen_by_adherence_mat(a, 100, 60, 6, adh, detail = TRUE)
      y <- screen_by_adherence_mat(b, 100, 60, 6, adh, detail = TRUE)
      expect_equal(x, y, tolerance = 1e-12)
    }
  }
  expect_equal(
    screen_cohort_mat(0.5, pars, 100, 60, 6),
    screen_cohort_mat(0.5, ref, 100, 60, 6),
    tolerance = 1e-12
  )
})

test_that("the mixture changes the stage mix; it is the Pi-weighted sum of types", {
  pars <- type_pars()
  ref <- type_pars(types = FALSE)
  mix <- screen_cohort_mat(0.5, pars, 100, 120, 6)
  one <- screen_cohort_mat(0.5, ref, 100, 120, 6)
  expect_gt(max(abs(mix$dx - one$dx)), 0.1)
  tp <- types_params(pars)
  by_type <- lapply(1:3, function(k) {
    sub <- scale_type_p(ref, tp$theta[[k]])
    screen_cohort_mat(0.5, sub, 100 * tp$pi[[k]], 120, 6)
  })
  expect_equal(mix$dx, Reduce(`+`, lapply(by_type, `[[`, "dx")), tolerance = 1e-12)
  expect_equal(
    mix$undiagnosed,
    Reduce(`+`, lapply(by_type, `[[`, "undiagnosed")),
    tolerance = 1e-12
  )
})

test_that("people are conserved with types, in every engine and mode", {
  for (cf in c(FALSE, TRUE)) {
    pars <- type_pars(conf = cf)
    expect_equal(n_total(screen_cohort_mat(0.4, pars, 250, 90, 6)), 250)
    expect_equal(n_total(screen_cohort_mat(0.4, pars, 250, 90, 1)), 250)
    for (init in c("due", "gap")) {
      expect_equal(n_total(screen_cohort_due_mat(0.2, pars, 250, 90, 6, init)), 250)
    }
  }
  N_pars <- type_pars(
    p_HCC = c(0.02, 0.05),
    Pi_Fast = c(0.2, 0.4),
    Pi_Slow = c(0.5, 0.3)
  )
  N_pars$Pi_Int <- c(0.3, 0.3)
  res <- screen_cohort_mat(0.5, N_pars, c(100, 300), 60, 6)
  expect_equal(rowSums(res$dx) + rowSums(res$undiagnosed), c(100, 300))
})

test_that("a vector of parameter sets matches one-at-a-time runs", {
  pars <- type_pars(Theta_Fast = c(2, 4), Theta_Slow = c(0.4, 0.7))
  both <- screen_by_adherence_mat(pars, 100, 60, 6, "due")
  for (i in 1:2) {
    one <- type_pars(Theta_Fast = c(2, 4)[i], Theta_Slow = c(0.4, 0.7)[i])
    expect_equal(both[i, ], screen_by_adherence_mat(one, 100, 60, 6, "due")[1, ])
  }
})

# Monte Carlo: mean of simulations within 4 standard errors of the engine.
expect_mc <- function(sims, expected) {
  se <- apply(sims, 1, sd) / sqrt(ncol(sims))
  mc <- rowMeans(sims)
  ok <- abs(mc - expected) <= 4 * pmax(se, 1e-8)
  expect_true(all(ok), info = paste(round(mc, 2), round(expected, 2), collapse = " | "))
}

detail_vec <- function(d) {
  unlist(lapply(d[c("dx", "recalls", "in_recall", "missed_at_conf")], as.numeric)) |>
    c(fp_recalls = d$fp_recalls, conf_tests = d$conf_tests, false_dx = d$false_dx)
}

test_that("stochastic mean matches the deterministic mixture (incl. detail)", {
  set.seed(20261201)
  n <- 400
  reps <- 400
  pars <- type_pars(conf = TRUE)
  det <- screen_cohort_mat(0.5, pars, n, 60, 6)
  d <- c(
    as.numeric(det$dx),
    as.numeric(det$recalls),
    as.numeric(det$in_recall),
    as.numeric(det$missed_at_conf),
    det$fp_recalls,
    det$conf_tests,
    det$false_dx
  )
  sims <- replicate(
    reps,
    detail_vec(simulate_cohort(0.5, n = n, t = 60, params = pars, detail = TRUE))
  )
  expect_mc(sims, d)

  detd <- screen_cohort_due_mat(0.2, pars, n, 60, 6)
  d2 <- c(as.numeric(detd$dx), as.numeric(detd$recalls), detd$scans)
  sims2 <- replicate(reps, {
    s <- simulate_cohort_due(0.2, n = n, t = 60, params = pars, detail = TRUE)
    c(as.numeric(s$dx), as.numeric(s$recalls), s$scans)
  })
  expect_mc(sims2, d2)
})

test_that("stochastic mean matches the deterministic mixture by adherence", {
  set.seed(20261202)
  n <- 400
  reps <- 400
  pars <- type_pars()
  for (adh in c("scheduled", "due")) {
    det <- screen_by_adherence_mat(pars, n, 60, 6, adh, detail = TRUE)
    d <- c(as.numeric(det$dx), as.numeric(det$recalls), det$conf_tests)
    sims <- replicate(reps, {
      s <- simulate_by_adherence(
        n = n,
        t = 60,
        params = pars,
        adherence = adh,
        detail = TRUE
      )
      c(as.numeric(s$dx), as.numeric(s$recalls), s$conf_tests)
    })
    expect_mc(sims, d)
  }
})

test_that("absent type parameters draw no extra random numbers", {
  set.seed(7)
  a <- simulate_cohort(0.5, n = 200, t = 36)
  b <- {
    set.seed(7)
    simulate_cohort(0.5, n = 200, t = 36, params = type_pars(types = FALSE))
  }
  expect_identical(a, b)
  c1 <- {
    set.seed(7)
    simulate_cohort(
      0.5,
      n = 200,
      t = 36,
      params = type_pars(Pi_Fast = 0, Pi_Int = 1, Pi_Slow = 0)
    )
  }
  expect_identical(a, c1)
})
