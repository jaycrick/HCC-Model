# Tests for death of undiagnosed people (paper 2, plan NH-v1 S3): R/model_core.R
# (mort_params, mort_step and the engines) and R/simulation.R. Not in the
# publication. Mu_bg is non-HCC death from every undiagnosed state (incl.
# Recall); Mu_0..Mu_C is HCC death from undiagnosed stages. Each month, deaths
# come first (competing risks), then the existing sequence on the survivors.
# Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3

source(here::here("R", "simulation.R"))

# Paper-1 parameters plus adherence classes, optional types / work-up / deaths.
mort_pars <- function(..., mort = TRUE, types = FALSE, conf = FALSE) {
  base <- c(
    params_def,
    list(Pi_Low = 0.3, Pi_Med = 0.45, Pi_High = 0.25),
    list(Att_Low = 0.02, Att_Med = 0.2, Att_High = 0.6)
  )
  if (mort) {
    base <- modify_params(
      base,
      list(Mu_bg = 0.004, Mu_0 = 0.005, Mu_A = 0.01, Mu_B = 0.02, Mu_C = 0.03)
    )
  }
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

total <- function(res) {
  sum(res$dx) +
    sum(res$undiagnosed) +
    sum(res$in_recall) +
    sum(res$false_dx) +
    sum(res$deaths_bg)
}

# ----- Defaults ---------------------------------------------------------------

test_that("mort_params() is inactive for absent or zero parameters", {
  expect_null(mort_params(params_def))
  expect_null(mort_params(modify_params(params_def, list(Mu_bg = 0, Mu_B = 0))))
  expect_false(is.null(mort_params(modify_params(params_def, list(Mu_B = 0.1)))))
  expect_error(modify_params(params_def, list(Mu_x = 0.1)), "unknown parameter")
  expect_error(mort_params(list(Mu_bg = 0.7, Mu_C = 0.4)), "<= 1")
  expect_error(mort_params(list(Mu_bg = -0.1)), "probabilities")
})

test_that("defaults: absent or explicit-zero parameters are bit-identical", {
  zeros <- modify_params(params_def, setNames(as.list(rep(0, 5)), MORT_NAMES))
  both <- mort_pars(mort = FALSE, types = TRUE, conf = TRUE)
  both0 <- modify_params(both, setNames(as.list(rep(0, 5)), MORT_NAMES))
  for (m in c(1, 6)) {
    for (att in c(0, 0.4, 1)) {
      a <- screen_cohort_mat(att, params_def, 100, 60, m)
      expect_identical(a, screen_cohort_mat(att, zeros, 100, 60, m))
      expect_identical(
        screen_cohort_mat(att, both, 100, 60, m),
        screen_cohort_mat(att, both0, 100, 60, m)
      )
      expect_null(a$deaths_bg)
    }
    for (init in c("due", "gap")) {
      a <- screen_cohort_due_mat(0.3, params_def, 100, 60, m, init)
      expect_identical(a, screen_cohort_due_mat(0.3, zeros, 100, 60, m, init))
      expect_identical(
        screen_cohort_due_mat(0.3, both, 100, 60, m, init),
        screen_cohort_due_mat(0.3, both0, 100, 60, m, init)
      )
    }
  }
  p1 <- mort_pars(mort = FALSE)
  p0 <- modify_params(p1, setNames(as.list(rep(0, 5)), MORT_NAMES))
  for (ad in c("scheduled", "due")) {
    expect_identical(
      screen_by_adherence_mat(p1, 100, 60, 6, ad, detail = TRUE),
      screen_by_adherence_mat(p0, 100, 60, 6, ad, detail = TRUE)
    )
  }
})

test_that("seeded stochastic results are unchanged at the defaults", {
  p1 <- mort_pars(mort = FALSE, conf = TRUE)
  p0 <- modify_params(p1, setNames(as.list(rep(0, 5)), MORT_NAMES))
  run <- function(p) {
    set.seed(11)
    list(
      simulate_cohort(0.5, n = 300, t = 36, params = p, detail = TRUE),
      simulate_cohort_due(0.3, n = 300, t = 36, params = p, detail = TRUE),
      simulate_by_adherence(n = 300, t = 36, params = p, adherence = "due"),
      runif(1)
    )
  }
  expect_identical(run(p1), run(p0))
  expect_null(run(p1)[[1]]$deaths_bg)
})

# ----- Hand-computed two-month check -----------------------------------------

test_that("two-month hand calculation, both engines", {
  # No symptoms, no attendance: only progression and deaths act.
  base <- modify_params(
    params_def,
    c(
      setNames(as.list(rep(0, 5)), STAGE_SYM_NAMES),
      list(p_0 = 0.1, Mu_bg = 0.01, Mu_0 = 0.02)
    )
  )
  pm <- annual_to_monthly(base$p_HCC)
  n <- 1000
  # month 1: deaths of Cirrhosis people, then progression
  bg1 <- 0.01 * n
  c1 <- n - bg1
  a1 <- c1 * (1 - pm) # Cirrhosis
  b1 <- c1 * pm # BCLC 0
  # month 2: deaths from the start-of-month state, then progression
  bg2c <- 0.01 * a1
  bg20 <- 0.01 * b1
  h20 <- 0.02 * b1
  a2 <- a1 - bg2c
  b2 <- b1 - bg20 - h20
  exp_vec <- c(a2 * (1 - pm), a2 * pm + b2 * 0.9, b2 * 0.1, 0, 0, 0, 0)
  exp_bg <- c(bg1 + bg2c, bg20, 0, 0, 0, 0, 0)
  exp_hcc <- c(0, h20, 0, 0, 0, 0, 0)
  exp_dx <- c(0, 0, 0, 0, 0, 0, h20)
  chk <- function(res) {
    expect_equal(unname(res$undiagnosed[1, ]), exp_vec, tolerance = 1e-12)
    expect_equal(unname(res$deaths_bg[1, ]), exp_bg, tolerance = 1e-12)
    expect_equal(unname(res$deaths_hcc[1, ]), exp_hcc, tolerance = 1e-12)
    expect_equal(unname(res$dx[1, ]), exp_dx, tolerance = 1e-12)
    expect_equal(total(res), n, tolerance = 1e-12)
  }
  chk(screen_cohort_mat(0, base, n, 2, 6))
  for (init in c("due", "gap")) {
    chk(screen_cohort_due_mat(0, base, n, 2, 6, init))
  }
  # a work-up step switches the other code path on; same answer with q = 0
  cf <- modify_params(base, list(Conf_delay = 1))
  chk(screen_cohort_mat(0, cf, n, 2, 6))
  chk(screen_cohort_due_mat(0, cf, n, 2, 6, "gap"))
})

test_that("HCC deaths are counted in dx[, 7] like the D -> death flow", {
  p <- modify_params(
    params_def,
    c(setNames(as.list(rep(0, 5)), STAGE_SYM_NAMES), list(Mu_B = 1))
  )
  res <- screen_cohort_mat(0, p, 100, 120, 6)
  expect_gt(sum(res$deaths_hcc[, 4]), 0)
  expect_equal(sum(res$deaths_hcc[, -4]), 0)
  expect_equal(unname(res$dx[, 7]), unname(rowSums(res$deaths_hcc))) # none reach D
  expect_equal(sum(res$undiagnosed[, 5:7]), 0) # nobody gets past B
})

# ----- Conservation -----------------------------------------------------------

test_that("people are conserved with deaths, types and work-up on or off", {
  n <- 100
  for (types in c(FALSE, TRUE)) {
    for (conf in c(FALSE, TRUE)) {
      pars <- mort_pars(types = types, conf = conf)
      for (m in c(1, 6)) {
        res <- screen_cohort_mat(0.6, pars, n, 60, m)
        expect_equal(total(res), n, tolerance = 1e-9)
        expect_gt(sum(res$deaths_bg), 0)
        expect_gt(sum(res$deaths_hcc), 0)
        expect_true(all(res$deaths_bg[, 7] == 0))
        expect_true(all(res$deaths_hcc[, c(1, 6, 7)] == 0))
        expect_true(all(res$dx[, 7] >= rowSums(res$deaths_hcc) - 1e-12))
        for (init in c("due", "gap")) {
          r2 <- screen_cohort_due_mat(0.3, pars, n, 60, m, init)
          expect_equal(total(r2), n, tolerance = 1e-9)
          expect_gt(sum(r2$deaths_bg), 0)
        }
      }
      for (ad in c("scheduled", "due")) {
        r3 <- screen_by_adherence_mat(pars, n, 60, 6, ad, detail = TRUE)
        # detail output has no `undiagnosed`: the rest is still undiagnosed
        expect_lt(
          sum(r3$dx) + sum(r3$in_recall) + sum(r3$false_dx) + sum(r3$deaths_bg),
          n
        )
        expect_gt(sum(r3$deaths_bg), 0)
      }
    }
  }
})

test_that("vector parameters: N cohorts at once", {
  set.seed(3)
  N <- 5
  pars <- mort_pars(Mu_bg = runif(N, 0, 0.01), Mu_C = runif(N, 0, 0.05))
  res <- screen_cohort_mat(0.5, pars, 100, 36, 6)
  expect_equal(
    rowSums(res$dx) + rowSums(res$undiagnosed) + rowSums(res$deaths_bg),
    rep(100, N),
    tolerance = 1e-9
  )
  one <- screen_cohort_mat(
    0.5,
    modify_params(pars, list(Mu_bg = pars$Mu_bg[2], Mu_C = pars$Mu_C[2])),
    100,
    36,
    6
  )
  expect_equal(res$deaths_bg[2, ], one$deaths_bg[1, ], tolerance = 1e-12)
})

test_that("more deaths mean fewer diagnoses", {
  a <- screen_cohort_mat(0.8, mort_pars(mort = FALSE), 100, 60, 6)
  b <- screen_cohort_mat(0.8, mort_pars(), 100, 60, 6)
  expect_lt(sum(b$dx[, 2:6]), sum(a$dx[, 2:6]))
})

# ----- Stochastic against deterministic --------------------------------------

mc_check <- function(runs, det, label) {
  m <- Reduce(`+`, runs) / length(runs)
  v <- Reduce(`+`, lapply(runs, function(r) (r - m)^2)) / (length(runs) - 1)
  se <- sqrt(v / length(runs))
  ok <- se > 0
  expect_true(all(abs(m - det)[ok] <= 4 * se[ok] + 1e-9), label = label)
  expect_equal(m[!ok], det[!ok], tolerance = 1e-9, label = label)
}

test_that("stochastic mean matches the deterministic engines", {
  set.seed(2026)
  n <- 300
  reps <- 300
  t <- 36
  for (cfg in list(
    list(types = FALSE, conf = FALSE),
    list(types = TRUE, conf = TRUE)
  )) {
    pars <- mort_pars(types = cfg$types, conf = cfg$conf, Mu_bg = 0.01, Mu_C = 0.05)
    lab <- paste("types", cfg$types, "conf", cfg$conf)
    sims <- replicate(
      reps,
      simulate_cohort(0.6, n = n, t = t, params = pars, detail = TRUE),
      simplify = FALSE
    )
    det <- screen_cohort_mat(0.6, pars, n, t, 6)
    for (k in c("dx", "deaths_bg", "deaths_hcc")) {
      mc_check(lapply(sims, `[[`, k), det[[k]][1, ], paste(lab, "sched", k))
    }
    sims <- replicate(
      reps,
      simulate_cohort_due(
        0.3,
        n = n,
        t = t,
        params = pars,
        init = "gap",
        detail = TRUE
      ),
      simplify = FALSE
    )
    det <- screen_cohort_due_mat(0.3, pars, n, t, 6, "gap")
    for (k in c("dx", "deaths_bg", "deaths_hcc")) {
      mc_check(lapply(sims, `[[`, k), det[[k]][1, ], paste(lab, "due", k))
    }
    sims <- replicate(
      reps,
      simulate_by_adherence(n = n, t = t, params = pars, detail = TRUE),
      simplify = FALSE
    )
    det <- screen_by_adherence_mat(pars, n, t, 6, detail = TRUE)
    for (k in c("dx", "deaths_bg", "deaths_hcc")) {
      mc_check(lapply(sims, `[[`, k), det[[k]][1, ], paste(lab, "adh", k))
    }
  }
})

test_that("stochastic runs never exceed the cohort and count deaths", {
  set.seed(8)
  pars <- mort_pars(conf = TRUE, Mu_bg = 0.01)
  r <- simulate_cohort(0.6, n = 200, t = 48, params = pars, detail = TRUE)
  counted <- sum(r$dx) + sum(r$in_recall) + r$false_dx + sum(r$deaths_bg)
  expect_lte(counted, 200)
  expect_gt(sum(r$deaths_bg), 0)
  expect_true(all(r$deaths_bg == round(r$deaths_bg)))
})
