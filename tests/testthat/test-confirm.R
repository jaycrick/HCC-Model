# Tests for the confirmatory-test compartment (Recall) of paper 2: R/model_core.R
# (screen_cohort_mat, screen_cohort_due_mat, screen_by_adherence_mat) and
# R/simulation.R. Design: papers/stochastic/literature/confirmatory_test_spec.md
# (not in the publication). The suite runs under paper 1, whose Parameters.csv
# has none of the confirmatory parameters, so every test supplies them.

source(here::here("R", "simulation.R"))

# Paper-1 parameters plus the paper-2 adherence classes, plus overrides.
conf_pars <- function(...) {
  base <- c(
    params_def,
    list(
      Pi_Low = 0.3,
      Pi_Med = 0.45,
      Pi_High = 0.25,
      Att_Low = 0.02,
      Att_Med = 0.2,
      Att_High = 0.6
    )
  )
  modify_params(base, list(...))
}

# N-vector parameter draws for the confirmatory step.
random_conf <- function(N, delay) {
  modifyList(
    conf_pars(),
    c(
      list(
        Spec_US = runif(N, 0.8, 1),
        Spec_Conf = runif(N, 0.8, 1),
        Conf_delay = delay
      ),
      setNames(lapply(STAGE_CONF_NAMES, function(i) runif(N, 0.5, 1)), STAGE_CONF_NAMES)
    )
  )
}

stage_mean <- function(dx) {
  sum(dx[, 2:6] * rep(2:6, each = nrow(dx))) / sum(dx[, 2:6])
}

# ----- Parameters and defaults ------------------------------------------------

test_that("conf_params() fills defaults and modify_params() still catches typos", {
  expect_false(any(CONF_NAMES %in% names(params_def)))
  cp <- conf_params(params_def)
  expect_identical(names(cp), CONF_NAMES)
  expect_identical(cp, CONF_DEFAULTS)
  expect_true(conf_is_default(cp))
  expect_equal(conf_params(modify_params(params_def, list(Spec_US = 0.9)))$Spec_US, 0.9)
  expect_false(conf_is_default(conf_params(list(Conf_delay = 1))))
  expect_error(modify_params(params_def, list(Spec_Us = 0.9)), "unknown parameter")
  expect_error(modify_params(params_def, list(p_att = 1)), "unknown parameter")
  expect_error(conf_is_default(conf_params(list(Conf_delay = 2))), "Conf_delay")
})

test_that("defaults: both engines reproduce the model without confirmatory step", {
  pars <- conf_pars(Spec_US = 1, Sens_Conf_0 = 1, Spec_Conf = 1, Conf_delay = 0)
  for (m in c(1, 6)) {
    for (att in c(0, 0.37, 1)) {
      a <- screen_cohort_mat(att, params_def, 100, 120, m)
      b <- screen_cohort_mat(att, pars, 100, 120, m)
      expect_identical(a$dx, b$dx)
      expect_identical(a$undiagnosed, b$undiagnosed)
      expect_equal(sum(b$in_recall) + sum(b$false_dx), 0)
      expect_equal(b$conf_tests, rowSums(b$recalls)) # every positive is tested
    }
    for (init in c("due", "gap")) {
      a <- screen_cohort_due_mat(0.3, params_def, 100, 120, m, init)
      b <- screen_cohort_due_mat(0.3, pars, 100, 120, m, init)
      expect_identical(a$dx, b$dx)
      expect_identical(a$undiagnosed, b$undiagnosed)
      expect_identical(a$scans, b$scans)
      expect_equal(sum(b$missed_at_conf) + sum(b$fp_recalls), 0)
    }
  }
  expect_identical(
    life_add_vec(params_def, 100, 120, 6),
    life_add_vec(pars, 100, 120, 6)
  )
})

test_that("the confirmatory code path agrees with the original when nothing changes", {
  # Spec_Conf < 1 alone does nothing while Spec_US = 1 (no Cirrhosis recalls),
  # but it sends the run through the confirmatory path.
  slow <- conf_pars(Spec_Conf = 0.5)
  for (att in c(0.37, 1)) {
    a <- screen_cohort_mat(att, params_def, 100, 120, 6)
    b <- screen_cohort_mat(att, slow, 100, 120, 6)
    expect_equal(b$dx, a$dx, tolerance = 1e-12)
    expect_equal(b$undiagnosed, a$undiagnosed, tolerance = 1e-12)
  }
  for (init in c("due", "gap")) {
    a <- screen_cohort_due_mat(0.3, params_def, 100, 120, 6, init)
    b <- screen_cohort_due_mat(0.3, slow, 100, 120, 6, init)
    expect_equal(b$dx, a$dx, tolerance = 1e-12)
    expect_equal(b$undiagnosed, a$undiagnosed, tolerance = 1e-12)
    expect_equal(b$scans, a$scans, tolerance = 1e-12)
  }
})

test_that("the stochastic engines draw the same numbers at the defaults", {
  pars <- conf_pars(Spec_US = 1, Spec_Conf = 1, Conf_delay = 0)
  set.seed(11)
  a <- simulate_by_adherence(n = 500, t = 60)
  set.seed(11)
  b <- simulate_by_adherence(n = 500, t = 60, params = pars)
  set.seed(11)
  d <- simulate_by_adherence(n = 500, t = 60, params = pars, detail = TRUE)
  expect_identical(a, b)
  expect_identical(a, d$dx)
  expect_length(a, 7)
  set.seed(12)
  a <- simulate_by_adherence(n = 500, t = 60, params = pars, adherence = "due")
  set.seed(12)
  d <- simulate_by_adherence(
    n = 500,
    t = 60,
    params = pars,
    adherence = "due",
    detail = TRUE
  )
  expect_identical(a, d$dx)
})

# ----- Conservation -----------------------------------------------------------

test_that("people are conserved, Recall and false diagnoses included", {
  set.seed(5)
  N <- 20
  n <- 100
  for (delay in 0:1) {
    pars <- random_conf(N, delay)
    check <- function(res, label) {
      tot <- rowSums(res$dx) +
        rowSums(res$undiagnosed) +
        rowSums(res$in_recall) +
        res$false_dx
      expect_equal(tot, rep(n, N), tolerance = 1e-9, label = label)
      expect_true(all(res$in_recall[, 7] == 0), label = label)
      expect_true(all(res$dx[, 1] == 0), label = label)
      expect_true(all(res$false_dx >= 0), label = label)
      # Recall people who present symptomatically are not tested (delay 1)
      untested <- rowSums(res$recalls) - res$conf_tests - rowSums(res$in_recall)
      if (delay == 0) {
        expect_equal(untested, rep(0, N), tolerance = 1e-9, label = label)
      } else {
        expect_true(all(untested >= -1e-9), label = label)
      }
      expect_equal(res$fp_recalls, unname(res$recalls[, 1]), label = label)
      expect_identical(colnames(res$dx), stage_list)
      expect_identical(colnames(res$missed_at_conf), stage_list[2:6])
    }
    for (m in c(1, 6)) {
      lab <- paste("scheduled, m =", m, "delay =", delay)
      check(screen_cohort_mat(0.6, pars, n, 120, m), lab)
      for (init in c("due", "gap")) {
        lab <- paste("due", init, "m =", m, "delay =", delay)
        check(screen_cohort_due_mat(0.3, pars, n, 120, m, init), lab)
      }
    }
  }
  # recall at the horizon is real: a scan in the last month leaves people in Recall
  res <- screen_cohort_mat(1, random_conf(1, 1), n, 120, 6)
  expect_gt(sum(res$in_recall), 0)
})

test_that("screen_by_adherence_mat(detail = TRUE) sums the groups and keeps dx", {
  pars <- conf_pars(Spec_US = 0.9, Spec_Conf = 0.95, Conf_delay = 1)
  for (adh in c("scheduled", "due")) {
    mat <- screen_by_adherence_mat(pars, 100, 60, 6, adh)
    det <- screen_by_adherence_mat(pars, 100, 60, 6, adh, detail = TRUE)
    expect_identical(det$dx, mat)
    expect_true(all(
      c("recalls", "fp_recalls", "conf_tests", "false_dx", "in_recall") %in% names(det)
    ))
    expect_false("undiagnosed" %in% names(det))
    expect_identical("scans" %in% names(det), adh == "due")
    expect_equal(nrow(det$recalls), 1)
    expect_equal(length(det$fp_recalls), 1)
  }
  # life_add_vec only uses dx: false diagnoses add no life-years
  dx <- screen_by_adherence_mat(pars, 100, 60, 6)
  L <- c(0, unlist(pars[STAGE_L_NAMES]), 0)
  expect_equal(life_add_vec(pars, 100, 60, 6), sum(dx * L), tolerance = 1e-12)
})

# ----- False-positive recalls: analytic expectation ---------------------------

test_that("fp_recalls: scheduled engine, pure-cirrhosis cohort, closed form", {
  # p_HCC = 0: everyone stays in Cirrhosis. A scan month has K = t %/% m of them;
  # each one recalls a share s = Pr_Att * (1 - Spec_US) of the people in
  # surveillance. m >= 2, so Recall returners are back before the next scan.
  n <- 1000
  t <- 120
  m <- 6
  K <- t %/% m
  a <- 0.6
  spec <- 0.9
  s <- a * (1 - spec)
  for (delay in 0:1) {
    res <- screen_cohort_mat(
      a,
      conf_pars(p_HCC = 0, Spec_US = spec, Conf_delay = delay),
      n,
      t,
      m
    )
    expect_equal(
      res$fp_recalls,
      n * s * K,
      tolerance = 1e-9,
      info = as.character(delay)
    )
    expect_equal(res$recalls[, 2:7], matrix(0, 1, 6), ignore_attr = TRUE)
    expect_equal(res$false_dx, 0)
  }
  # Spec_Conf < 1 (Conf_delay = 0): each scan removes a share s * f of the rest.
  f <- 0.2
  res <- screen_cohort_mat(
    a,
    conf_pars(p_HCC = 0, Spec_US = spec, Spec_Conf = 1 - f),
    n,
    t,
    m
  )
  fp <- n * s * (1 - (1 - s * f)^K) / (s * f)
  expect_equal(res$fp_recalls, fp, tolerance = 1e-9)
  expect_equal(res$false_dx, fp * f, tolerance = 1e-9)
  expect_equal(res$conf_tests, fp, tolerance = 1e-9)
  expect_equal(sum(res$dx), 0)
})

test_that("fp_recalls: due engine, pure-cirrhosis cohort, closed form", {
  n <- 1000
  t <- 120
  m <- 6
  spec <- 0.9
  # q = 1, init "gap": everyone scans in month m. A person tested negative scans
  # again m months later; a recalled one restarts the clock at the confirmatory
  # test, so with Conf_delay = 1 they scan m + 1 months later. With r = 1 - Spec_US
  # the mass scanning in month i is A(i) = (1 - r) A(i - m) + r A(i - m - delay).
  scan_mass <- function(delay) {
    r <- 1 - spec
    A <- numeric(t)
    A[m] <- n
    for (i in (m + 1):t) {
      A[i] <- (1 - r) * A[i - m] + if (i - m - delay > 0) r * A[i - m - delay] else 0
    }
    sum(A)
  }
  for (delay in 0:1) {
    p0 <- conf_pars(p_HCC = 0, Spec_US = spec, Conf_delay = delay)
    res <- screen_cohort_due_mat(1, p0, n, t, m, "gap")
    expect_equal(res$scans, scan_mass(delay), tolerance = 1e-9)
    expect_equal(res$fp_recalls, (1 - spec) * scan_mass(delay), tolerance = 1e-9)
  }
  expect_equal(scan_mass(0), n * (t %/% m)) # delay 0: all scans on the m-grid
  # In general every attended scan is a trial: fp = (1 - Spec_US) * scans.
  for (delay in 0:1) {
    for (init in c("due", "gap")) {
      pars <- conf_pars(p_HCC = 0, Spec_US = spec, Spec_Conf = 0.8, Conf_delay = delay)
      res <- screen_cohort_due_mat(0.3, pars, n, t, m, init)
      expect_equal(res$fp_recalls, (1 - spec) * res$scans, tolerance = 1e-9)
      if (delay == 0) {
        expect_equal(res$false_dx, res$fp_recalls * 0.2, tolerance = 1e-9)
      }
    }
  }
})

test_that("missed_at_conf = recalls * (1 - Sens_Conf) at Conf_delay = 0", {
  pars <- conf_pars(Sens_Conf_0 = 0.65, Sens_Conf_A = 0.79, Sens_Conf_C = 0.5)
  for (res in list(
    screen_cohort_mat(0.8, pars, 100, 120, 6),
    screen_cohort_due_mat(0.3, pars, 100, 120, 6, "due")
  )) {
    sc <- unname(unlist(conf_params(pars)[STAGE_CONF_NAMES]))
    expect_equal(
      as.numeric(res$missed_at_conf),
      as.numeric(res$recalls[, 2:6]) * (1 - sc),
      tolerance = 1e-9
    )
    # dx also holds symptomatic diagnoses, so it is at least the work-up diagnoses
    expect_true(all(as.numeric(res$dx[, 2:6]) >= as.numeric(res$recalls[, 2:6]) * sc))
  }
})

# ----- Conf_delay = 1 shifts diagnoses to later stages -------------------------

test_that("Conf_delay = 1 moves diagnoses toward later stages", {
  for (adh in c("scheduled", "due")) {
    d0 <- screen_by_adherence_mat(conf_pars(Conf_delay = 0), 1000, 120, 6, adh)
    d1 <- screen_by_adherence_mat(conf_pars(Conf_delay = 1), 1000, 120, 6, adh)
    expect_gt(stage_mean(d1), stage_mean(d0))
    expect_gt(sum(d1[, 5:6]), sum(d0[, 5:6]))
  }
  # Recall people progress and some present symptomatically (Sym_X > 0): they are
  # diagnosed in the delay month and do not take the confirmatory test.
  res <- screen_cohort_mat(0.8, conf_pars(Conf_delay = 1), 1000, 120, 6)
  untested <- sum(res$recalls) - sum(res$conf_tests) - sum(res$in_recall)
  expect_gt(untested, 0)
})

test_that("Mortality never enters Recall and Conf_delay alone cannot recall anyone", {
  # Sens = 0 and Spec_US = 1: nobody is positive, so Conf_delay has no effect.
  nobody <- setNames(as.list(rep(0, 5)), STAGE_SENS_NAMES)
  run <- function(delay) {
    pars <- modifyList(conf_pars(Conf_delay = delay), nobody)
    screen_cohort_mat(0.8, pars, 100, 120, 6)
  }
  a <- run(0)
  b <- run(1)
  expect_equal(b$dx, a$dx, tolerance = 1e-12)
  expect_equal(sum(b$in_recall), 0)
  expect_equal(sum(b$recalls), 0)
})

# ----- Stochastic mean = deterministic ----------------------------------------

compare_mean <- function(sims, det, label) {
  # sims: n_sim x k matrix; det: length-k expectation
  n_sim <- nrow(sims)
  se <- apply(sims, 2, sd) / sqrt(n_sim)
  mn <- unname(colMeans(sims))
  for (k in seq_along(det)) {
    if (se[k] == 0) {
      expect_equal(mn[k], det[k], info = paste(label, k))
    } else {
      expect_lt(abs(mn[k] - det[k]) / se[k], 4, label = paste(label, k))
    }
  }
}

for (adh in c("scheduled", "due")) {
  for (delay in 0:1) {
    test_that(paste("stochastic mean matches deterministic:", adh, "delay", delay), {
      n <- 1000
      n_sim <- 300
      pars <- conf_pars(
        Spec_US = 0.9,
        Spec_Conf = 0.9,
        Sens_Conf_0 = 0.7,
        Sens_Conf_A = 0.85,
        Conf_delay = delay
      )
      set.seed(20261125 + delay)
      runs <- replicate(
        n_sim,
        simulate_by_adherence(
          n = n,
          t = 60,
          params = pars,
          adherence = adh,
          detail = TRUE
        ),
        simplify = FALSE
      )
      det <- screen_by_adherence_mat(pars, n, 60, 6, adh, detail = TRUE)
      for (nm in c("dx", "recalls", "in_recall", "missed_at_conf")) {
        sims <- t(vapply(runs, function(r) r[[nm]], numeric(ncol(det[[nm]]))))
        compare_mean(sims, as.numeric(det[[nm]]), nm)
      }
      for (nm in c("fp_recalls", "conf_tests", "false_dx")) {
        sims <- matrix(vapply(runs, function(r) r[[nm]], numeric(1)), ncol = 1)
        compare_mean(sims, as.numeric(det[[nm]]), nm)
      }
    })
  }
}
