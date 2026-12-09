# Stochastic simulation (file R/simulation.R)
# Stochastic (Monte Carlo) check of the deterministic cohort model.
#
# These functions replay, person by person (as binomial counts per state), the
# monthly sequence of operations in screen_cohort() / screen_by_adherence()
# (R/model_core.R): progress -> symptomatic detection -> ultrasound on
# months with i %% m == 0. Their expectation therefore equals the
# deterministic model's output, and tests/testthat/test-simulation.R checks
# that. Not used in the published analysis (Cumming et al. 2024, Cancers
# 16(15):2745), which uses the deterministic model.
# Like model_core.R, nothing here uses globals or sets a seed.
# Ref: not in the publication; mirrors Cumming 2024, Sec. 2.1 and Fig. 1.

#' Binomial work-up of people sent to the confirmatory test.
#'
#' Stochastic analogue of `conf_workup()` for one cohort (length-7 counts).
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param pos   Length-7 counts having the confirmatory test.
#' @param sens  Length-7 `c(0, Sens_Conf_0..D, 0)`.
#' @param spec  `Spec_Conf`.
#' @return List: `dx` (length 7), `false`, `back` (length 7), `missed` (length 5).
sim_workup <- function(pos, sens, spec) {
  dx <- rbinom(7, pos, sens)
  false <- rbinom(1, pos[1], 1 - spec)
  back <- pos - dx
  back[1] <- pos[1] - false
  list(dx = dx, false = false, back = back, missed = back[2:6])
}

#' One month of the recall pool (people awaiting the confirmatory test).
#'
#' Progression, then symptomatic detection, then the confirmatory test for
#' `Conf_p` of those still in Recall (binomial; no draw at `Conf_p = 1`), in
#' that order. Used by both stochastic engines when `Conf_delay = 1`.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param rec       Length-7 counts in Recall at the start of the month.
#' @param p_move    Length-6 progression probabilities of states 1..6.
#' @param sym_prob  Length-7 symptomatic detection probabilities.
#' @param conf      List from `conf_params()`.
#' @param sens      Length-7 `c(0, Sens_Conf_0..D, 0)`.
#' @return List: `rec` (still waiting), `sym` (diagnosed by symptoms), `w`
#'   (`sim_workup()` result for those tested) and `tested` (number tested).
sim_recall_month <- function(rec, p_move, sym_prob, conf, sens) {
  move <- rbinom(6, rec[1:6], p_move)
  rec <- rec - c(move, 0) + c(0, move)
  sym <- rbinom(7, rec, sym_prob)
  rec <- rec - sym
  # Conf_p of Recall is tested; the rest waits. No draw at Conf_p = 1.
  tested <- if (conf$Conf_p < 1) rbinom(7, rec, conf$Conf_p) else rec
  rec <- rec - tested
  w <- sim_workup(tested, sens, conf$Spec_Conf)
  list(rec = rec, sym = sym, w = w, tested = sum(tested))
}

#' Detail list of a stochastic engine from its running counts.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param dx,recalls,rec  Length-7 counts.
#' @param conf_tests,false_dx  Counts.
#' @param missed  Length-5 counts (stages 0-D).
#' @return Named list as returned by the engines with `detail = TRUE`.
sim_detail <- function(dx, recalls, conf_tests, false_dx, missed, rec) {
  list(
    dx = setNames(dx, stage_list),
    recalls = setNames(recalls, stage_list),
    fp_recalls = recalls[1],
    conf_tests = conf_tests,
    false_dx = false_dx,
    missed_at_conf = setNames(missed, stage_list[2:6]),
    in_recall = setNames(rec, stage_list)
  )
}

#' Mortality parameters for the stochastic engines (scalars), or NULL.
#'
#' Ref: D'Amico 2006; Cheng 2018 (paper 2 extension; not in the publication)
#'
#' @param params  Named parameter list (scalars).
#' @return NULL when inactive, else `mort_params()` with `hcc` a length-7 vector.
sim_mort_params <- function(params) {
  mort <- mort_params(params, 1)
  if (!is.null(mort)) {
    mort$hcc <- mort$hcc[1, ]
  }
  mort
}

#' One month of deaths among undiagnosed people, binomial draws (one cohort).
#'
#' Competing risks from the start-of-month counts: non-HCC death with
#' probability `Mu_bg`, then HCC death among the rest with `Mu_X / (1 - Mu_bg)`
#' (so the marginal probabilities are `Mu_bg` and `Mu_X`). Called only when
#' mortality is active, so no extra random numbers are drawn otherwise.
#'
#' Ref: D'Amico 2006; Cheng 2018 (paper 2 extension; not in the publication)
#'
#' @param vec   Length-7 counts.
#' @param mort  List from `sim_mort_params()`.
#' @return List: `vec` (survivors), `bg`, `hcc` (length 7 each).
sim_mort_step <- function(vec, mort) {
  bg <- rbinom(7, vec, mort$bg)
  p_hcc <- if (mort$bg < 1) pmin(1, mort$hcc / (1 - mort$bg)) else rep(0, 7)
  hcc <- rbinom(7, vec - bg, p_hcc)
  list(vec = vec - bg - hcc, bg = bg, hcc = hcc)
}

#' Add `deaths_bg` and `deaths_hcc` (length 7, named) to a detail list if active.
#'
#' Ref: D'Amico 2006; Cheng 2018 (paper 2 extension; not in the publication)
#'
#' @param res   Detail list.
#' @param mort  `sim_mort_params()` result or NULL.
#' @param bg,hcc  Length-7 death counts.
#' @return `res`, extended when `mort` is not NULL.
sim_mort_detail <- function(res, mort, bg, hcc) {
  if (is.null(mort)) {
    return(res)
  }
  c(
    res,
    list(deaths_bg = setNames(bg, stage_list), deaths_hcc = setNames(hcc, stage_list))
  )
}

#' Sum the outputs of several stochastic runs.
#'
#' Ref: none (helper for the simulators).
#'
#' @param runs    List of run results (vectors, or lists if `detail`).
#' @param detail  Whether the runs are detail lists.
#' @return A vector, or a list summed element by element.
sum_runs <- function(runs, detail) {
  if (!detail) {
    return(rowSums(do.call(cbind, runs)))
  }
  nms <- names(runs[[1]])
  setNames(lapply(nms, function(k) Reduce(`+`, lapply(runs, `[[`, k))), nms)
}

#' Stochastic growth-type mixture: split the cohort by type and sum the runs.
#'
#' The starting (Cirrhosis) cohort is split multinomially by Pi_k and each type
#' sub-cohort is simulated with p_0..p_C scaled (`scale_type_p()`) and the type
#' parameters removed. This is the stochastic counterpart of `mix_types_mat()`:
#' assigning the type at onset or at month 0 is equivalent because Cirrhosis
#' dynamics do not depend on it. Called only when types are active, so no extra
#' random numbers are drawn otherwise.
#'
#' Ref: Nathani 2021 (paper 2 extension; not in the publication)
#'
#' @param types   List from `types_params()` (scalars).
#' @param params  Named parameter list.
#' @param n       Cohort size.
#' @param detail  Whether `run` returns a detail list.
#' @param run     `function(params, n)` running one type sub-cohort.
#' @return Summed outputs, as `sum_runs()`.
sim_mix_types <- function(types, params, n, detail, run) {
  n_type <- as.vector(rmultinom(1, n, unlist(types$pi)))
  sub <- params[setdiff(names(params), TYPE_NAMES)]
  runs <- mapply(
    function(nk, th) run(scale_type_p(sub, th), nk),
    n_type,
    types$theta,
    SIMPLIFY = FALSE
  )
  sum_runs(runs, detail)
}

#' Stochastic analogue of screen_cohort().
#'
#' Ref: Cumming 2024, Fig. 1 (same monthly sequence as `screen_cohort()`;
#' binomial draws instead of expected counts). Confirmatory step:
#' papers/stochastic/literature/confirmatory_test_spec.md (not in the
#' publication). At the default confirmatory parameters no extra random numbers
#' are drawn, so seeded results are unchanged.
#'
#' @inheritParams screen_cohort
#' @param detail  If TRUE return a list: `dx` and the counts `recalls`,
#'   `fp_recalls`, `conf_tests`, `false_dx`, `missed_at_conf`, `in_recall` (see
#'   `screen_cohort_mat()`), as integers.
#' @return Numeric vector of length 7 (named by `stage_list`): people
#'   diagnosed per stage; a list if `detail = TRUE`.
simulate_cohort <- function(
  Pr_Att,
  ...,
  n = 1000,
  t = 120,
  m = 6,
  params = params_def,
  detail = FALSE
) {
  params <- modify_params(params, list(...))
  types <- types_params(params)
  if (!is.null(types)) {
    return(sim_mix_types(types, params, n, detail, function(pr, nk) {
      simulate_cohort(Pr_Att, n = nk, t = t, m = m, params = pr, detail = detail)
    }))
  }
  conf <- conf_params(params)
  conf_on <- !conf_is_default(conf)
  delay <- conf$Conf_delay
  tmat <- transition_matrix(
    annual_to_monthly(params$p_HCC),
    unlist(params[STAGE_P_NAMES])
  )
  # Ref: Cumming 2024, Fig. 1 (arrow probabilities p_HCC, p_0 .. p_D)
  p_move <- tmat[cbind(1:6, 2:7)] # progression probability of states 1..6
  sym_prob <- c(0, unlist(params[STAGE_SYM_NAMES]), 1)
  us_prob <- c(0, unlist(params[STAGE_SENS_NAMES]), 1)
  # Ref: Cumming 2024, Fig. 1 (attend ultrasound?)
  attend <- c(0, rep(Pr_Att, 5), 1)
  if (conf_on) {
    pos_prob <- c(1 - conf$Spec_US, us_prob[2:6], 0)
    attend <- rep(Pr_Att, 7) # Cirrhosis people attend and can be recalled
    sens <- c(0, unlist(conf[STAGE_CONF_NAMES]), 0)
  }

  vec <- c(n, rep(0, 6)) # undiagnosed people per state
  dx <- recalls <- rec <- rep(0, 7)
  conf_tests <- false_dx <- 0
  missed <- rep(0, 5)
  mort <- sim_mort_params(params)
  dbg <- dhcc <- rep(0, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018: deaths first (mort_params)
      d <- sim_mort_step(vec, mort)
      vec <- d$vec
      dx[7] <- dx[7] + sum(d$hcc)
      dbg <- dbg + d$bg
      dhcc <- dhcc + d$hcc
      if (conf_on && delay == 1) {
        d <- sim_mort_step(rec, mort)
        rec <- d$vec
        dx[7] <- dx[7] + sum(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
    }
    # Ref: Cumming 2024, Fig. 1 (progress to next BCLC stage)
    move <- rbinom(6, vec[1:6], p_move) # all draws use start-of-month counts
    vec <- vec - c(move, 0) + c(0, move)
    # Ref: Cumming 2024, Fig. 1 (symptoms or incidental diagnosis, Sym_X)
    sym <- rbinom(7, vec, sym_prob)
    dx <- dx + sym
    vec <- vec - sym
    held <- rep(0, 7)
    if (conf_on && delay == 1) {
      r <- sim_recall_month(rec, p_move, sym_prob, conf, sens)
      rec <- r$rec
      dx <- dx + r$sym
      w <- r$w
      dx <- dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + r$tested
      held <- w$back
    }
    if (i %% m == 0) {
      # Ref: Cumming 2024, Fig. 1 (attend ultrasound, then Sens_X)
      go <- rbinom(7, vec, attend)
      if (!conf_on) {
        us <- rbinom(7, go, us_prob)
        dx <- dx + us
        vec <- vec - us
        recalls <- recalls + us
      } else {
        pos <- rbinom(7, go, pos_prob)
        recalls <- recalls + pos
        vec <- vec - pos
        if (delay == 0) {
          w <- sim_workup(pos, sens, conf$Spec_Conf)
          dx <- dx + w$dx
          false_dx <- false_dx + w$false
          missed <- missed + w$missed
          conf_tests <- conf_tests + sum(pos)
          vec <- vec + w$back
        } else {
          rec <- rec + pos
        }
      }
    }
    vec <- vec + held
  }
  if (!detail) {
    return(setNames(dx, stage_list))
  }
  if (!conf_on) {
    conf_tests <- sum(recalls)
  }
  sim_mort_detail(
    sim_detail(dx, recalls, conf_tests, false_dx, missed, rec),
    mort,
    dbg,
    dhcc
  )
}

#' Stochastic analogue of screen_cohort_due_mat() (one cohort).
#'
#' Same slots and order of operations as `screen_cohort_due_mat()`: per clock
#' slot, binomial progression then symptomatic detection; then the due slot
#' attends (binomial with `q`) and attenders are detected (binomial with
#' Sens_X). See that function for the clock and `init` semantics (`q` is per
#' due month).
#'
#' Ref: not in the publication (paper 2; MODEL_NOTES N-22). Confirmatory step:
#' papers/stochastic/literature/confirmatory_test_spec.md (also not in the
#' publication); no extra random numbers are drawn at the default confirmatory
#' parameters.
#'
#' @inheritParams screen_cohort
#' @param q     Monthly attendance probability while due (scalar).
#' @param init  "due" or "gap".
#' @param detail  If TRUE return a list: `dx`, `scans` (attended scans) and the
#'   counts of `simulate_cohort()`.
#' @return Numeric vector of length 7 (named by `stage_list`): people
#'   diagnosed per stage; a list if `detail = TRUE`.
simulate_cohort_due <- function(
  q,
  ...,
  n = 1000,
  t = 120,
  m = 6,
  params = params_def,
  init = c("due", "gap"),
  detail = FALSE
) {
  init <- match.arg(init)
  params <- modify_params(params, list(...))
  types <- types_params(params)
  if (!is.null(types)) {
    return(sim_mix_types(types, params, n, detail, function(pr, nk) {
      simulate_cohort_due(
        q,
        n = nk,
        t = t,
        m = m,
        params = pr,
        init = init,
        detail = detail
      )
    }))
  }
  conf <- conf_params(params)
  conf_on <- !conf_is_default(conf)
  delay <- conf$Conf_delay
  tmat <- transition_matrix(
    annual_to_monthly(params$p_HCC),
    unlist(params[STAGE_P_NAMES])
  )
  p_move <- tmat[cbind(1:6, 2:7)]
  sym_prob <- c(0, unlist(params[STAGE_SYM_NAMES]), 1)
  us_prob <- c(0, unlist(params[STAGE_SENS_NAMES]), 1)
  if (conf_on) {
    us_prob <- c(1 - conf$Spec_US, us_prob[2:6], 0)
    sens <- c(0, unlist(conf[STAGE_CONF_NAMES]), 0)
  }
  slots <- replicate(m, numeric(7), simplify = FALSE)
  slots[[if (init == "due") m else 1]] <- c(n, rep(0, 6))
  dx <- recalls <- rec <- rep(0, 7)
  scans <- conf_tests <- false_dx <- 0
  missed <- rep(0, 5)
  mort <- sim_mort_params(params)
  dbg <- dhcc <- rep(0, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018: deaths first (mort_params)
      for (k in seq_len(m)) {
        d <- sim_mort_step(slots[[k]], mort)
        slots[[k]] <- d$vec
        dx[7] <- dx[7] + sum(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
      if (conf_on && delay == 1) {
        d <- sim_mort_step(rec, mort)
        rec <- d$vec
        dx[7] <- dx[7] + sum(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
    }
    for (k in seq_len(m)) {
      vec <- slots[[k]]
      move <- rbinom(6, vec[1:6], p_move)
      vec <- vec - c(move, 0) + c(0, move)
      sym <- rbinom(7, vec, sym_prob)
      dx <- dx + sym
      slots[[k]] <- vec - sym
    }
    back <- rep(0, 7)
    if (conf_on && delay == 1) {
      r <- sim_recall_month(rec, p_move, sym_prob, conf, sens)
      rec <- r$rec
      dx <- dx + r$sym
      w <- r$w
      dx <- dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + r$tested
      back <- w$back
    }
    due <- slots[[m]]
    att <- rbinom(7, due, q)
    scans <- scans + sum(att)
    pos <- rbinom(7, att, us_prob)
    recalls <- recalls + pos
    if (!conf_on) {
      dx <- dx + pos
      back <- att - pos
    } else if (delay == 0) {
      w <- sim_workup(pos, sens, conf$Spec_Conf)
      dx <- dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + sum(pos)
      back <- back + (att - pos + w$back)
    } else {
      rec <- rec + pos
      back <- back + (att - pos)
    }
    new <- replicate(m, numeric(7), simplify = FALSE)
    new[[1]] <- back
    for (k in seq_len(m - 1)) {
      new[[k + 1]] <- slots[[k]]
    }
    new[[m]] <- new[[m]] + (due - att)
    slots <- new
  }
  if (!detail) {
    return(setNames(dx, stage_list))
  }
  if (!conf_on) {
    conf_tests <- sum(recalls)
  }
  res <- sim_detail(dx, recalls, conf_tests, false_dx, missed, rec)
  sim_mort_detail(c(res, list(scans = scans)), mort, dbg, dhcc)
}

#' Stochastic analogue of screen_by_adherence().
#'
#' Ref: Cumming 2024, Sec. 2.1 (p. 4, three adherence cohorts) and Table 3.
#'
#' People are split into non-, partially and completely adherent groups
#' (multinomial draw), each group is simulated with `simulate_cohort()`
#' (attendance 0, `p_Att`, 1) and the diagnoses are summed.
#'
#' With `adherence = "due"` (paper 2, not in the publication) each group is
#' simulated with `simulate_cohort_due()` and monthly due-attendance
#' probabilities `Att_Low`, `Att_Med`, `Att_High` and class shares `Pi_*` (required;
#' error if missing; p_NA, p_CA, p_Att are not read); `Att_*` are per due month.
#' `init` is only used in that mode.
#'
#' @inheritParams screen_by_adherence
#' @param detail  If TRUE return a list with `dx` and the confirmatory-step
#'   counts of `simulate_cohort()` summed over the three groups (and `scans`
#'   when `adherence = "due"`). The confirmatory parameters are read from
#'   `params` (defaults when absent).
#' @return Numeric vector of length 7: people diagnosed per stage; a list if
#'   `detail = TRUE`.
simulate_by_adherence <- function(
  ...,
  n = 1000,
  t = 120,
  m = 6,
  params = params_def,
  adherence = c("scheduled", "due"),
  init = c("due", "gap"),
  detail = FALSE
) {
  adherence <- match.arg(adherence)
  init <- match.arg(init)
  params <- modify_params(params, list(...))
  due <- if (adherence == "due") due_class_params(params)
  # Ref: Supplement Sec. 3.1 (p. 11, partially adherent = 1 - p_NA - p_CA)
  prob <- if (adherence == "due") {
    unlist(due$pi)
  } else {
    c(params$p_NA, 1 - params$p_NA - params$p_CA, params$p_CA)
  }
  n_group <- as.vector(rmultinom(1, n, prob))
  # Ref: Cumming 2024, Sec. 2.1 (attendance 0, p_Att, 1 per cohort)
  if (adherence == "due") {
    q <- unlist(due$q)
    runs <- mapply(
      function(ng, a) {
        simulate_cohort_due(
          a,
          n = ng,
          t = t,
          m = m,
          params = params,
          init = init,
          detail = detail
        )
      },
      n_group,
      q,
      SIMPLIFY = FALSE
    )
  } else {
    att <- c(0, params$p_Att, 1)
    runs <- mapply(
      function(ng, a) {
        simulate_cohort(a, n = ng, t = t, m = m, params = params, detail = detail)
      },
      n_group,
      att,
      SIMPLIFY = FALSE
    )
  }
  sum_runs(runs, detail)
}
