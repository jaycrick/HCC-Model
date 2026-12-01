# Model core (file R/model_core.R)
# Core Markov model functions: parameter handling, transition matrix,
# untreated progression, ultrasound detection, adherence model, life-years
# calculation, and sensitivity-analysis helpers.
# All functions are pure (no file I/O, no set.seed) -- they depend only on
# objects initialised in R/setup.R (`stage_list`, `params_def`).
#
# Model structure: monthly discrete-time Markov cohort over the seven states
# in `stage_list` (Cirrhosis -> BCLC 0 -> A -> B -> C -> D -> Mortality);
# Cumming et al. 2024, Cancers 16:2745, Sec. 2.1 and Fig. 1.
# p_HCC is an ANNUAL probability; p_0..p_D, Sens_*, Sym_* are MONTHLY or
# per-event probabilities (paper Tables 1-3).
# Notation follows the paper (Tables 2-3, Fig. 1): p_*, Sens_*, Sym_*, L_*,
# p_NA, p_CA, p_Att. Short local names (vec, Dx, sym, us) have no paper symbol.

# ----- Constants --------------------------------------------------------------

# Sym_B = SYM_B_RATIO * Sym_A: symptomatic detection of BCLC B is assumed eight
# times that of BCLC A. Source: Cumming et al. 2024, Supplement Sec. 2.1.3,
# footnote 4 (midpoint of the Sym_A = 0 and Sym_B = 0 MLEs).
SYM_B_RATIO <- 8

# ----- Parameter handling -----------------------------------------------------

#' Override named parameters, erroring on any name that is not a parameter.
#'
#' This is what stops a typo such as `p_att` from silently returning the
#' baseline (finding C2).
#'
#' The optional confirmatory-test parameters (`CONF_NAMES`, paper 2) are always
#' accepted, also when `params` does not contain them (paper 1's CSV does not);
#' likewise the growth-type parameters (`TYPE_NAMES`) and the mortality
#' parameters (`MORT_NAMES`).
#'
#' Ref: none (code safeguard, not part of the publication's model).
#'
#' @param params     Named list of parameters (e.g. `params_def`).
#' @param overrides  Named list of replacement values.
#' @return `params` with the overrides applied.
modify_params <- function(params, overrides) {
  if (length(overrides) == 0) {
    return(params)
  }
  nms <- names(overrides)
  if (is.null(nms) || any(nms == "")) {
    stop("unnamed parameter override(s); all overrides must be named")
  }
  unknown <- setdiff(nms, c(names(params), CONF_NAMES, TYPE_NAMES, MORT_NAMES))
  if (length(unknown) > 0) {
    stop("unknown parameter(s): ", paste(unknown, collapse = ", "))
  }
  params[nms] <- overrides
  params
}

# ----- Probability conversion and transition matrix ---------------------------

#' Convert an annual probability to the equivalent monthly probability.
#'
#' Assumes a constant hazard: p_month = 1 - (1 - p_annual)^(1/12).
#' Ref: Fleurence & Hollenbeak 2007, PharmacoEconomics 25(1):3-6; applied to
#' p_HCC, the only annual probability (Cumming 2024, Table 2).
#'
#' @param p  Annual probability (scalar or vector).
#' @return Monthly probability, same shape as `p`.
annual_to_monthly <- function(p) {
  # Ref: Fleurence & Hollenbeak 2007 (rate-to-probability conversion)
  1 - (1 - p)^(1 / 12)
}

#' Build the 7x7 monthly transition matrix.
#'
#' Cirrhosis -> BCLC 0 with probability `p_HCC_month`; each BCLC stage
#' progresses to the next with its own probability; BCLC D -> Mortality;
#' Mortality is absorbing.
#'
#' Ref: Cumming 2024, Sec. 2.1 and Fig. 1 (base model of undiagnosed HCC;
#' arrows p_HCC, p_0, p_A, p_B, p_C, p_D).
#'
#' @param p_HCC_month  Monthly probability of developing HCC from cirrhosis.
#' @param p_stage      Monthly progression probabilities (p_0, p_A, p_B, p_C,
#'                     p_D), in that order.
#' @return 7x7 row-stochastic matrix with dimnames `stage_list`.
transition_matrix <- function(p_HCC_month, p_stage) {
  stopifnot(length(p_stage) == 5)
  # Ref: Cumming 2024, Fig. 1 (arrow probabilities out of each state)
  p <- c(p_HCC_month, unname(p_stage)) # progression out of states 1..6
  tm <- matrix(0, 7, 7, dimnames = list(stage_list, stage_list))
  # Ref: Cumming 2024, Fig. 1 (stay with probability 1 - p)
  tm[cbind(1:6, 1:6)] <- 1 - p # stay in state
  # Ref: Cumming 2024, Fig. 1 (move to the next state with probability p)
  tm[cbind(1:6, 2:7)] <- p # move to the next state
  tm[7, 7] <- 1 # Mortality absorbing; Ref: Cumming 2024, Fig. 1 (Death)
  tm
}

# ----- Base progression model -------------------------------------------------

#' Markov progression of an untreated cohort.
#'
#' Ref: Cumming 2024, Sec. 2.1 and Fig. 1 (base model of undiagnosed HCC).
#'
#' @param ...     Parameter overrides by name (e.g. `p_HCC = 0.03`); unknown
#'                names are an error.
#' @param n       Starting cohort size (all in Cirrhosis at t = 0).
#' @param t       Number of months to run.
#' @param params  Named parameter list (default `params_def`).
#' @return Tibble with one column per `stage_list` state (people per stage).
progress_untreated <- function(..., n = 100, t = 120, params = params_def) {
  params <- modify_params(params, list(...))
  tmat <- transition_matrix(
    annual_to_monthly(params$p_HCC), # p_HCC is annual (Table 2)
    unlist(params[STAGE_P_NAMES]) # p_0..p_D are already monthly (Table 1)
  )
  # Ref: Cumming 2024, Sec. 2.1 (monthly steps; all start in Cirrhosis).
  # Chapman-Kolmogorov: t monthly steps.
  stage <- c(n, rep(0, 6)) %*% (tmat %^% t)
  as_tibble(stage, .name_repair = ~stage_list)
}


# ----- Ultrasound detection model (by attendance probability) -----------------

#' N x k matrix of the named parameters, recycling length-1 entries to N rows.
#'
#' Ref: none (helper for the vectorised engine).
#'
#' @param params  Named list; each element has length 1 or N.
#' @param nms     Names of the parameters to extract.
#' @param N       Number of rows.
#' @return N x length(nms) numeric matrix.
param_matrix <- function(params, nms, N) {
  matrix(unlist(lapply(params[nms], rep_len, N)), nrow = N)
}

#' Number of parallel cohorts implied by the (possibly vector) inputs.
#'
#' Ref: none (helper for the vectorised engine).
#'
#' @param params  Named parameter list (each element length 1 or N).
#' @param ...     Further vectors (`Pr_Att`, `n`) of length 1 or N.
#' @return Integer N (the longest input length).
n_cohorts <- function(params, ...) {
  max(lengths(params), lengths(list(...)))
}

#' Confirmatory-test parameters of `params`, with defaults for absent names.
#'
#' Returns all of `CONF_NAMES` (Spec_US, Spec_Conf, Conf_delay, Conf_p, Sens_Conf_0..D).
#' Names missing from `params` (paper 1) take `CONF_DEFAULTS`, which reproduce
#' the model without a work-up step. Adherence parameters are not touched; see
#' `due_class_params()` for those.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param params  Named parameter list (elements of length 1 or N).
#' @return Named list over `CONF_NAMES`.
conf_params <- function(params) {
  out <- CONF_DEFAULTS
  have <- intersect(CONF_NAMES, names(params))
  out[have] <- params[have]
  out
}

#' Growth-type parameters of `params`, or NULL when types are inactive.
#'
#' Types are inactive (NULL) when none of `TYPE_NAMES` is in `params`, or when
#' `Pi_Int` is 1 for every cohort (one homogeneous reference type), so the
#' engines then take their original code path. Otherwise all five names are
#' required and the shares must sum to 1 (tolerance 1e-8).
#'
#' Ref: Nathani 2021; plan NH-v1 S2 (not in the publication)
#'
#' @param params  Named parameter list (elements of length 1 or N).
#' @return NULL, or list(pi = list of 3 shares Fast, Int, Slow; theta = list of
#'   3 rate multipliers, with Int = 1).
types_params <- function(params) {
  have <- intersect(TYPE_NAMES, names(params))
  if (length(have) == 0) {
    return(NULL)
  }
  miss <- setdiff(TYPE_NAMES, have)
  if (length(miss) > 0) {
    stop("growth types require parameter(s): ", paste(miss, collapse = ", "))
  }
  if (all(params$Pi_Int == 1)) {
    return(NULL)
  }
  pi <- unname(lapply(params[TYPE_PI_NAMES], identity))
  if (any(abs(Reduce(`+`, pi) - 1) > 1e-8)) {
    stop("Pi_Fast + Pi_Int + Pi_Slow must equal 1 (tolerance 1e-8)")
  }
  list(pi = pi, theta = list(params$Theta_Fast, 1, params$Theta_Slow))
}

#' Scale the stage progression probabilities p_0..p_C for one growth type.
#'
#' p_X,k = 1 - (1 - p_X)^theta_k (rate multiplied by theta_k); p_D is driven by
#' liver function and is not scaled. `theta == 1` leaves p unchanged exactly.
#'
#' Ref: Nathani 2021; plan NH-v1 S2 (not in the publication)
#'
#' @param params  Named parameter list.
#' @param theta   Rate multiplier (length 1 or length of the parameters).
#' @return `params` with p_0..p_C scaled.
scale_type_p <- function(params, theta) {
  for (nm in STAGE_P_NAMES[1:4]) {
    p <- params[[nm]]
    params[[nm]] <- ifelse(theta == 1, p, 1 - (1 - p)^theta)
  }
  params
}

#' Run a deterministic engine with the growth-type mixture.
#'
#' People do not interact, so the mixture is the Pi-weighted sum of per-type
#' cohorts. Each of the N input rows becomes 3 rows (Fast, Int, Slow) with
#' p_0..p_C scaled and `n` multiplied by Pi_k; the engine runs once on 3N rows
#' and the type rows are summed back for every output element. The type is
#' drawn at HCC onset and fixed, but people in Cirrhosis have no type yet and
#' Cirrhosis dynamics do not depend on it, so splitting the starting Cirrhosis
#' cohort by Pi_k at month 0 is exactly equivalent (independent assignment).
#'
#' Ref: Nathani 2021; plan NH-v1 S2 (not in the publication)
#'
#' @param types   List from `types_params()`.
#' @param engine  `function(x, params, n, conf)` returning the engine's list.
#' @param x       Attendance argument (`Pr_Att` or `q`), length 1 or N.
#' @param params  Named parameter list.
#' @param n       Cohort sizes.
#' @param conf    List from `conf_params()`.
#' @param N       Number of input rows.
#' @return The engine's list with every element summed over the types.
mix_types_mat <- function(types, engine, x, params, n, conf, N) {
  rep3 <- function(v) rep(rep_len(v, N), 3)
  stacked <- lapply(params, rep3)
  theta <- unlist(lapply(types$theta, rep_len, N))
  stacked <- scale_type_p(stacked, theta)
  n_type <- unlist(lapply(types$pi, function(p) rep_len(n, N) * rep_len(p, N)))
  conf3 <- lapply(conf, rep3)
  res <- engine(rep3(x), stacked, n_type, conf3)
  rows <- split(seq_len(3 * N), rep(1:3, each = N))
  lapply(res, sum_groups, rows = rows)
}

#' Mortality parameters of `params` as engine-ready arrays, or NULL if inactive.
#'
#' Inactive (NULL) when none of `MORT_NAMES` is in `params` or all given values
#' are 0, so the engines then take their original code path (bit-identical,
#' no extra random numbers). Absent names are 0. Errors if a value is outside
#' [0, 1] or `Mu_bg + Mu_X > 1` (competing risks).
#'
#' Semantics (all engines). At the START of each month, before progression,
#' every undiagnosed person (any slot, and Recall) in state s dies of a
#' non-HCC cause with probability `Mu_bg`, or of HCC with probability `Mu_X`
#' (stages 0..C only; competing, so survive with 1 - Mu_bg - Mu_X); the
#' survivors then follow the existing sequence (progression, symptomatic
#' detection, screening, work-up). HCC deaths are added to `dx[, 7]`, exactly
#' like the existing BCLC D -> Mortality flow, which is also an undiagnosed HCC
#' death (`sym_prob[, 7] = 1` moves anyone reaching Mortality into `dx[, 7]`).
#' Non-HCC deaths are removed from the cohort and never reach `dx[, 7]`; they
#' are counted in `deaths_bg`.
#'
#' Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3 (not in the publication)
#'
#' @param params  Named parameter list (elements of length 1 or N).
#' @param N       Number of cohorts.
#' @return NULL, or list(bg = length-N `Mu_bg`; hcc = N x 7 matrix with
#'   `Mu_0..Mu_C` in columns 2-5 (BCLC 0..C) and 0 elsewhere).
mort_params <- function(params, N = 1) {
  have <- intersect(MORT_NAMES, names(params))
  vals <- lapply(setNames(MORT_NAMES, MORT_NAMES), function(nm) {
    if (nm %in% have) params[[nm]] else 0
  })
  if (length(have) == 0 || all(unlist(vals) == 0)) {
    return(NULL)
  }
  if (any(unlist(vals) < 0 | unlist(vals) > 1)) {
    stop("Mu_bg and Mu_0..Mu_C must be probabilities in [0, 1]")
  }
  bg <- rep_len(vals$Mu_bg, N)
  hcc <- cbind(0, param_matrix(vals, MORT_HCC_NAMES, N), 0, 0)
  if (any(bg + hcc > 1 + 1e-12)) {
    stop("Mu_bg + Mu_X must be <= 1 (competing risks)")
  }
  list(bg = bg, hcc = hcc)
}

#' One month of deaths among undiagnosed people (N x 7 state matrix).
#'
#' Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3 (not in the publication)
#'
#' @param vec   N x 7 people (undiagnosed or in Recall) by true state.
#' @param mort  List from `mort_params()`.
#' @return List: `vec` (survivors), `bg` (N x 7 non-HCC deaths), `hcc` (N x 7
#'   HCC deaths by stage; add `rowSums(hcc)` to `dx[, 7]`).
mort_step <- function(vec, mort) {
  bg <- vec * mort$bg
  hcc <- vec * mort$hcc
  list(vec = vec - bg - hcc, bg = bg, hcc = hcc)
}

#' Add the mortality counts to an engine's result list (when active).
#'
#' @param res   Engine result list.
#' @param mort  List from `mort_params()`, or NULL.
#' @param bg    N x 7 non-HCC deaths by true state.
#' @param hcc   N x 7 HCC deaths from undiagnosed stages 0..C (the D column is
#'              0: the D -> Mortality flow is recorded in `dx[, 7]` as before;
#'              these deaths are also already inside `dx[, 7]`).
#' @return `res`, with `deaths_bg` and `deaths_hcc` appended if `mort` is not
#'   NULL. Then `sum(dx) + sum(undiagnosed) + sum(in_recall) + sum(false_dx) +
#'   sum(deaths_bg)` equals the total cohort size.
mort_result <- function(res, mort, bg, hcc) {
  if (is.null(mort)) {
    return(res)
  }
  colnames(bg) <- colnames(hcc) <- stage_list
  c(res, list(deaths_bg = bg, deaths_hcc = hcc))
}

#' Are all confirmatory-test parameters at their defaults?
#'
#' TRUE means every positive ultrasound is a diagnosis in the same month, which
#' is the model of paper 1; the engines then take their original code path. Also
#' checks that `Conf_delay` is 0 or 1 and the same for all N cohorts, that
#' `0 < Conf_p <= 1` and that `Conf_p = 1` when `Conf_delay = 0` (the test is
#' then immediate). `Conf_p` is the monthly probability that a person in Recall
#' has the confirmatory test (geometric wait; plan NH-v1 S4).
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param conf  List from `conf_params()`.
#' @return TRUE or FALSE.
conf_is_default <- function(conf) {
  delay <- unique(conf$Conf_delay)
  if (length(delay) != 1 || !(delay %in% c(0, 1))) {
    stop("Conf_delay must be 0 or 1, the same for every cohort")
  }
  cp <- as.numeric(conf$Conf_p)
  if (anyNA(cp) || any(cp <= 0) || any(cp > 1)) {
    stop("Conf_p must satisfy 0 < Conf_p <= 1")
  }
  if (delay == 0 && any(cp != 1)) {
    stop("Conf_p must be 1 when Conf_delay = 0 (the test is immediate)")
  }
  identical(
    lapply(conf, function(x) unique(as.numeric(x))),
    lapply(CONF_DEFAULTS, as.numeric)
  )
}

#' Confirmatory-test outcomes for people sent to work-up (N x 7 by true state).
#'
#' Cirrhosis people (column 1) are falsely diagnosed with probability
#' `1 - Spec_Conf`; HCC people of stage X (columns 2-6) are diagnosed with
#' probability `Sens_Conf_X`. Everyone else returns to surveillance. Columns 1
#' and 7 of `sens` are 0, so `dx` never has Cirrhosis or Mortality counts.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param pos   N x 7 people having the confirmatory test.
#' @param sens  N x 7 matrix `cbind(0, Sens_Conf_0..D, 0)`.
#' @param spec  Length-N `Spec_Conf`.
#' @return List: `dx` (N x 7 true diagnoses), `false` (length N false
#'   diagnoses), `back` (N x 7 returned undiagnosed), `missed` (N x 5).
conf_workup <- function(pos, sens, spec) {
  dx <- pos * sens
  back <- pos - dx
  false <- pos[, 1] * (1 - spec)
  back[, 1] <- pos[, 1] - false
  list(dx = dx, false = false, back = back, missed = back[, 2:6, drop = FALSE])
}

#' Add the confirmatory-step counts to an engine's result list.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param res        List with `dx`, `undiagnosed` (and `scans`).
#' @param recalls    N x 7 recalls by true state.
#' @param conf_tests Length-N confirmatory tests run.
#' @param false_dx   Length-N false diagnoses.
#' @param missed     N x 5 missed at the confirmatory test.
#' @param rec        N x 7 people still in Recall at the end.
#' @return `res` with `recalls`, `fp_recalls`, `conf_tests`, `false_dx`,
#'   `missed_at_conf` and `in_recall` added.
conf_result <- function(res, recalls, conf_tests, false_dx, missed, rec) {
  colnames(recalls) <- colnames(rec) <- stage_list
  colnames(missed) <- stage_list[2:6]
  c(
    res,
    list(
      recalls = recalls,
      fp_recalls = unname(recalls[, 1]),
      conf_tests = conf_tests,
      false_dx = false_dx,
      missed_at_conf = missed,
      in_recall = rec
    )
  )
}

#' Vectorised ultrasound detection model: N cohorts at once.
#'
#' Same model and same order of operations as the scalar loop (each month:
#' progress, symptomatic detection, and every `m` months attended ultrasound),
#' but on an N x 7 state matrix with element-wise column updates instead of
#' `vec %*% tmat` (the transition matrix is almost all zeros).
#'
#' Ref: Cumming 2024, Fig. 1 (treatment layer: symptoms or incidental
#' diagnosis with probability Sym_X, else 6-monthly ultrasound that is
#' attended with probability p_Att and detects with probability Sens_X) and
#' Sec. 2.1 (p. 4, scheduled surveillance).
#'
#' @param Pr_Att  Attendance probability, length 1 or N.
#' @param params  Named parameter list (like `params_def`); each element has
#'                length 1 or N.
#' @param n       Cohort size, length 1 or N.
#' @param t       Total follow-up in months.
#' @param m       Ultrasound interval in months.
#' @param conf    Confirmatory-test parameters, `conf_params(params)` by default.
#'                At the defaults (every positive ultrasound is diagnosed at
#'                once, no false positives) the original code path runs.
#'                Otherwise a positive ultrasound sends the person to a
#'                confirmatory test in the same month (`Conf_delay = 0`) or the
#'                next (`Conf_delay = 1`, spent in Recall, where people still
#'                progress and can present symptomatically); see
#'                `papers/stochastic/literature/confirmatory_test_spec.md`
#'                (not in the publication). Cirrhosis people then also attend
#'                and can be recalled.
#' @return List with `dx` and `undiagnosed`, both N x 7 matrices with
#'   colnames `stage_list`, and the confirmatory-step counts: `recalls` (N x 7
#'   positive ultrasounds by true state), `fp_recalls` (length N, recalls from
#'   Cirrhosis), `conf_tests` (length N), `false_dx` (length N, Cirrhosis
#'   people falsely diagnosed; not in `dx`), `missed_at_conf` (N x 5, stages
#'   0-D) and `in_recall` (N x 7, still in Recall at month `t`). Then
#'   `sum(dx) + sum(undiagnosed) + sum(in_recall) + sum(false_dx)` equals the
#'   total cohort size.
screen_cohort_core_mat <- function(Pr_Att, params, n, t, m, conf) {
  N <- n_cohorts(params, Pr_Att, n)
  # Ref: Cumming 2024, Fig. 1 (arrow probabilities; p_HCC is annual)
  p <- cbind(
    annual_to_monthly(rep_len(params$p_HCC, N)),
    param_matrix(params, STAGE_P_NAMES, N)
  )
  stay <- 1 - p # same expression as transition_matrix()
  # Ref: Cumming 2024, Fig. 1 and Tables 2-3 (Sym_X; Cirrhosis 0, Death 1)
  sym_prob <- cbind(0, param_matrix(params, STAGE_SYM_NAMES, N), 1)
  # Ref: Cumming 2024, Fig. 1 and Tables 2-3 (Sens_X)
  US_probs <- cbind(0, param_matrix(params, STAGE_SENS_NAMES, N), 1)
  # Ref: Cumming 2024, Fig. 1 (attend ultrasound: p_NA, p_CA, p_Att)
  attend <- cbind(0, matrix(rep_len(Pr_Att, N), N, 5), 1)
  vec <- cbind(rep_len(n, N), matrix(0, N, 6)) # undiagnosed per state
  mort <- mort_params(params, N)
  if (!conf_is_default(conf)) {
    return(screen_cohort_conf_mat(
      vec,
      p,
      stay,
      sym_prob,
      US_probs,
      Pr_Att,
      conf,
      t,
      m,
      mort
    ))
  }
  Dx <- matrix(0, N, 7)
  recalls <- matrix(0, N, 7)
  dbg <- dhcc <- matrix(0, N, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3: deaths first (mort_params)
      d <- mort_step(vec, mort)
      vec <- d$vec
      Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
      dbg <- dbg + d$bg
      dhcc <- dhcc + d$hcc
    }
    # Ref: Cumming 2024, Fig. 1 ("1 month", progress to next BCLC stage)
    vec <- progress_step(vec, p, stay)
    # Ref: Cumming 2024, Fig. 1 (symptoms or incidental diagnosis, Sym_X)
    sym <- vec * sym_prob
    Dx <- Dx + sym
    vec <- vec - sym
    # Ref: Cumming 2024, Fig. 1 (6 months since last scheduled ultrasound?)
    if (i %% m == 0) {
      # Ref: Cumming 2024, Fig. 1 (attend ultrasound? HCC detected? Sens_X)
      us <- (vec * attend) * US_probs
      Dx <- Dx + us
      vec <- vec - us
      recalls <- recalls + us # defaults: every positive is diagnosed at once
    }
  }
  colnames(Dx) <- colnames(vec) <- stage_list
  res <- conf_result(
    list(dx = Dx, undiagnosed = vec),
    recalls,
    rowSums(recalls),
    numeric(N),
    matrix(0, N, 5),
    matrix(0, N, 7)
  )
  mort_result(res, mort, dbg, dhcc)
}

#' Scheduled-surveillance engine, with the growth-type mixture when active.
#'
#' Entry point of the scheduled engine; see `screen_cohort_core_mat()` for the
#' arguments and the return value. With growth types (`types_params()` not NULL)
#' the result is the Pi-weighted sum over the types (`mix_types_mat()`);
#' otherwise the original engine runs unchanged.
#'
#' Ref: Nathani 2021; plan NH-v1 S2 (not in the publication)
#'
#' @inheritParams screen_cohort_core_mat
#' @return As `screen_cohort_core_mat()`.
screen_cohort_mat <- function(Pr_Att, params, n, t, m, conf = conf_params(params)) {
  types <- types_params(params)
  if (is.null(types)) {
    return(screen_cohort_core_mat(Pr_Att, params, n, t, m, conf))
  }
  mix_types_mat(
    types,
    function(x, pr, nn, cf) screen_cohort_core_mat(x, pr, nn, t, m, cf),
    Pr_Att,
    params,
    n,
    conf,
    n_cohorts(params, Pr_Att, n)
  )
}

#' Scheduled-surveillance engine with a confirmatory-test step.
#'
#' The non-default path of `screen_cohort_mat()`; same order of operations
#' with the work-up steps inserted (spec Sec. 2.1). Only columns 1-6 take part
#' in Recall and in the specificity logic; Mortality (column 7) is removed by
#' Sym_7 = 1 as before. People returning from a delayed confirmatory test are
#' held back until after that month's ultrasound, so they are not re-screened
#' in the month of the test.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param vec       N x 7 undiagnosed people at the start.
#' @param p         N x 6 progression probabilities.
#' @param stay      `1 - p`.
#' @param sym_prob  N x 7 symptomatic detection probabilities.
#' @param US_probs  N x 7 matrix `cbind(0, Sens_0..D, 1)` (columns 2-6 used).
#' @param Pr_Att    Attendance probability, length 1 or N.
#' @param conf      List from `conf_params()` (not all defaults).
#' @param t         Months.
#' @param m         Ultrasound interval in months.
#' @param mort      List from `mort_params()`, or NULL.
#' @return As `screen_cohort_mat()`.
screen_cohort_conf_mat <- function(
  vec,
  p,
  stay,
  sym_prob,
  US_probs,
  Pr_Att,
  conf,
  t,
  m,
  mort = NULL
) {
  N <- nrow(vec)
  delay <- unique(conf$Conf_delay)
  pos_prob <- cbind(1 - rep_len(conf$Spec_US, N), US_probs[, 2:6, drop = FALSE], 0)
  attend <- matrix(rep_len(Pr_Att, N), N, 7)
  sens <- cbind(0, param_matrix(conf, STAGE_CONF_NAMES, N), 0)
  spec <- rep_len(conf$Spec_Conf, N)
  cp <- rep_len(conf$Conf_p, N)
  Dx <- recalls <- rec <- matrix(0, N, 7)
  conf_tests <- false_dx <- numeric(N)
  missed <- matrix(0, N, 5)
  dbg <- dhcc <- matrix(0, N, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3: deaths first (mort_params)
      d <- mort_step(vec, mort)
      vec <- d$vec
      Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
      dbg <- dbg + d$bg
      dhcc <- dhcc + d$hcc
      if (delay == 1) {
        d <- mort_step(rec, mort)
        rec <- d$vec
        Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
    }
    vec <- progress_step(vec, p, stay)
    sym <- vec * sym_prob
    Dx <- Dx + sym
    vec <- vec - sym
    held <- matrix(0, N, 7)
    if (delay == 1) {
      rec <- progress_step(rec, p, stay)
      sym <- rec * sym_prob
      Dx <- Dx + sym
      rec <- rec - sym
      # Conf_p of Recall is tested; the rest waits (geometric time in Recall)
      tested <- rec * cp
      rec <- rec - tested
      w <- conf_workup(tested, sens, spec)
      Dx <- Dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + rowSums(tested)
      held <- w$back
    }
    if (i %% m == 0) {
      pos <- (vec * attend) * pos_prob
      recalls <- recalls + pos
      if (delay == 0) {
        w <- conf_workup(pos, sens, spec)
        Dx <- Dx + w$dx
        false_dx <- false_dx + w$false
        missed <- missed + w$missed
        conf_tests <- conf_tests + rowSums(pos)
        vec <- vec - pos + w$back
      } else {
        rec <- rec + pos
        vec <- vec - pos
      }
    }
    vec <- vec + held
  }
  colnames(Dx) <- colnames(vec) <- stage_list
  res <- conf_result(
    list(dx = Dx, undiagnosed = vec),
    recalls,
    conf_tests,
    false_dx,
    missed,
    rec
  )
  mort_result(res, mort, dbg, dhcc)
}

#' Vectorised "due-until-attend" detection model: N cohorts at once.
#'
#' Alternative to `screen_cohort_mat()` for the 3-class adherence model of
#' paper 2 (not in the publication). There is no fixed scan calendar. A person
#' is either not due (they attended a scan fewer than `m` months ago) or due,
#' and a due person attends with probability `q` EACH MONTH until they attend.
#' So `q` is a per-due-month probability, not a per-scheduled-scan one as
#' `Pr_Att` is in `screen_cohort_mat()`.
#'
#' State: a list of `m` N x 7 matrices (undiagnosed people per disease state)
#' indexed by clock slot. At the attendance step of a month, slot k < m holds
#' people who attended k months earlier (not due) and slot m holds the due
#' people. After a scan in month s the person is therefore next able to attend
#' in month s + m, as in `due_exposure()` (R/adherence_data.R).
#'
#' Each month, in the same order as `screen_cohort_mat()`: (1) progression on
#' every slot, (2) symptomatic detection (Sym_X) on every slot, (3) due people
#' attend with probability `q` and attenders are detected with Sens_X (the
#' Cirrhosis column has Sens 0 and the Mortality column 1, as in
#' `screen_cohort_mat()`); attended-but-undetected people go to slot 1, other
#' not-due people move one slot on and due non-attenders stay due.
#'
#' `init = "gap"`: at t = 0 everyone has just been scanned (slot 1 at month 1),
#' so the first possible scan is in month m. With q = 1 the scan months are
#' m, 2m, 3m, ..., exactly those of `screen_cohort_mat()` with Pr_Att = 1.
#' `init = "due"`: everyone is due in month 1. Assumption (off by one): the
#' data fit (`due_exposure()`) counts month 0 as the first due month, whereas
#' the first model step is month 1; a person with exposure T months in the data
#' corresponds to t = T model months, month i being data month i - 1.
#'
#' Ref: plan 2026-11-24, Sec. 4 S3 (not in the publication); the monthly
#' sequence follows Cumming 2024, Fig. 1.
#'
#' @param q       Monthly attendance probability while due, length 1 or N.
#' @param params  Named parameter list; each element has length 1 or N.
#' @param n       Cohort size, length 1 or N.
#' @param t       Total follow-up in months.
#' @param m       Months from an attended scan to the next possible one.
#' @param init    "due" (everyone due in month 1) or "gap" (everyone just
#'                scanned at month 0).
#' @param conf    Confirmatory-test parameters, `conf_params(params)` by
#'                default; see `screen_cohort_mat()`. People who leave the
#'                work-up undiagnosed (missed, or a cleared false positive) go
#'                to slot 1 of the month of the confirmatory test, i.e. the
#'                clock restarts there (spec Sec. 2.3); with `Conf_delay = 1`
#'                the next scan is therefore `m + 1` months after the positive
#'                one. At the defaults the original code path runs.
#' @return List with `dx` and `undiagnosed` (N x 7 matrices, colnames
#'   `stage_list`; `undiagnosed` is summed over clock slots), `scans`
#'   (length N, expected number of attended scans per cohort, Cirrhosis
#'   attenders included) and the confirmatory-step counts `recalls`,
#'   `fp_recalls`, `conf_tests`, `false_dx`, `missed_at_conf`, `in_recall` as
#'   in `screen_cohort_mat()`.
screen_cohort_due_core_mat <- function(q, params, n, t, m, init, conf) {
  N <- n_cohorts(params, q, n)
  p <- cbind(
    annual_to_monthly(rep_len(params$p_HCC, N)),
    param_matrix(params, STAGE_P_NAMES, N)
  )
  stay <- 1 - p
  sym_prob <- cbind(0, param_matrix(params, STAGE_SYM_NAMES, N), 1)
  US_probs <- cbind(0, param_matrix(params, STAGE_SENS_NAMES, N), 1)
  qv <- rep_len(q, N) # row-wise: multiplies each column of an N x 7 matrix
  slots <- replicate(m, matrix(0, N, 7), simplify = FALSE)
  slots[[if (init == "due") m else 1]] <- cbind(rep_len(n, N), matrix(0, N, 6))
  mort <- mort_params(params, N)
  if (!conf_is_default(conf)) {
    return(screen_cohort_due_conf_mat(
      slots,
      p,
      stay,
      sym_prob,
      US_probs,
      qv,
      conf,
      t,
      mort
    ))
  }
  Dx <- recalls <- matrix(0, N, 7)
  scans <- numeric(N)
  dbg <- dhcc <- matrix(0, N, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3: deaths first (mort_params)
      for (k in seq_len(m)) {
        d <- mort_step(slots[[k]], mort)
        slots[[k]] <- d$vec
        Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
    }
    for (k in seq_len(m)) {
      vec <- progress_step(slots[[k]], p, stay)
      sym <- vec * sym_prob
      Dx <- Dx + sym
      slots[[k]] <- vec - sym
    }
    due <- slots[[m]]
    att <- due * qv
    us <- att * US_probs
    Dx <- Dx + us
    recalls <- recalls + us # defaults: every positive is diagnosed at once
    scans <- scans + rowSums(att)
    new <- replicate(m, matrix(0, N, 7), simplify = FALSE)
    new[[1]] <- att - us
    for (k in seq_len(m - 1)) {
      new[[k + 1]] <- slots[[k]]
    }
    new[[m]] <- new[[m]] + (due - att)
    slots <- new
  }
  vec <- Reduce(`+`, slots)
  colnames(Dx) <- colnames(vec) <- stage_list
  res <- conf_result(
    list(dx = Dx, undiagnosed = vec, scans = scans),
    recalls,
    rowSums(recalls),
    numeric(N),
    matrix(0, N, 5),
    matrix(0, N, 7)
  )
  mort_result(res, mort, dbg, dhcc)
}

#' Due-until-attend engine, with the growth-type mixture when active.
#'
#' Entry point of the due engine; see `screen_cohort_due_core_mat()` for the
#' arguments and the return value. Growth types as in `screen_cohort_mat()`.
#'
#' Ref: Nathani 2021; plan NH-v1 S2 (not in the publication)
#'
#' @inheritParams screen_cohort_due_core_mat
#' @return As `screen_cohort_due_core_mat()`.
screen_cohort_due_mat <- function(
  q,
  params,
  n,
  t,
  m,
  init = c("due", "gap"),
  conf = conf_params(params)
) {
  init <- match.arg(init)
  types <- types_params(params)
  if (is.null(types)) {
    return(screen_cohort_due_core_mat(q, params, n, t, m, init, conf))
  }
  mix_types_mat(
    types,
    function(x, pr, nn, cf) screen_cohort_due_core_mat(x, pr, nn, t, m, init, cf),
    q,
    params,
    n,
    conf,
    n_cohorts(params, q, n)
  )
}

#' Due-until-attend engine with a confirmatory-test step.
#'
#' The non-default path of `screen_cohort_due_mat()`; order of operations per
#' month as in spec Sec. 2.1: progression and Sym_X on every slot and on
#' Recall, the confirmatory test on Recall (`Conf_delay = 1`), then the due
#' slot attends. People leaving work-up undiagnosed join `new[[1]]`.
#'
#' Ref: papers/stochastic/literature/confirmatory_test_spec.md (not in the publication)
#'
#' @param slots     List of `m` N x 7 matrices (the initial clock state).
#' @param p         N x 6 progression probabilities.
#' @param stay      `1 - p`.
#' @param sym_prob  N x 7 symptomatic detection probabilities.
#' @param US_probs  N x 7 matrix `cbind(0, Sens_0..D, 1)` (columns 2-6 used).
#' @param qv        Length-N attendance probability while due.
#' @param conf      List from `conf_params()` (not all defaults).
#' @param t         Months.
#' @param mort      List from `mort_params()`, or NULL.
#' @return As `screen_cohort_due_mat()`.
screen_cohort_due_conf_mat <- function(
  slots,
  p,
  stay,
  sym_prob,
  US_probs,
  qv,
  conf,
  t,
  mort = NULL
) {
  m <- length(slots)
  N <- nrow(slots[[1]])
  delay <- unique(conf$Conf_delay)
  pos_prob <- cbind(1 - rep_len(conf$Spec_US, N), US_probs[, 2:6, drop = FALSE], 0)
  sens <- cbind(0, param_matrix(conf, STAGE_CONF_NAMES, N), 0)
  spec <- rep_len(conf$Spec_Conf, N)
  cp <- rep_len(conf$Conf_p, N)
  Dx <- recalls <- rec <- matrix(0, N, 7)
  scans <- conf_tests <- false_dx <- numeric(N)
  missed <- matrix(0, N, 5)
  dbg <- dhcc <- matrix(0, N, 7)
  for (i in 1:t) {
    if (!is.null(mort)) {
      # Ref: D'Amico 2006; Cheng 2018; plan NH-v1 S3: deaths first (mort_params)
      for (k in seq_len(m)) {
        d <- mort_step(slots[[k]], mort)
        slots[[k]] <- d$vec
        Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
      if (delay == 1) {
        d <- mort_step(rec, mort)
        rec <- d$vec
        Dx[, 7] <- Dx[, 7] + rowSums(d$hcc)
        dbg <- dbg + d$bg
        dhcc <- dhcc + d$hcc
      }
    }
    for (k in seq_len(m)) {
      vec <- progress_step(slots[[k]], p, stay)
      sym <- vec * sym_prob
      Dx <- Dx + sym
      slots[[k]] <- vec - sym
    }
    back <- matrix(0, N, 7)
    if (delay == 1) {
      rec <- progress_step(rec, p, stay)
      sym <- rec * sym_prob
      Dx <- Dx + sym
      rec <- rec - sym
      # Conf_p of Recall is tested; the rest waits (geometric time in Recall)
      tested <- rec * cp
      rec <- rec - tested
      w <- conf_workup(tested, sens, spec)
      Dx <- Dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + rowSums(tested)
      back <- w$back
    }
    due <- slots[[m]]
    att <- due * qv
    scans <- scans + rowSums(att)
    pos <- att * pos_prob
    recalls <- recalls + pos
    if (delay == 0) {
      w <- conf_workup(pos, sens, spec)
      Dx <- Dx + w$dx
      false_dx <- false_dx + w$false
      missed <- missed + w$missed
      conf_tests <- conf_tests + rowSums(pos)
      back <- back + (att - pos + w$back)
    } else {
      rec <- rec + pos
      back <- back + (att - pos)
    }
    new <- replicate(m, matrix(0, N, 7), simplify = FALSE)
    new[[1]] <- back
    for (k in seq_len(m - 1)) {
      new[[k + 1]] <- slots[[k]]
    }
    new[[m]] <- new[[m]] + (due - att)
    slots <- new
  }
  vec <- Reduce(`+`, slots)
  colnames(Dx) <- colnames(vec) <- stage_list
  res <- conf_result(
    list(dx = Dx, undiagnosed = vec, scans = scans),
    recalls,
    conf_tests,
    false_dx,
    missed,
    rec
  )
  mort_result(res, mort, dbg, dhcc)
}

#' One monthly step of the progression model on an N x 7 state matrix.
#'
#' Equivalent to `vec %*% transition_matrix(...)`, with terms added in the same
#' order (k = 1..7).
#'
#' Ref: Cumming 2024, Sec. 2.1 and Fig. 1 (arrows p_HCC, p_0, ..., p_D).
#'
#' @param vec   N x 7 undiagnosed people per state.
#' @param p     N x 6 progression probabilities out of states 1..6.
#' @param stay  `1 - p`.
#' @return N x 7 matrix after one month.
progress_step <- function(vec, p, stay) {
  new <- vec
  new[, 1] <- vec[, 1] * stay[, 1]
  for (j in 2:6) {
    new[, j] <- vec[, j - 1] * p[, j - 1] + vec[, j] * stay[, j]
  }
  new[, 7] <- vec[, 6] * p[, 6] + vec[, 7]
  new
}

#' Theoretical ultrasound detection for a cohort with a given attendance prob.
#'
#' Each month the cohort moves one step through the transition matrix, then
#' symptomatic detection removes `Sym_*` of each state, and every `m` months
#' attending people are screened with sensitivity `Sens_*`. Thin wrapper
#' around `screen_cohort_mat()` with N = 1.
#'
#' Ref: Cumming 2024, Fig. 1 (treatment layer: symptoms or incidental
#' diagnosis with probability Sym_X, else 6-monthly ultrasound that is
#' attended with probability p_Att and detects with probability Sens_X) and
#' Sec. 2.1 (p. 4, scheduled surveillance).
#'
#' @param Pr_Att  Probability of attending a scheduled ultrasound (0 = none,
#'                1 = complete adherence).
#' @param ...     Parameter overrides by name; unknown names are an error.
#' @param n       Cohort size.
#' @param t       Total follow-up in months.
#' @param m       Ultrasound interval in months.
#' @param params  Named parameter list (default `params_def`).
#' @return List with `dx` (people diagnosed per stage, length 7) and
#'   `undiagnosed` (people still undiagnosed in each state at month `t`,
#'   length 7); both named by `stage_list`, and `sum(dx) + sum(undiagnosed)`
#'   equals `n`.
screen_cohort <- function(Pr_Att, ..., n = 100, t = 120, m = 6, params = params_def) {
  params <- modify_params(params, list(...))
  res <- screen_cohort_mat(Pr_Att, params, n, t, m)
  list(
    dx = setNames(as.numeric(res$dx), stage_list),
    undiagnosed = setNames(as.numeric(res$undiagnosed), stage_list)
  )
}


# ----- Adherence-stratified detection model -----------------------------------

#' Class shares and monthly attendance probabilities for adherence = "due".
#'
#' Requires every element of ADH_PI_NAMES and ADH_ATT_NAMES in `params` (never
#' reads p_NA, p_CA or p_Att) and checks the shares sum to 1 (tolerance 1e-8).
#'
#' Ref: plan 2026-11-24 (paper 2); not in the publication.
#'
#' @param params  Named parameter list.
#' @return list(pi = shares Low, Med, High; q = attendance probabilities).
due_class_params <- function(params) {
  miss <- setdiff(c(ADH_PI_NAMES, ADH_ATT_NAMES), names(params))
  if (length(miss) > 0) {
    stop("adherence = \"due\" requires parameter(s): ", paste(miss, collapse = ", "))
  }
  pi <- lapply(params[ADH_PI_NAMES], identity)
  tot <- Reduce(`+`, pi)
  if (any(abs(tot - 1) > 1e-8)) {
    stop("Pi_Low + Pi_Med + Pi_High must equal 1 (tolerance 1e-8)")
  }
  list(pi = unname(pi), q = unname(params[ADH_ATT_NAMES]))
}

#' Vectorised adherence-stratified diagnoses: N parameter sets at once.
#'
#' Stacks the three adherence groups as 3N rows, runs the cohort engine once,
#' then adds the groups in the order non- + partial + complete.
#'
#' `adherence = "scheduled"` (default, the publication) uses
#' `screen_cohort_mat()` with attendance 0, `p_Att`, 1 per scheduled scan;
#' `Pi_*`, `Att_*` and `init` are ignored (and not required).
#' `adherence = "due"` (paper 2, not in the publication) uses
#' `screen_cohort_due_mat()`: the groups attend each month while due with
#' probability `Att_Low`, `Att_Med`, `Att_High`, with class shares `Pi_Low`,
#' `Pi_Med`, `Pi_High` (sum 1); `p_NA`, `p_CA`, `p_Att` are not read. All six
#' are required in `params` (error otherwise).
#'
#' Ref: Cumming 2024, Sec. 2.1 (p. 4: completely adherent, partially adherent
#' and non-adherent cohorts), Table 3 (p_NA, p_CA, p_Att); Supplement
#' Sec. 3.1 (Pr(partially adherent) = 1 - Pr(non-) - Pr(completely adherent)).
#' "due": plan 2026-11-24 / not in the publication.
#'
#' @param params     Named parameter list; each element has length 1 or N.
#' @param n          Cohort size (length 1 or N).
#' @param t          Follow-up months.
#' @param m          Ultrasound interval months.
#' @param adherence  "scheduled" or "due" (see above).
#' @param init       "due" or "gap"; only used when `adherence = "due"`, see
#'                   `screen_cohort_due_mat()`.
#' @param detail     If TRUE return a list instead of the matrix: `dx` plus the
#'                   confirmatory-step counts of the engine (`recalls`,
#'                   `fp_recalls`, `conf_tests`, `false_dx`, `missed_at_conf`,
#'                   `in_recall`, and `scans` when `adherence = "due"`), each
#'                   summed over the three groups in the order non- + partial +
#'                   complete. The confirmatory parameters are read from
#'                   `params` (defaults when absent).
#' @return N x 7 matrix (people diagnosed per stage), colnames `stage_list`
#'   (a list if `detail = TRUE`).
screen_by_adherence_mat <- function(
  params,
  n,
  t,
  m,
  adherence = c("scheduled", "due"),
  init = c("due", "gap"),
  detail = FALSE
) {
  adherence <- match.arg(adherence)
  init <- match.arg(init)
  due <- if (adherence == "due") due_class_params(params)
  N <- n_cohorts(params, n)
  if (adherence == "due") {
    n_grp <- c(
      n * rep_len(due$pi[[1]], N),
      n * rep_len(due$pi[[2]], N),
      n * rep_len(due$pi[[3]], N)
    )
  } else {
    p_NA <- rep_len(params$p_NA, N)
    p_CA <- rep_len(params$p_CA, N)
    # Ref: Supplement Sec. 3.1 (p. 11, partially adherent = 1 - p_NA - p_CA)
    n_grp <- c(n * p_NA, n * (1 - p_NA - p_CA), n * p_CA)
  }
  stacked <- lapply(params, function(x) rep(rep_len(x, N), 3))
  if (adherence == "due") {
    q <- c(rep_len(due$q[[1]], N), rep_len(due$q[[2]], N), rep_len(due$q[[3]], N))
    res <- screen_cohort_due_mat(q, stacked, n_grp, t, m, init)
  } else {
    # Ref: Cumming 2024, Sec. 2.1 (attendance 0, p_Att and 1 per cohort)
    att <- c(rep(0, N), rep_len(params$p_Att, N), rep(1, N))
    res <- screen_cohort_mat(att, stacked, n_grp, t, m)
  }
  rows <- split(seq_len(3 * N), rep(1:3, each = N))
  if (!detail) {
    return(sum_groups(res$dx, rows))
  }
  keep <- setdiff(names(res), "undiagnosed")
  lapply(res[keep], sum_groups, rows = rows)
}

#' Add the three adherence groups of a stacked engine output (non- + partial +
#' complete, in that order, left to right).
#'
#' Ref: none (helper for `screen_by_adherence_mat()`).
#'
#' @param x     N*3-row matrix or length-3N vector.
#' @param rows  List of the three row-index vectors.
#' @return N-row matrix or length-N vector.
sum_groups <- function(x, rows) {
  if (is.matrix(x)) {
    (x[rows[[1]], , drop = FALSE] + x[rows[[2]], , drop = FALSE]) +
      x[rows[[3]], , drop = FALSE]
  } else {
    (x[rows[[1]]] + x[rows[[2]]]) + x[rows[[3]]]
  }
}

#' Combine detection across three adherence groups (non-, partial, complete).
#'
#' Thin wrapper around `screen_by_adherence_mat()` with N = 1.
#'
#' Ref: Cumming 2024, Sec. 2.1 (p. 4: completely adherent, partially adherent
#' and non-adherent cohorts), Table 3 (p_NA, p_CA, p_Att); Supplement
#' Sec. 3.1 (Pr(partially adherent) = 1 - Pr(non-) - Pr(completely adherent)).
#'
#' @param ...     Parameter overrides by name (e.g. `p_NA`, `p_CA`, `p_Att`,
#'                `Sens_0`); unknown names are an error.
#' @param n       Cohort size.
#' @param t       Follow-up months.
#' @param m       Ultrasound interval months.
#' @param params  Named parameter list (default `params_def`).
#' @param adherence  "scheduled" (default) or "due"; see
#'                `screen_by_adherence_mat()`. "due" needs `Pi_*` and `Att_*`
#'                in `params` (or as overrides, which only work if `params`
#'                contains them).
#' @param init    "due" or "gap" (only for `adherence = "due"`).
#' @return Tibble with one column per `stage_list` state (people diagnosed).
screen_by_adherence <- function(
  ...,
  n = 100,
  t = 120,
  m = 6,
  params = params_def,
  adherence = c("scheduled", "due"),
  init = c("due", "gap")
) {
  adherence <- match.arg(adherence)
  init <- match.arg(init)
  params <- modify_params(params, list(...))
  dx <- screen_by_adherence_mat(params, n, t, m, adherence, init)
  as_tibble(dx, .name_repair = "minimal")
}


# ----- Life-years added by surveillance and treatment -------------------------

#' Vectorised life years added by the surveillance programme: N draws at once.
#'
#' Columns are accumulated left to right (as `sum()` does) so the result
#' matches the scalar calculation.
#'
#' Ref: Cumming 2024, Sec. 2.1 (p. 5: diagnoses per stage multiplied by the
#' additional life expectancy L_X) and Table 2 (L_0 .. L_D).
#'
#' @param params  Named parameter list; each element has length 1 or N.
#' @param n       Cohort size (length 1 or N).
#' @param t       Follow-up months.
#' @param m       Ultrasound interval months.
#' @param adherence  "scheduled" (default) or "due"; see
#'                `screen_by_adherence_mat()`.
#' @param init    "due" or "gap" (only for `adherence = "due"`).
#' @return Numeric vector of length N (life-years per cohort of n).
life_add_vec <- function(
  params,
  n,
  t,
  m,
  adherence = c("scheduled", "due"),
  init = c("due", "gap")
) {
  dx <- screen_by_adherence_mat(params, n, t, m, match.arg(adherence), match.arg(init))
  # Ref: Cumming 2024, Sec. 2.1 (p. 5), Table 2 (L_X)
  Lmat <- cbind(0, param_matrix(params, STAGE_L_NAMES, nrow(dx)), 0)
  s <- 0
  for (k in 1:7) {
    s <- s + dx[, k] * Lmat[, k]
  }
  unname(s)
}

#' Total life years added by the HCC surveillance programme.
#'
#' Sums the product of stage-specific diagnoses and stage-specific life-year
#' gains (L_*) across all adherence groups. Thin wrapper around
#' `life_add_vec()` with N = 1.
#'
#' Ref: Cumming 2024, Sec. 2.1 (p. 5: diagnoses per stage multiplied by the
#' additional life expectancy L_X) and Table 2 (L_0 .. L_D).
#'
#' @param ...     Parameter overrides by name (any of `names(params_def)`);
#'                unknown names are an error.
#' @param n       Cohort size.
#' @param t       Follow-up months.
#' @param m       Ultrasound interval months.
#' @param params  Named parameter list (default `params_def`).
#' @param adherence  "scheduled" (default) or "due"; see
#'                `screen_by_adherence_mat()`.
#' @param init    "due" or "gap" (only for `adherence = "due"`).
#' @return Scalar life-years gained per cohort of n.
life_add <- function(
  ...,
  n = 100,
  t = 120,
  m = 6,
  params = params_def,
  adherence = c("scheduled", "due"),
  init = c("due", "gap")
) {
  params <- modify_params(params, list(...))
  life_add_vec(params, n, t, m, match.arg(adherence), match.arg(init))
}


# ----- Sensitivity-analysis helpers -------------------------------------------

#' Build a one-row tibble of named parameter values for use with pmap.
#'
#' Ref: none (helper for the univariate sensitivity analysis, Sec. 2.3).
#'
#' @param Parameter  Parameter name (length 1).
#' @param value      Its value.
#' @param ...        Ignored (pmap passes the other columns of the table).
#' @return One-row tibble with one column, named `Parameter`.
dfs <- function(Parameter, value, ...) {
  tibble::as_tibble_row(setNames(value, Parameter))
}

#' Keep only the model-parameter columns of a draws tibble.
#'
#' Ref: none (code safeguard).
#'
#' Bootstrap tibbles carry scenario/result columns next to the parameter
#' columns; life_add() rejects unknown names (finding C2), so every
#' pmap(..., life_add) call selects the parameter columns explicitly.
#'
#' @param df  Tibble of parameter draws (one row per draw).
#' @return `df` restricted to columns named in `names(params_def)`.
draws <- function(df) select(df, any_of(names(params_def)))

#' Parameter draws ready for the model: the parameter columns of `df` with
#' `Sym_B = SYM_B_RATIO * Sym_A` set from each draw's Sym_A.
#'
#' Ref: Supplement Sec. 2.1.3, footnote 4 (8 x Sym_A = Sym_B).
#'
#' Sym_B is not estimated (Supplement Sec. 2.1.3, footnote 4), so every
#' bootstrap analysis, the scenarios and every sweep, must derive it from the
#' draw's Sym_A rather than keep the default Sym_B. This is the one place that
#' does it. If `df` has no Sym_A column, the default Sym_A is used.
#'
#' @param df  Tibble of parameter draws (one row per draw).
#' @return `draws(df)` with a `Sym_B` column (replacing any existing one).
prepare_draws <- function(df) {
  out <- draws(df)
  sym_a <- if ("Sym_A" %in% names(out)) out$Sym_A else params_def$Sym_A
  out$Sym_B <- SYM_B_RATIO * sym_a # Ref: Supplement Sec. 2.1.3, footnote 4
  out
}

#' Apply life_add across each row of a data-frame of parameter draws.
#'
#' Ref: none (applies `life_add()`, Sec. 2.1, to each bootstrap draw).
#'
#' @param df  Tibble of parameter draws (columns named as `params_def`).
#' @return Numeric vector of life-years, one per row.
years <- function(df) pmap_dbl(df, life_add)

#' Sum of absolute values.
#'
#' Ref: none (summary for the sensitivity plots, Fig. 2D).
#'
#' @param x  Numeric vector.
#' @return Scalar sum of `abs(x)`.
abssum <- function(x) sum(abs(x))

#' Build the parameter tibble used for univariate sensitivity tornado plots.
#'
#' Ref: Cumming 2024, Sec. 2.3 and Fig. 2D (one-at-a-time variation of the
#' modifiable parameters; +/-25% bounds when `csv` is Parameters_25.csv) and
#' Sec. 2.5 (low and high p_HCC).
#'
#' @param csv  Full path to a Parameters CSV, e.g. data/Parameters.csv.
#' @return Tibble with one row per parameter × bound combination plus computed
#'   life-year columns.
life_tibble <- function(csv) {
  lower <- load_params(csv, "LOWER")
  upper <- load_params(csv, "UPPER")
  param_tidy <- tibble(
    Parameter = names(lower), # parameters by name, in CSV order
    LOWER = unlist(lower, use.names = FALSE),
    UPPER = unlist(upper, use.names = FALSE)
  ) |>
    pivot_longer(-Parameter, names_to = "Bound")
  param_tidy |>
    mutate(
      dfs_new = pmap(param_tidy, dfs),
      Bound = as.factor(str_to_title(Bound)),
      Parameter = factor(
        Parameter,
        levels = str_sort(unique(Parameter), locale = "en")
      ),
      dfs_low = map(
        dfs_new,
        ~ if (names(.x) == "p_HCC") .x else tibble(.x, p_HCC = lower$p_HCC)
      ),
      dfs_high = map(
        dfs_new,
        ~ if (names(.x) == "p_HCC") .x else tibble(.x, p_HCC = upper$p_HCC)
      ),
      years_mid = map_dbl(dfs_new, years),
      years_low = map_dbl(dfs_low, years),
      years_high = map_dbl(dfs_high, years),
      # Ref: Cumming 2024, Sec. 2.3 (change in life years vs the point
      # estimate), Sec. 2.5 (p_HCC low / high)
      years_mid_comp = years_mid - life_add(),
      years_low_comp = years_low - life_add(p_HCC = lower$p_HCC),
      years_high_comp = years_high - life_add(p_HCC = upper$p_HCC)
    )
}
