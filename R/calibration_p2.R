# Paper-2 likelihood (file R/calibration_p2.R)
# Mixture versions of the paper-1 likelihood terms (growth types), a
# stage-at-diagnosis multinomial term, and a Nathani sojourn penalty.
# Requires: R/setup.R, R/model_core.R, R/bootstrap.R, hypogeom, DescTools.
# Ref: plan NH-v1 S6 and findings F1, F4, F5, F11, F15 (not in the publication);
# paper-1 terms: Cumming 2024, Supplement Sec. 2.1 (R/bootstrap.R).

# ----- Constants --------------------------------------------------------------

# The 11 free parameters of the paper-2 fit (probability scale). Fixed: Sens_C,
# Sens_D, Sym_0 = 0, Sym_D = 1, the growth types, Mu_*, Conf_p.
P2_PAR_NAMES <- c(
  STAGE_P_NAMES,
  "Sens_0",
  "Sens_A",
  "Sens_B",
  "Sym_A",
  "Sym_B",
  "Sym_C"
)

# Months simulated for the stage-mix term (everyone is diagnosed or dead long
# before this at the fitted rates).
P2_HORIZON <- 600
# Share of a non-surveillance group that follows the programme regime.
# uncertain: sensitivity range 0 to 0.4 (papers/stochastic/data/README.md).
P2_MIXED_S <- 0.2
# AFP gain: Sens_X,AFP = 1 - (1 - Sens_X)(1 - a), a = 1 - 0.37/0.53, which maps
# the pooled early-stage US sensitivity 0.47 to the US + AFP value 0.63.
# Ref: Tzartzeva 2018 (TZA18-sensEarly, TZA18-sensUSAFP); plan Amendment 4.
# inferred: a is our own derivation (README); a = 0 is the sensitivity bound.
P2_AFP_A <- 1 - 0.37 / 0.53
# Background (non-HCC) death per month for the paper-2 base.
# Ref: D'Amico 2006; Cheng 2018 (plan S3).
P2_MU_BG <- 0.00168
# Nathani 2021 stage-0 sojourn penalty: lognormal on the mixture-mean stage-0
# sojourn, centre 16.2 months (USA/Europe, NAT21-sojourn0West), log-scale SD
# 0.35. uncertain: the SD is a judgement (plan S6).
P2_NATHANI_CENTRE <- 16.2
P2_NATHANI_SD <- 0.35

# Seed of the paper-2 parametric bootstrap (tools/fit_p2_natural_history.R),
# with the RNG kind RESAMPLE_RNG_KIND.
P2_NH_SEED <- 20261202L

# ----- Base parameters ---------------------------------------------------------

# growth_types() from the paper-2 script, sourced silently (it prints only when
# run directly, `sys.nframe() == 0`).
p2_growth_types <- function(...) {
  env <- new.env(parent = globalenv())
  source(
    here::here("papers", "stochastic", "analysis", "02_growth_types.R"),
    local = env
  )
  env$growth_types(...)
}

#' Base parameter list of the paper-2 fit.
#'
#' Paper 2's Parameters.csv (loaded as `load_params()` does), growth types from
#' `growth_types()` defaults (Pi 0.3495 / 0.2742 / 0.3763, Theta 3 / 0.5),
#' `Mu_bg = 0.00168`, `Mu_0..Mu_C = 0`, `Conf_p = 1`. `Pi_Int` is the Pi_Int
#' share (named `Pi_Int` in `TYPE_PI_NAMES`).
#'
#' Ref: plan NH-v1 S6; Amendment 1 (growth-type base).
#'
#' @return Named list.
p2_base_params <- function() {
  base <- load_params(here::here("papers", "stochastic", "data", "Parameters.csv"))
  gt <- p2_growth_types()
  base[names(gt)] <- as.list(gt)
  base$Mu_bg <- P2_MU_BG
  base[MORT_HCC_NAMES] <- as.list(rep(0, length(MORT_HCC_NAMES)))
  base$Conf_p <- 1
  base
}

# ----- Mixture of hypogeometrics ------------------------------------------------

#' Density of a mixture of hypogeometric distributions.
#'
#' Weighted sum of `hypogeom::dhypogeom()` over types (the log is applied after
#' summing, by log-sum-exp). With one type and `w = 1` it returns exactly
#' `dhypogeom(x, probs_list[[1]], log = log)`. `x` must be a scalar (as
#' `dhypogeom()` itself requires).
#'
#' Ref: plan NH-v1 S6 and Sec. 1d (not in the publication).
#'
#' @param x          Scalar count.
#' @param probs_list List of probability vectors, one per type.
#' @param w          Type weights (sum 1).
#' @param log        Return the log density?
#' @return Scalar density.
dmixhypogeom <- function(x, probs_list, w, log = FALSE) {
  ld <- vapply(
    probs_list,
    function(pr) hypogeom::dhypogeom(x, pr, log = TRUE),
    numeric(1)
  ) +
    base::log(w)
  mx <- max(ld)
  out <- if (is.infinite(mx)) -Inf else mx + base::log(sum(exp(ld - mx)))
  if (log) out else exp(out)
}

#' Distribution function of a mixture of hypogeometric distributions.
#'
#' Weighted sum of `hypogeom::phypogeom()` over types.
#'
#' Ref: plan NH-v1 S6 and Sec. 1d (not in the publication).
#'
#' @inheritParams dmixhypogeom
#' @return Scalar probability P(X <= x).
pmixhypogeom <- function(x, probs_list, w) {
  sum(w * vapply(probs_list, function(pr) hypogeom::phypogeom(x, pr), numeric(1)))
}

#' Exact discrete pmf of the j-th largest of `mlen` mixture-hypogeometric draws.
#'
#' `pbeta(F(x), k, n - k + 1) - pbeta(F(x - 1), k, n - k + 1)` with
#' `k = mlen + 1 - j` (the k-th smallest; `dOrder(largest = TRUE)` convention).
#'
#' Ref: plan NH-v1 F15 (not in the publication).
#'
#' @inheritParams dmixhypogeom
#' @param mlen,j  Sample size and rank (as `calibration_data$stage`).
#' @return Scalar pmf (or its log).
p2_exact_median_pmf <- function(x, probs_list, w, mlen, j, log = FALSE) {
  ks <- mlen + 1 - j
  f_hi <- pmixhypogeom(x, probs_list, w)
  f_lo <- pmixhypogeom(x - 1, probs_list, w)
  d <- pbeta(f_hi, ks, mlen - ks + 1) - pbeta(f_lo, ks, mlen - ks + 1)
  if (log) base::log(d) else d
}

#' Order-statistic log-likelihood of the observed stage medians, mixture form.
#'
#' Mirrors `loglik_medians()` (loop over stages 5:1, shift `meds[k] - (6 - k)`,
#' `mlen` and `j` from `calibration_data$stage`) with the type-mixture density
#' and distribution. `median_lik = "dOrder"` uses `DescTools::dOrder()`, the
#' continuous order-statistic density applied to the discrete hypogeometric (the
#' paper-1 form, F15). `median_lik = "exact"` uses the exact discrete pmf of the
#' same order statistic (the j-th largest, as `dOrder(largest = TRUE)`), i.e.
#' `pbeta(F(x), k, n - k + 1) - pbeta(F(x - 1), k, n - k + 1)` with
#' `k = mlen + 1 - j` (the k-th smallest).
#'
#' Weights for the Giannini medians are the incidence shares Pi.
#' inferred: diagnosed untreated patients are not length-unbiased, so Pi is an
#' approximation.
#'
#' Ref: Supplement Sec. 2.1.2-2.1.3; plan NH-v1 S6, F5, F15.
#'
#' @param par_types  List (one per type) of the five stage probabilities p_0..p_D.
#' @param w          Type weights.
#' @param meds       Observed median months per stage (0, A, B, C, D).
#' @param median_lik "dOrder" (paper 1) or "exact".
#' @return Scalar log-likelihood.
loglik_medians_p2 <- function(par_types, w, meds, median_lik = c("dOrder", "exact")) {
  median_lik <- match.arg(median_lik)
  cal <- calibration_data$stage
  ll <- 0
  for (k in 5:1) {
    probs_k <- lapply(par_types, function(p) p[k:5])
    x <- meds[k] - (6 - k)
    ll <- ll +
      if (median_lik == "dOrder") {
        DescTools::dOrder(
          x,
          densfun = function(x, ..., log) dmixhypogeom(x, probs_k, w, log = log),
          distnfun = function(x, ...) pmixhypogeom(x, probs_k, w),
          mlen = cal$mlen[k],
          j = cal$j[k],
          log = TRUE
        )
      } else {
        p2_exact_median_pmf(x, probs_k, w, cal$mlen[k], cal$j[k], log = TRUE)
      }
  }
  ll
}

# ----- Stage-at-diagnosis term --------------------------------------------------

# Cached stage_mix_targets.csv (paper 2). Ref: papers/stochastic/data/README.md.
p2_cache <- new.env(parent = emptyenv())

p2_targets <- function() {
  if (is.null(p2_cache$targets)) {
    p2_cache$targets <- read.csv(
      here::here("papers", "stochastic", "data", "stage_mix_targets.csv"),
      stringsAsFactors = FALSE
    )
  }
  p2_cache$targets
}

# Stage letters (of "0", "A".."D") in a stage_set category label, e.g. "0AB",
# "CD", "0A", "B"; "rest" is B, C, D (the 0A/rest sets).
p2_label_stages <- function(label) {
  if (label == "rest") c("B", "C", "D") else strsplit(label, "")[[1]]
}

# Parameter list for the five engine rows of the stage mix (none, consistent6
# US, consistent6 US + AFP, programme Med, programme High).
p2_engine_params <- function(par, base) {
  params <- base
  params[P2_PAR_NAMES] <- as.list(par[P2_PAR_NAMES])
  params <- lapply(params, rep_len, 5)
  sens <- unlist(base[STAGE_SENS_NAMES])
  sens[c("Sens_0", "Sens_A", "Sens_B")] <- par[c("Sens_0", "Sens_A", "Sens_B")]
  afp <- 1 - (1 - sens) * (1 - P2_AFP_A)
  for (i in seq_along(STAGE_SENS_NAMES)) {
    nm <- STAGE_SENS_NAMES[i]
    params[[nm]] <- c(rep(sens[[nm]], 2), afp[[nm]], rep(sens[[nm]], 2))
  }
  params
}

#' Predicted stage-at-diagnosis proportions per target group.
#'
#' One call of `screen_cohort_due_mat()` (due engine, m = 6, `P2_HORIZON`
#' months, n = 1, init "due") with five parameter rows: none (q = 0), consistent
#' 6-monthly US (q = 1), consistent US + AFP, and the programme classes
#' (q = Att_Med, Att_High). Growth types and mortality apply through the
#' parameters. Diagnosed stages are the dx columns BCLC 0..D (the Mortality
#' column, undiagnosed HCC deaths, and Cirrhosis are excluded; `false_dx` is
#' separate). Regimes: none = row 1; consistent6 = row 2 (US) or 3 (US_AFP);
#' programme = (Pi_Med dx_4 + Pi_High dx_5) / (Pi_Med + Pi_High); mixedNS =
#' s programme + (1 - s) none. Counts are combined, then normalised, then
#' collapsed to each group's `stage_set`.
#'
#' Ref: plan NH-v1 S5-S6, F1; papers/stochastic/data/README.md (regimes).
#' uncertain: the external programmes' adherence is unknown (README).
#'
#' @param par   Named vector over `P2_PAR_NAMES`.
#' @param base  Base parameter list, `p2_base_params()`.
#' @param s     Programme share of the mixedNS regime.
#' @return Data frame, one row per target row (fit and validate): the CSV
#'   columns dataset, group, stage_set, stage, count, n, regime, modality, use,
#'   weight, plus `pred` (predicted proportion) and `obs` (count / n).
p2_stage_mix_pred <- function(par, base = p2_base_params(), s = P2_MIXED_S) {
  par <- par[P2_PAR_NAMES]
  params <- p2_engine_params(par, base)
  q <- c(0, 1, 1, base$Att_Med, base$Att_High)
  res <- screen_cohort_due_mat(q, params, n = 1, t = P2_HORIZON, m = 6, init = "due")
  dx <- res$dx[, 2:6, drop = FALSE]
  colnames(dx) <- STAGE_IDS
  prog <- (base$Pi_Med * dx[4, ] + base$Pi_High * dx[5, ]) /
    (base$Pi_Med + base$Pi_High)
  none <- dx[1, ]
  regimes <- list(
    none = list(US = none, US_AFP = none),
    consistent6 = list(US = dx[2, ], US_AFP = dx[3, ]),
    programme = list(US = prog, US_AFP = prog),
    mixedNS = list(US = s * prog + (1 - s) * none, US_AFP = s * prog + (1 - s) * none)
  )
  tg <- p2_targets()
  tg$pred <- NA_real_
  for (i in seq_len(nrow(tg))) {
    cnt <- regimes[[tg$regime[i]]][[tg$modality[i]]]
    tg$pred[i] <- sum(cnt[p2_label_stages(tg$stage[i])]) / sum(cnt)
  }
  tg$obs <- tg$count / tg$n
  tg[c(
    "dataset",
    "group",
    "stage_set",
    "stage",
    "count",
    "n",
    "regime",
    "modality",
    "use",
    "weight",
    "pred",
    "obs"
  )]
}

# Weighted multinomial NLL over the fit rows of a p2_stage_mix_pred() frame.
# `counts` (optional) replaces the observed counts of the fit rows, in row order.
# `exclude` (optional) drops fit groups named "dataset|group" before anything else
# (so `counts` then refers to the remaining fit rows).
p2_stage_mix_nll <- function(pred, counts = NULL, exclude = NULL) {
  pred <- pred[pred$use == "fit", ]
  if (length(exclude) > 0) {
    pred <- pred[!paste(pred$dataset, pred$group, sep = "|") %in% exclude, ]
  }
  if (!is.null(counts)) {
    stopifnot(length(counts) == nrow(pred))
    pred$count <- counts
  }
  key <- paste(pred$dataset, pred$group)
  tot <- 0
  for (g in unique(key)) {
    r <- pred[key == g, ]
    tot <- tot + r$weight[1] * dmultinom(r$count, prob = r$pred, log = TRUE)
  }
  -tot
}

# ----- Total negative log-likelihood ---------------------------------------------

P2_TERMS <- c("medians", "khalili", "stage_mix", "nathani")

#' Negative log-likelihood of the paper-2 fit.
#'
#' Terms (each returned as a negative log-likelihood contribution in the
#' attribute "terms"):
#'   medians    mixture order-statistic medians (`loglik_medians_p2()`);
#'   khalili    Khalili's Dx_0 and Dx_A binomials with the Pi-weighted
#'              absorption probabilities `sum_k Pi_k end_state_probs(...)`;
#'   stage_mix  weighted multinomials of `p2_stage_mix_pred()` (fit rows). Hong
#'              NS is in this term, so the analytic pr_d_alpha is not used here;
#'   nathani    -dnorm(log S, log centre, 0.35, log = TRUE), S = sum_k Pi_k / p_0k,
#'              centre 16.2 months unless `nathani_centre` is given;
#'   hong_analytic  the paper-1 Hong binomial with Sym_B = SYM_B_RATIO * Sym_A
#'              (par Sym_B and Sym_C are ignored there), for the paper-1
#'              equivalence only.
#' `types = FALSE` uses a single type (no theta scaling, Pi_Int = 1), which with
#' terms medians, khalili and hong_analytic equals `neg_log_lik()` on the paper
#' stochastic data (Hong 52/156).
#'
#' Ref: Supplement Sec. 2.1.3; plan NH-v1 S6, F5, F15.
#'
#' @param par         Named vector over `P2_PAR_NAMES` (probability scale).
#' @param terms       Subset of `P2_TERMS` and "hong_analytic".
#' @param types       Use the growth-type mixture?
#' @param median_lik  "dOrder" or "exact" (`loglik_medians_p2()`).
#' @param base        Base parameter list.
#' @param s           Programme share of the mixedNS regime.
#' @param meds        NULL (observed medians) or five stage medians (bootstrap).
#' @param dx          NULL (observed `calibration_data$dx`) or a replacement
#'   named vector (Dx_0, Dx_A, Dx_sym_early, n_early, n_sym).
#' @param mix_counts  NULL (observed) or replacement counts for the fit rows of
#'   the stage-mix targets, in row order.
#' @param exclude     NULL, or "dataset|group" keys of stage-mix fit groups to drop.
#' @param nathani_centre  Centre (months) of the Nathani stage-0 sojourn term;
#'   the bootstrap replaces it with a draw (plan NH-v1 Amendment 7).
#' @return Scalar NLL, or NaN if any parameter is outside [0, 1]; attribute
#'   "terms" is a named vector of the term values.
nll_p2 <- function(
  par,
  terms = P2_TERMS,
  types = TRUE,
  median_lik = "dOrder",
  base = p2_base_params(),
  s = P2_MIXED_S,
  meds = NULL,
  dx = NULL,
  mix_counts = NULL,
  exclude = NULL,
  nathani_centre = P2_NATHANI_CENTRE
) {
  if (is.null(names(par))) {
    names(par) <- P2_PAR_NAMES
  }
  par <- par[P2_PAR_NAMES]
  if (any(par < 0 | par > 1)) {
    return(NaN)
  }
  if (!types) {
    base[TYPE_PI_NAMES] <- list(0, 1, 0)
    base[TYPE_THETA_NAMES] <- list(1, 1)
  }
  cal <- calibration_data_for("stochastic")
  if (!is.null(meds)) {
    cal$stage$med <- meds
  }
  if (!is.null(dx)) {
    cal$dx <- dx
  }
  pi_k <- unlist(base[TYPE_PI_NAMES])
  theta <- c(base$Theta_Fast, 1, base$Theta_Slow)
  keep <- pi_k > 0
  pi_k <- pi_k[keep]
  theta <- theta[keep]
  # per type p_0..p_D: scale_type_p() on p_0..p_C, p_D unscaled
  par_types <- lapply(theta, function(th) {
    unlist(scale_type_p(as.list(par[STAGE_P_NAMES]), th))
  })
  out <- setNames(rep(0, length(terms)), terms)
  if ("medians" %in% terms) {
    out["medians"] <- -loglik_medians_p2(par_types, pi_k, cal$stage$med, median_lik)
  }
  if ("khalili" %in% terms) {
    dx <- cal$dx
    absorb <- Reduce(
      `+`,
      Map(
        function(p, w) {
          w *
            end_state_probs(
              likelihood_matrix(p[[1]], p[[2]], par[["Sens_0"]], par[["Sens_A"]]),
              par[["Sens_0"]]
            )
        },
        par_types,
        pi_k
      )
    )
    out["khalili"] <- -(dbinom(dx[["Dx_0"]], dx[["n_early"]], absorb[1], log = TRUE) +
      dbinom(
        dx[["Dx_A"]],
        dx[["n_early"]] - dx[["Dx_0"]],
        absorb[2] / (1 - absorb[1]),
        log = TRUE
      ))
  }
  if ("hong_analytic" %in% terms) {
    sym_a <- par[["Sym_A"]]
    sym_b <- SYM_B_RATIO * sym_a
    pr_a <- sym_a / (1 - (1 - par[["p_A"]]) * (1 - sym_a))
    pr_b <- sym_b / (1 - (1 - par[["p_B"]]) * (1 - sym_b))
    out["hong_analytic"] <- -dbinom(
      cal$dx[["Dx_sym_early"]],
      cal$dx[["n_sym"]],
      pr_a + (1 - pr_a) * pr_b,
      log = TRUE
    )
  }
  if ("stage_mix" %in% terms) {
    b <- base
    out["stage_mix"] <- p2_stage_mix_nll(
      p2_stage_mix_pred(par, b, s),
      mix_counts,
      exclude
    )
  }
  if ("nathani" %in% terms) {
    sojourn <- sum(pi_k / vapply(par_types, function(p) p[[1]], numeric(1)))
    out["nathani"] <- -dnorm(
      log(sojourn),
      log(nathani_centre),
      P2_NATHANI_SD,
      log = TRUE
    )
  }
  structure(sum(out), terms = out)
}

# ----- Helpers for the fit and the bootstrap (tools/fit_p2_natural_history.R) ----

#' Per-type stage probabilities and weights of a paper-2 parameter vector.
#'
#' The same construction as inside `nll_p2()` (`scale_type_p()` on p_0..p_C, p_D
#' unscaled; types with Pi = 0 dropped).
#'
#' @param par   Named vector over `P2_PAR_NAMES`.
#' @param base  Base parameter list.
#' @return List: `types` (list of p_0..p_D vectors) and `w` (type weights Pi).
p2_par_types <- function(par, base = p2_base_params()) {
  pi_k <- unlist(base[TYPE_PI_NAMES])
  theta <- c(base$Theta_Fast, 1, base$Theta_Slow)
  keep <- pi_k > 0
  types <- lapply(theta[keep], function(th) {
    unlist(scale_type_p(as.list(par[STAGE_P_NAMES]), th))
  })
  list(types = types, w = pi_k[keep])
}

#' Pi-weighted Khalili absorption probabilities (Dx_0 and Dx_A cells).
#'
#' @inheritParams p2_par_types
#' @return Numeric vector of `end_state_probs()`, mixed over types.
p2_absorb <- function(par, base = p2_base_params()) {
  pt <- p2_par_types(par, base)
  Reduce(
    `+`,
    Map(
      function(p, w) {
        w *
          end_state_probs(
            likelihood_matrix(p[[1]], p[[2]], par[["Sens_0"]], par[["Sens_A"]]),
            par[["Sens_0"]]
          )
      },
      pt$types,
      pt$w
    )
  )
}

# ----- Ordered detection parameters (plan Amendment 5) ----------------------------

# Chains ordered by stage, highest last: Sens_0 <= ... <= Sens_D and
# Sym_A <= ... <= Sym_D. The p_X are not ordered.
P2_CHAINS <- list(
  c("Sens_0", "Sens_A", "Sens_B", "Sens_C", "Sens_D"),
  c("Sym_A", "Sym_B", "Sym_C", "Sym_D")
)
P2_UB <- 1 - 1e-6

#' Bounds of the unconstrained coordinates z of the free parameters.
#'
#' @param free  Names of the free parameters.
#' @return List with `lo` and `hi` (named numeric). p_X: z = qlogis(p / P2_UB)
#'   in [1e-3, 1 - 1e-6]; chain members (a ratio coordinate): [1e-6, 1 - 1e-6].
p2_z_bounds <- function(free) {
  lo <- ifelse(free %in% STAGE_P_NAMES, qlogis(1e-3 / P2_UB), qlogis(1e-6))
  list(lo = setNames(lo, free), hi = setNames(rep(qlogis(P2_UB), length(free)), free))
}

# Walk the chains top-down. For each free chain member give its upper neighbour
# value U (the member above, free or fixed; 1 above the top) and L, the value of
# the nearest fixed member below it (0 if none). `vals` holds values of all
# chain members, in the order of the chain.
p2_chain_info <- function(chain, free, vals) {
  n <- length(chain)
  is_free <- chain %in% free
  U <- c(vals[-1], 1)
  L <- vapply(
    seq_len(n),
    function(i) {
      below <- which(!is_free & seq_len(n) < i)
      if (length(below) == 0) 0 else vals[max(below)]
    },
    numeric(1)
  )
  list(is_free = is_free, U = U, L = L)
}

#' Free parameters from unconstrained coordinates.
#'
#' p_X: `P2_UB * plogis(z)`. A free member of a Sens or Sym chain lies between
#' the nearest fixed member below it (`L`, 0 if none) and the member above it
#' (`U`): `L + (U - L) * plogis(z)`, computed top-down from the fixed values,
#' so the chains stay ordered (a ratio chain when `L = 0`). z is clamped to the
#' bounds of `p2_z_bounds()` and chain values are floored at 1e-6.
#'
#' @param z      Named z over `free`.
#' @param free   Free parameter names.
#' @param fixed  Named vector of values of every non-free parameter of the chains
#'   (Sens_0..Sens_D, Sym_A..Sym_D).
#' @return Named vector of the free parameters on the natural scale.
p2_z_to_par <- function(z, free, fixed) {
  b <- p2_z_bounds(free)
  if (is.null(names(z))) {
    names(z) <- free
  }
  z <- pmin(pmax(z[free], b$lo), b$hi)
  out <- setNames(rep(NA_real_, length(free)), free)
  px <- free %in% STAGE_P_NAMES
  out[px] <- P2_UB * plogis(z[px])
  for (chain in P2_CHAINS) {
    vals <- setNames(rep(NA_real_, length(chain)), chain)
    vals[!chain %in% free] <- fixed[chain[!chain %in% free]]
    for (i in rev(seq_along(chain))) {
      if (chain[i] %in% free) {
        up <- if (i == length(chain)) 1 else vals[[i + 1]]
        below <- which(!chain %in% free & seq_along(chain) < i)
        lo <- if (length(below) == 0) 0 else vals[[max(below)]]
        vals[[i]] <- max(lo + (up - lo) * plogis(z[[chain[i]]]), 1e-6)
        out[[chain[i]]] <- vals[[i]]
      }
    }
  }
  out
}

#' Inverse of `p2_z_to_par()` (ratios clamped into [1e-6, 1 - 1e-6]).
#'
#' @param par  Named natural-scale values over `free`.
#' @inheritParams p2_z_to_par
#' @return Named z over `free`.
p2_par_to_z <- function(par, free, fixed) {
  par <- par[free]
  z <- setNames(rep(NA_real_, length(free)), free)
  px <- free %in% STAGE_P_NAMES
  z[px] <- qlogis(pmin(pmax(par[px] / P2_UB, 1e-6), P2_UB))
  for (chain in P2_CHAINS) {
    vals <- ifelse(chain %in% free, par[chain], fixed[chain])
    info <- p2_chain_info(chain, free, vals)
    for (i in which(info$is_free)) {
      r <- (vals[[i]] - info$L[[i]]) / (info$U[[i]] - info$L[[i]])
      z[[chain[i]]] <- qlogis(pmin(pmax(r, 1e-6), P2_UB))
    }
  }
  z
}

#' Feasible natural-scale interval of one free parameter, given the other free
#' parameters are free too: between the nearest fixed member below (or 0) and the
#' nearest fixed member above (or 1) of its chain; p_X: [1e-3, 1 - 1e-6].
#' Used to clip the profile grids.
#'
#' @param nm     Parameter name.
#' @inheritParams p2_z_to_par
#' @return c(lo, hi), strictly inside the interval by 1e-6.
p2_feasible <- function(nm, free, fixed) {
  if (nm %in% STAGE_P_NAMES) {
    return(c(1e-3, P2_UB))
  }
  chain <- P2_CHAINS[[which(vapply(P2_CHAINS, function(ch) nm %in% ch, logical(1)))]]
  i <- match(nm, chain)
  fx <- !chain %in% free
  below <- which(fx & seq_along(chain) < i)
  above <- which(fx & seq_along(chain) > i)
  lo <- if (length(below) == 0) 0 else fixed[[chain[max(below)]]]
  hi <- if (length(above) == 0) 1 else fixed[[chain[min(above)]]]
  c(lo + 1e-6, hi - 1e-6)
}
