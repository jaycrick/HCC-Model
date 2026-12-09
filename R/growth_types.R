# File R/growth_types.R
#
# Growth types (Fast, Int, Slow): incidence shares Pi_k and progression-rate
# multipliers Theta_k. Progression rates scale as p_X,k = 1 - (1 - p_X)^theta_k
# (theta_Int = 1); the type is fixed at onset.
#
# A fitted TVDT distribution (R/tvdt_fit.R; lognormal on TVDT, or gamma on the
# growth rate 1/TVDT) is mapped to the three types by cutting the distribution
# of tumour volume doubling time T (months) at 3 and 9 months:
#   Pi_k     = P(T in band k)
#   Theta_k  = (band-mean T of Int) / (band-mean T of k)
# The distribution is first moved from the observed (detected) distribution to
# the onset distribution of the target population by two operations:
#   kappa  observed density is proportional to onset density times T^kappa
#          (kappa = 0: observed = onset; kappa = 1: sampling proportional to
#          sojourn), so the onset density is the observed one times T^-kappa;
#   shift  multiplier on the location (median) of T for the target population.
# Lognormal: onset location mu_on = M + log(shift) - kappa sigma^2, sigma
# unchanged; shift and kappa commute. Gamma on R = 1/T: the onset density of R is
# Gamma(alpha + kappa, beta * shift) (beta is a rate of R, so multiplying it by
# shift multiplies the median T by shift); bands by numerical integration.
#
# growth_variants() builds the table of base and sensitivity rows from a set of
# fits. growth_types() returns the base row of growth_types_fit.csv, the five
# values used by the calibration.
#
# Deterministic (no RNG), base R only.

# ----- Mapping from a fitted TVDT distribution --------------------------------

GROWTH_CUTS <- c(3, 9) # months: Fast < 3, Int 3-9, Slow > 9
GROWTH_VALUE_NAMES <- c(
  "Pi_Fast",
  "Pi_Int",
  "Pi_Slow",
  "Theta_Fast",
  "Theta_Slow",
  "mT_Fast",
  "mT_Int",
  "mT_Slow",
  "sojourn_mult"
)

#' Growth types from a fitted TVDT distribution.
#'
#' `loc` and `scale` are the fitted location and spread: lognormal, loc = M
#' (log median TVDT) and scale = sigma; gamma on the growth rate, loc = B (log
#' rate parameter) and scale = the shape alpha. `kappa` and `shift` as in the
#' file header. Returns a named vector: Pi (3), Theta_Fast, Theta_Slow, the
#' band-mean TVDT mT (3) and the sojourn multiplier sum(Pi / Theta) =
#' E[T] / mT_Int. A band whose mean is infinite (gamma, alpha + kappa <= 1)
#' gives mT = Inf and Theta = 0.
#'
#' Ref: Nathani 2021 (band cut-offs); length-biased sampling of detected
#' tumours (Zelen and Feinleib 1969, Biometrika 56:601-613).
growth_types_from <- function(
  loc,
  scale,
  family = c("lognormal", "gamma"),
  kappa = 0,
  shift = 1,
  cuts = GROWTH_CUTS
) {
  family <- match.arg(family)
  lo <- c(0, cuts)
  hi <- c(cuts, Inf)
  if (family == "lognormal") {
    mu <- loc + log(shift) - kappa * scale^2
    cdf <- function(x) stats::pnorm((log(x) - mu) / scale)
    pi_k <- cdf(hi) - cdf(lo)
    # E[T; a < T < b] = exp(mu + sigma^2 / 2) [Phi(.) - Phi(.)] at mu + sigma^2
    shifted <- function(x) stats::pnorm((log(x) - mu - scale^2) / scale)
    mass <- exp(mu + scale^2 / 2) * (shifted(hi) - shifted(lo))
  } else {
    shape <- scale + kappa
    rate <- exp(loc) * shift
    pi_k <- stats::pgamma(1 / lo, shape, rate) - stats::pgamma(1 / hi, shape, rate)
    mass <- vapply(
      seq_along(lo),
      function(k) {
        if (shape <= 1 && k == length(lo)) {
          return(Inf)
        }
        # E[T; band] = integral of f_R(e^u) du over u = log r in the band
        # (r = 1/T; a = 0 gives r = Inf)
        stats::integrate(
          function(u) stats::dgamma(exp(u), shape, rate),
          lower = if (is.finite(hi[k])) -log(hi[k]) else -Inf,
          upper = if (lo[k] > 0) -log(lo[k]) else Inf,
          rel.tol = 1e-12,
          subdivisions = 1000L
        )$value
      },
      numeric(1)
    )
  }
  m_k <- mass / pi_k
  theta <- m_k[2] / m_k
  c(
    Pi_Fast = pi_k[[1]],
    Pi_Int = pi_k[[2]],
    Pi_Slow = pi_k[[3]],
    Theta_Fast = theta[[1]],
    Theta_Slow = theta[[3]],
    mT_Fast = m_k[[1]],
    mT_Int = m_k[[2]],
    mT_Slow = m_k[[3]],
    sojourn_mult = sum(mass) / m_k[[2]]
  )
}

# ----- Detection model and kappa_model -----------------------------------------

#' Type shares among ultrasound detections in BCLC 0 and A.
#'
#' Runs the deterministic scheduled engine on three cohorts, one per growth type
#' (p_0..p_C scaled with `scale_type_p()`, cohort sizes `Pi_k`, everyone starting
#' in Cirrhosis, attendance `Pr_Att`). The type parameters are removed from the
#' parameter list, so the engine does not mix types itself and `Pi`/`Theta` in
#' `params` play no part. The shares are the normalised row sums of the positive
#' ultrasounds in BCLC 0 and A (`recalls[, 2:3]`). With every Theta equal to 1
#' the cohorts coincide and the shares equal `Pi`.
#'
#' Ref: Cumming 2024, Fig. 1 (scheduled ultrasound); Nathani 2021.
#' inferred: study patients were under regular six-monthly ultrasound.
#' uncertain: the studies' surveillance regimes are not the model's.
#'
#' @param types   Named vector with `Pi_Fast`, `Pi_Int`, `Pi_Slow`,
#'   `Theta_Fast`, `Theta_Slow` (as returned by `growth_types_from()`).
#' @param params  Base parameter list, `p2_base_params()` by default.
#' @param t       Follow-up in months.
#' @param m       Ultrasound interval in months.
#' @param Pr_Att  Attendance probability.
#' @return Named vector of shares over `TYPE_IDS`.
growth_detected_shares <- function(
  types,
  params = p2_base_params(),
  t = P2_HORIZON,
  m = 6,
  Pr_Att = 1
) {
  params <- params[setdiff(names(params), TYPE_NAMES)]
  conf <- conf_params(params)
  rep3 <- function(v) rep(rep_len(v, 1), 3)
  stacked <- lapply(params, rep3)
  stacked <- scale_type_p(stacked, c(types[["Theta_Fast"]], 1, types[["Theta_Slow"]]))
  pi_k <- unname(types[TYPE_PI_NAMES])
  res <- screen_cohort_core_mat(
    rep(Pr_Att, 3),
    stacked,
    n = pi_k,
    t = t,
    m = m,
    conf = lapply(conf, rep3)
  )
  det <- rowSums(res$recalls[, 2:3, drop = FALSE])
  stats::setNames(det / sum(det), TYPE_IDS)
}

# Kullback-Leibler divergence KL(p || q) of discrete distributions.
growth_kl <- function(p, q) {
  sum(ifelse(p > 0, p * log(p / q), 0))
}

#' kappa_model: the length-bias exponent implied by the model's detection process.
#'
#' For a trial kappa the onset types are `growth_types_from(kappa, shift = 1)`;
#' `growth_detected_shares()` gives the type shares among ultrasound detections
#' in BCLC 0 and A. kappa_model minimises the Kullback-Leibler divergence from
#' the fitted observed shares (kappa = 0, shift = 1) to those detected shares
#' over [0, 1.5] with `optimize()`. The objective is also evaluated on a grid
#' of 31 points over [0, 1.5]. `params` carries the mortality, sensitivity,
#' symptom and progression parameters; its own `Pi`/`Theta` are overridden by
#' the trial types. In `p2_base_params()` the ones that matter are Mu_bg
#' (background death), Sym_X (symptomatic detection) and Sens_X (ultrasound
#' sensitivity), with HCC mortality 0 and Conf_p = 1.
#'
#' kappa_model depends on the natural-history parameters p_0..p_D in `params`,
#' and those are fitted given the growth types, which depend on kappa. The base
#' kappa is therefore a stored value (the base row of `growth_types_fit.csv`),
#' checked against this recomputation, not iterated to a fixed point.
#'
#' Ref: Zelen and Feinleib 1969, Biometrika 56:601-613 (length-biased
#' sampling); Cumming 2024, Fig. 1.
#' inferred: study patients were under regular six-monthly ultrasound.
#' uncertain: the studies' surveillance regimes are not the model's.
#'
#' @param loc,scale,family  Fit as in `growth_types_from()`.
#' @param params  Base parameter list.
#' @param ...     Passed to `growth_detected_shares()` (`t`, `m`, `Pr_Att`).
#' @return List: `kappa`, `objective` (value at the optimum), `grid` (data frame
#'   of kappa and KL), `observed` (shares at kappa 0), `onset` and `detected`
#'   (at kappa_model).
growth_kappa_model <- function(
  loc,
  scale,
  family = "lognormal",
  params = p2_base_params(),
  ...
) {
  observed <- growth_types_from(loc, scale, family, kappa = 0, shift = 1)
  p_obs <- observed[TYPE_PI_NAMES]
  detected_at <- function(kappa) {
    ty <- growth_types_from(loc, scale, family, kappa = kappa, shift = 1)
    growth_detected_shares(ty, params, ...)
  }
  obj <- function(kappa) growth_kl(unname(p_obs), unname(detected_at(kappa)))
  opt <- stats::optimize(obj, c(0, 1.5), tol = 1e-8)
  kg <- seq(0, 1.5, length.out = 31)
  grid <- data.frame(kappa = kg, kl = vapply(kg, obj, numeric(1)))
  list(
    kappa = opt$minimum,
    objective = opt$objective,
    grid = grid,
    observed = stats::setNames(unname(p_obs), TYPE_IDS),
    onset = stats::setNames(
      unname(growth_types_from(loc, scale, family, opt$minimum)[TYPE_PI_NAMES]),
      TYPE_IDS
    ),
    detected = detected_at(opt$minimum)
  )
}

# ----- Variants ---------------------------------------------------------------

# Median TVDT ratio, non-viral / viral aetiology, Rich 2020 T1 (small-tumour)
# subgroup. inferred: tumours enter the model at stage 0, so the T1 subgroup is
# the one that matches onset.
GROWTH_SHIFT <- 15.4 / 5.3
# The same ratio for the whole cohort (Rich 2020).
GROWTH_SHIFT_ALL <- 11.7 / 6.9

#' Shift implied by indolent shares at a fitted sigma.
#'
#' Share with TVDT > 365 days 50.9% (non-viral) against 32.1% (viral): the
#' location difference of a lognormal with spread `sigma` that reproduces both.
#'
#' Ref: Rich 2020 (abstract: shares above 12 months by aetiology).
growth_shift_from_shares <- function(sigma, p_nonviral = 0.509, p_viral = 0.321) {
  exp(sigma * (stats::qnorm(1 - p_viral) - stats::qnorm(1 - p_nonviral)))
}

# Variant rows: fit used, label of the study set, kappa rule, shift.
# `kappa` is "base" (the kappa given to growth_variants()) or a number.
growth_variant_spec <- function(sigma_base) {
  data.frame(
    variant = c(
      "base",
      "V1",
      "V2",
      "V3",
      "V4",
      "V5",
      "V6",
      "V7",
      "V8",
      "V9",
      "V10",
      "V11",
      "validation_no_rich"
    ),
    fit = c(
      "base",
      "base",
      "base",
      "base",
      "base",
      "base",
      "no_rich",
      "counts_only",
      "gamma",
      "hbv",
      "western",
      "rich_viral",
      "validation"
    ),
    kappa = c(
      "base",
      "0",
      "1",
      "base",
      "base",
      "base",
      "base",
      "base",
      "base",
      "base",
      "base",
      "base",
      "0"
    ),
    shift = c(
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      1,
      growth_shift_from_shares(sigma_base),
      GROWTH_SHIFT_ALL,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      GROWTH_SHIFT,
      1
    ),
    stringsAsFactors = FALSE
  )
}

GROWTH_FIT_NAMES <- c(
  "base",
  "no_rich",
  "counts_only",
  "gamma",
  "hbv",
  "western",
  "rich_viral",
  "validation"
)

#' Variants table: base, V1-V11 and the validation fit.
#'
#' `fits` is a named list of `fit_tvdt()` results: base (lognormal, base study
#' set), no_rich (base set without the primary Rich row), counts_only (base set,
#' `use_median = FALSE`), gamma (base set, gamma family), hbv (all included rows,
#' hepatitis B share as covariate; predicted at 0), western (Western rows of the
#' base set), rich_viral (base set with the primary Rich row replaced by its
#' viral subset) and validation (base set without the three Rich rows). `kappa`
#' is the base length-bias exponent. The validation row is the observed
#' distribution of that fit (kappa = 0, shift = 1) for comparison with Rich's
#' viral subgroup. Columns: variant, family, study_set, n_studies, n_tumours,
#' loc, tau, sigma, kappa, shift, Pi_*, Theta_*, sojourn_mult, nll (loc and sigma
#' are B and alpha for the gamma family).
#'
#' Ref: Nathani 2021; Rich 2020 (data and subgroup contrasts).
growth_variants <- function(fits, kappa) {
  miss <- setdiff(GROWTH_FIT_NAMES, names(fits))
  if (length(miss) > 0) {
    stop("growth_variants(): missing fits: ", paste(miss, collapse = ", "))
  }
  spec <- growth_variant_spec(fits$base$est[[3]])
  sets <- c(
    base = "hcv majority",
    no_rich = "without Rich primary",
    counts_only = "counts only",
    gamma = "gamma on growth rate",
    hbv = "all included, hbv covariate",
    western = "Western only",
    rich_viral = "Rich primary viral subset",
    validation = "without Rich rows"
  )
  rows <- lapply(seq_len(nrow(spec)), function(i) {
    f <- fits[[spec$fit[i]]]
    kap <- if (spec$kappa[i] == "base") kappa else as.numeric(spec$kappa[i])
    g <- growth_types_from(f$est[[1]], f$est[[3]], f$family, kap, spec$shift[i])
    data.frame(
      variant = spec$variant[i],
      family = f$family,
      study_set = sets[[spec$fit[i]]],
      n_studies = f$n_studies,
      n_tumours = f$n_tumours,
      loc = f$est[[1]],
      tau = f$est[[2]],
      sigma = f$est[[3]],
      kappa = kap,
      shift = spec$shift[i],
      t(g[c("Pi_Fast", "Pi_Int", "Pi_Slow", "Theta_Fast", "Theta_Slow")]),
      sojourn_mult = g[["sojourn_mult"]],
      nll = f$nll,
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

# ----- Values used by the calibration -----------------------------------------

GROWTH_FIT_CSV <- c("papers", "stochastic", "data", "growth_types_fit.csv")

#' Base growth types read from the variants file.
#'
#' The five values of the row `variant == "base"` of `growth_types_fit.csv`
#' (written by `tools/fit_growth_types.R`); no fit is run at call time.
#'
#' Ref: Nathani 2021; Rich 2020 (per-study TVDT data, `tvdt_studies.csv`).
#'
#' @param variant Row of the variants file.
#' @param path    Variants file; the repository's `growth_types_fit.csv` by
#'   default (a path lets the kappa fixed-point tool read a temporary file).
#' @return Named vector: Pi_Fast, Pi_Int, Pi_Slow, Theta_Fast, Theta_Slow.
growth_types_base <- function(
  variant = "base",
  path = do.call(here::here, as.list(GROWTH_FIT_CSV))
) {
  tab <- utils::read.csv(path)
  row <- tab[tab$variant == variant, , drop = FALSE]
  if (nrow(row) != 1) {
    stop("growth_types_base(): variant '", variant, "' not found exactly once")
  }
  unlist(row[c("Pi_Fast", "Pi_Int", "Pi_Slow", "Theta_Fast", "Theta_Slow")])
}

#' Base growth types.
#'
#' The five values of the base row of `growth_types_fit.csv`, as used by the
#' calibration (see `growth_types_base()`).
#'
#' Ref: Nathani 2021; Rich 2020 (per-study TVDT data).
#'
#' @param path Variants file, as in `growth_types_base()`.
#' @return Named vector: Pi_Fast, Pi_Int, Pi_Slow, Theta_Fast, Theta_Slow.
growth_types <- function(path = do.call(here::here, as.list(GROWTH_FIT_CSV))) {
  growth_types_base(path = path)
}
