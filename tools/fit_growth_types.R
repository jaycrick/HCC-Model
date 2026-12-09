#!/usr/bin/env Rscript
# Growth-type fits: runs every fit that growth_variants() needs, computes the
# model's length-bias exponent kappa_model from the base lognormal fit, and
# writes papers/stochastic/data/growth_types_fit.csv (one row per variant).
#
# Usage (from the project root):
#   Rscript tools/fit_growth_types.R [--out <path>] [--recompute-kappa]
#
# Fits: base (hcv_majority & include rows), no_rich (without the primary Rich
# row), counts_only (no median term), gamma (gamma on the growth rate), hbv
# (all included rows with hepatitis B known, share as covariate), western
# (Western rows of the base set), rich_viral (base set with the primary Rich row
# replaced by its viral subset), validation (base set without the Rich rows).
# Every variant row uses the base kappa except those that fix kappa (kappa 0
# and 1, validation); the gamma row uses it too.
#
# The base kappa is a stored value: the `kappa` of the base row of
# growth_types_fit.csv. kappa_model depends on the natural-history parameters
# p_0..p_D, and those are fitted given the growth types, which depend on kappa;
# so kappa is iterated to a fixed point by tools/fit_kappa_fixed_point.R, not
# here. This script keeps the stored kappa
# when the CSV exists and takes kappa_model only when there is no CSV or when
# --recompute-kappa is given. It always computes kappa_model with the current
# p2_base_params() and prints it beside the stored value; a test checks that the
# two are within 0.02.
#
# Deterministic (no RNG); numbers are written at full round-trip precision.
# Also prints the fit checks: share of TVDT above 365 days against Rich, the
# validation comparison, and the two-quantile fits to Rich's aetiology subsets.
#
# Ref: Nathani 2021; Rich 2020; R/tvdt_fit.R; R/growth_types.R.

# Sourced with local = TRUE so that a caller using sys.source() keeps its own
# globals (the test suite loads another paper's parameters).
options(hcc.paper = "stochastic")
suppressPackageStartupMessages({
  library(hypogeom)
  library(DescTools)
})
source(here::here("R", "setup.R"), local = TRUE)
source(here::here("R", "model_core.R"), local = TRUE)
source(here::here("R", "bootstrap.R"), local = TRUE)
source(here::here("R", "tvdt_fit.R"), local = TRUE)
source(here::here("R", "growth_types.R"), local = TRUE)
source(here::here("R", "calibration_p2.R"), local = TRUE)

GROWTH_FIT_CSV <- here::here("papers", "stochastic", "data", "growth_types_fit.csv")

#' Run every growth-type fit and build the variants table.
#'
#' Returns the fits, the kappa_model result (always computed from the current
#' `p2_base_params()`) and the variants table. The table uses `kappa` as the
#' base kappa; when `kappa` is NULL it uses kappa_model. The CSV is not written
#' here.
#'
#' Ref: Nathani 2021; Rich 2020 (data); R/growth_types.R (growth_variants).
run_growth_fits <- function(studies = tvdt_studies(), kappa = NULL) {
  subsets <- c("rich_2020_primary_viral", "rich_2020_primary_nonviral")
  has_cut <- studies[!is.na(studies$cut1) & !studies$id %in% subsets, ]
  base_set <- has_cut[has_cut$hcv_majority & has_cut$include, ]
  included <- has_cut[has_cut$include, ]
  rich_rows <- c("rich_2020_primary", "rich_2020_ucsf", "rich_2020_birmingham")
  fits <- list(
    base = fit_tvdt(base_set),
    no_rich = fit_tvdt(base_set[base_set$id != "rich_2020_primary", ]),
    counts_only = fit_tvdt(base_set, use_median = FALSE),
    gamma = fit_tvdt(base_set, family = "gamma"),
    hbv = fit_tvdt(included[!is.na(included$hbv), ], covariate = "hbv"),
    western = fit_tvdt(base_set[base_set$western, ]),
    rich_viral = fit_tvdt(rbind(
      base_set[base_set$id != "rich_2020_primary", ],
      studies[studies$id == "rich_2020_primary_viral", ]
    )),
    validation = fit_tvdt(base_set[!base_set$id %in% rich_rows, ])
  )
  kap <- growth_kappa_model(fits$base$est[[1]], fits$base$est[[3]])
  if (is.null(kappa)) {
    kappa <- kap$kappa
  }
  list(fits = fits, kappa_model = kap, variants = growth_variants(fits, kappa))
}

#' Write the variants table with full numeric precision.
#'
#' Ref: R/setup.R (round_trip_string).
write_growth_csv <- function(variants, path = GROWTH_FIT_CSV) {
  out <- variants
  num <- vapply(out, is.numeric, logical(1))
  out[num] <- lapply(out[num], function(col) {
    vapply(col, round_trip_string, character(1))
  })
  utils::write.csv(out, path, row.names = FALSE, quote = which(!num))
}

# Exact two-quantile lognormal: median m and share above `cut` (months).
two_quantile_lognormal <- function(med, share_above, cut) {
  sigma <- (log(cut) - log(med)) / stats::qnorm(1 - share_above)
  c(median = med, sigma = sigma)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  i <- match("--out", args)
  out_path <- if (is.na(i)) GROWTH_FIT_CSV else args[[i + 1]]
  stored <- if (file.exists(GROWTH_FIT_CSV) && !"--recompute-kappa" %in% args) {
    tab <- utils::read.csv(GROWTH_FIT_CSV)
    tab$kappa[tab$variant == "base"]
  }
  t0 <- Sys.time()
  res <- run_growth_fits(kappa = stored)
  write_growth_csv(res$variants, out_path)

  cat("\nConvergence by fit (start codes; NLL spread; min Hessian eigenvalue)\n")
  for (nm in names(res$fits)) {
    f <- res$fits[[nm]]
    cat(sprintf(
      "  %-12s codes %s  nll %.6f  spread %.2e  min eig %.3g\n",
      nm,
      paste(f$starts$convergence, collapse = ""),
      f$nll,
      diff(range(f$starts$nll)),
      min(f$hessian_eigen)
    ))
  }
  k <- res$kappa_model
  cat(sprintf(
    "\nkappa_model (recomputed) %.6f (KL %.3e); base kappa used %.6f (%s)\n",
    k$kappa,
    k$objective,
    res$variants$kappa[1],
    if (is.null(stored)) "recomputed" else "stored"
  ))
  print(signif(rbind(observed = k$observed, onset = k$onset, detected = k$detected), 4))
  v <- res$variants
  print(v, digits = 4)

  # Share with TVDT above 365 days for the shifted observed distribution.
  cut365 <- 365 / TVDT_DAYS_PER_MONTH
  b <- res$fits$base
  share_gt <- function(loc, sd, shift = 1) {
    1 - stats::pnorm((log(cut365) - loc - log(shift)) / sd)
  }
  cat(sprintf(
    paste0(
      "\nBase fit, observed, shift %.4f: P(TVDT > 365 d) = %.4f ",
      "(Rich non-viral 0.509; Table 1 counts 0.500)\n"
    ),
    GROWTH_SHIFT,
    share_gt(b$est[[1]], b$est[[3]], GROWTH_SHIFT)
  ))

  # Validation: prediction of the fit without the Rich rows.
  f <- res$fits$validation
  M <- f$est[[1]]
  tau <- f$est[[2]]
  sg <- f$est[[3]]
  se_m <- sqrt(solve(f$hessian)[1, 1])
  sd_new <- sqrt(tau^2 + se_m^2)
  cat(sprintf(
    "\nValidation fit: M %.4f (median %.3f months), tau %.3f, sigma %.3f, se(M) %.3f\n",
    M,
    exp(M),
    tau,
    sg,
    se_m
  ))
  cat(sprintf(
    "  new-study median 95%% interval (tau and se(M)): %.3f to %.3f months\n",
    exp(M - 1.96 * sd_new),
    exp(M + 1.96 * sd_new)
  ))
  cat(sprintf(
    paste0(
      "  P(TVDT > 365 d) at pooled location %.4f; marginal over a new study ",
      "%.4f; at interval ends %.4f to %.4f (Rich viral 0.321 / 0.339)\n"
    ),
    share_gt(M, sg),
    share_gt(M, sqrt(sg^2 + tau^2)),
    share_gt(M - 1.96 * sd_new, sg),
    share_gt(M + 1.96 * sd_new, sg)
  ))
  cuts <- c(90 / TVDT_DAYS_PER_MONTH, cut365)
  pred <- function(sd) diff(c(0, stats::pnorm((log(cuts) - M) / sd), 1))
  cat("  band shares (<90 d, 90-365 d, >365 d) at pooled location / marginal:\n")
  print(round(rbind(location = pred(sg), marginal = pred(sqrt(sg^2 + tau^2))), 4))
  cat(
    "  observed: UCSF 38/69/12 =",
    round(c(38, 69, 12) / 119, 4),
    "; Birmingham 11/27/19 =",
    round(c(11, 27, 19) / 57, 4),
    "\n"
  )

  # Rich aetiology subsets: exact two-quantile lognormals (median and share
  # above 365 days); sigma is NA where the two inputs are inconsistent for a
  # lognormal (median and share on opposite sides of the cut-off).
  d <- tvdt_studies()
  cut_m <- cut365
  tq <- function(med, share) {
    s <- two_quantile_lognormal(med, share, cut_m)
    if (!is.finite(s[["sigma"]]) || s[["sigma"]] <= 0) {
      s[["sigma"]] <- NA_real_
    }
    s
  }
  sub <- function(id) {
    r <- d[d$id == id, ]
    list(med = r$median, counts = r$n3 / (r$n1 + r$n2 + r$n3))
  }
  sv <- sub("rich_2020_primary_viral")
  sn <- sub("rich_2020_primary_nonviral")
  cat("\nRich subsets, two-quantile lognormal (median, share above 365 d)\n")
  for (z in list(
    list("viral, Table 1 counts", sv$med, sv$counts),
    list("viral, abstract", sv$med, 0.321),
    list("non-viral, Table 1 counts", sn$med, sn$counts),
    list("non-viral, abstract", sn$med, 0.509)
  )) {
    q <- tq(z[[2]], z[[3]])
    cat(sprintf(
      "  %-26s median %.2f share %.3f sigma %s\n",
      z[[1]],
      z[[2]],
      z[[3]],
      if (is.na(q[["sigma"]])) "NA" else sprintf("%.3f", q[["sigma"]])
    ))
  }
  cat(sprintf(
    "  median ratio non-viral / viral %.4f; shift %.4f\n",
    sn$med / sv$med,
    GROWTH_SHIFT
  ))
  cat(sprintf("Elapsed %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
