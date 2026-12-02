# papers/stochastic/analysis/03_validate_natural_history.R
#
# Validation of the paper-2 natural-history fit (plan NH-v1 S8). One table with
# a pass/flag status per comparison:
#   1. stage mixes (validation groups, plus the fit groups, in-sample);
#   2. fitted Sym_X vs Worthington detection hazards (consistency check, NOT
#      independent: Worthington calibrated to Huang; unit inferred, F12);
#   3. per-person probability of at least one false-positive ultrasound vs
#      Cheng (8%) and Hui (18%);
#   4. stage-0 sojourn by growth type vs Nathani (16.2 months, F2);
#   5. F15 sensitivity: exact-median refit vs the MLE.
#
# Stage-mix rows: status is judged on a posterior-predictive band (pred_lo,
# pred_hi: observed counts simulated with the group n for every bootstrap draw);
# status_param keeps the parameter-band status. Each group also gets a Pearson
# chi-square predictive p row (flag if p < 0.05). Status rule for the rest:
# "pass" if the target lies inside the model's 95% band (2.5 and
# 97.5% quantiles over the bootstrap parameter draws of the S7 fit); else
# "flag". Items 1 to 4 use the MLE as the model value. Band = natural-history
# parameter uncertainty only: Spec_US, the growth types and the other fixed
# values are not resampled; the parameter band adds no observed-count error.
#
# Deterministic (the only RNG is the seeded predictive simulation).
# Run from the repo root:
#   Rscript papers/stochastic/analysis/03_validate_natural_history.R
# Writes output/validate_natural_history.csv (git-ignored) and prints the table.
# The helpers are pure base R; set options(hcc.skip_report = TRUE) before
# sourcing to load only the helpers.

# Seed of the posterior-predictive simulation (RESAMPLE_RNG_KIND).
NH_SIM_SEED <- 20261203L

# ----- Helpers ----------------------------------------------------------------

# 95% band (rows lo, hi) of each column of a draws matrix (draws in rows).
nh_band <- function(draws, probs = c(0.025, 0.975)) {
  draws <- as.matrix(draws)
  t(apply(draws, 2, quantile, probs = probs, names = FALSE, na.rm = TRUE))
}

# "pass" if lo <= target <= hi, else "flag" (NA band or target -> "flag").
nh_status <- function(target, lo, hi) {
  ok <- !is.na(target) & !is.na(lo) & !is.na(hi) & target >= lo & target <= hi
  ifelse(ok, "pass", "flag")
}

# Monthly probability from an annual hazard h: 1 - exp(-h / 12).
nh_monthly_prob <- function(h) 1 - exp(-h / 12)

# One row of the output table.
nh_row <- function(
  comparison,
  group,
  quantity,
  model,
  lo,
  hi,
  target,
  source,
  note = "",
  status = NULL,
  pred_lo = NA_real_,
  pred_hi = NA_real_
) {
  status_param <- if (is.na(lo)) NA_character_ else nh_status(target, lo, hi)
  if (is.null(status)) {
    status <- if (is.na(pred_lo)) {
      status_param
    } else {
      nh_status(target, pred_lo, pred_hi)
    }
  }
  data.frame(
    comparison = comparison,
    group = group,
    quantity = quantity,
    model = model,
    model_lo = lo,
    model_hi = hi,
    pred_lo = pred_lo,
    pred_hi = pred_hi,
    target = target,
    target_source = source,
    status = status,
    status_param = status_param,
    note = note,
    stringsAsFactors = FALSE
  )
}

# Mean stage-0 sojourn (months) per growth type and Pi-weighted mixture mean,
# for a matrix of p_0 values (draws in rows). Type rate: 1 - (1 - p_0)^theta.
nh_sojourn <- function(p0, theta, pi_k) {
  soj <- sapply(theta, function(th) 1 / (1 - (1 - p0)^th))
  soj <- matrix(soj, nrow = length(p0), dimnames = list(NULL, names(theta)))
  cbind(soj, Mixture = as.vector(soj %*% pi_k))
}

# Per-person probability of at least one false-positive ultrasound recall,
# for regimes none/consistent6/programme rows of the due engine.
# Spec_Conf = 0 makes every recalled Cirrhosis person leave the cohort as a
# false diagnosis (absorbing), so false_dx + still-in-recall Cirrhosis people
# is exactly P(at least one false-positive recall) by month `t`.
nh_fp_prob <- function(par, base, t) {
  params <- p2_engine_params(par, base)
  params$Spec_Conf <- rep(0, 5)
  q <- c(0, 1, 1, base$Att_Med, base$Att_High)
  res <- screen_cohort_due_mat(q, params, n = 1, t = t, m = 6, init = "due")
  fp <- res$false_dx + res$in_recall[, 1]
  c(
    consistent6 = fp[[2]],
    programme = (base$Pi_Med * fp[[4]] + base$Pi_High * fp[[5]]) /
      (base$Pi_Med + base$Pi_High)
  )
}

# Simulated observed counts for each bootstrap draw. `p` is a rows x draws
# matrix of predicted shares, `grp` a group id per row (rows of a group sum to
# 1), `n` the group size per row. Binomial for two-category groups, multinomial
# otherwise. Seeded with `seed` under RESAMPLE_RNG_KIND; the caller's RNG state
# is restored on exit.
nh_sim_counts <- function(p, grp, n, seed, kind) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  do.call(set.seed, c(list(seed = seed), as.list(kind)))
  out <- matrix(0, nrow(p), ncol(p))
  for (b in seq_len(ncol(p))) {
    for (g in unique(grp)) {
      i <- which(grp == g)
      out[i, b] <- if (length(i) == 2) {
        x <- rbinom(1, n[i[1]], p[i[1], b])
        c(x, n[i[1]] - x)
      } else {
        rmultinom(1, n[i[1]], p[i, b])[, 1]
      }
    }
  }
  out
}

# Pearson chi-square of counts `x` (rows) against expected counts `e`.
nh_chisq <- function(x, e) sum((x - e)^2 / e)

# Predictive p-value: share of simulated statistics >= the observed one.
nh_pred_p <- function(obs_stat, sim_stats) mean(sim_stats >= obs_stat)

# ----- Report -----------------------------------------------------------------

run_validate_nh <- function() {
  t0 <- Sys.time()
  options(hcc.paper = "stochastic")
  suppressPackageStartupMessages({
    library(hypogeom)
    library(DescTools)
  })
  source(here::here("R", "setup.R"))
  source(here::here("R", "model_core.R"))
  source(here::here("R", "bootstrap.R"))
  source(here::here("R", "calibration_p2.R"))

  fit <- readRDS(here::here("papers", "stochastic", "data-derived", "p2_nh_fit.rds"))
  base <- p2_base_params()
  par <- unlist(base[P2_PAR_NAMES]) # Parameters.csv values (S7 fit)
  draws <- fit$boot$draws
  n_draw <- nrow(draws)
  # Draws cover the free parameters; Sens_B is fixed at its CSV value.
  draw_par <- function(b) {
    out <- par
    out[colnames(draws)] <- draws[b, ]
    out
  }
  rows <- list()

  # 1. Stage mixes ----------------------------------------------------------
  pred0 <- p2_stage_mix_pred(par, base)
  pred_b <- vapply(
    seq_len(n_draw),
    function(b) p2_stage_mix_pred(draw_par(b), base)$pred,
    numeric(nrow(pred0))
  )
  band <- nh_band(t(pred_b))
  tg <- p2_targets()
  insample <- pred0$use == "fit"
  grp <- paste(pred0$dataset, pred0$group)
  sim <- nh_sim_counts(pred_b, grp, pred0$n, NH_SIM_SEED, RESAMPLE_RNG_KIND)
  pband <- nh_band(t(sim / pred0$n))
  for (i in seq_len(nrow(pred0))) {
    lab <- grp[i]
    rows[[length(rows) + 1]] <- nh_row(
      if (insample[i]) "stage_mix_fit_insample" else "stage_mix_validation",
      if (insample[i]) paste(lab, "(in-sample)") else lab,
      paste("share", pred0$stage[i]),
      pred0$pred[i],
      band[i, 1],
      band[i, 2],
      pred0$obs[i],
      tg$target_ids[i],
      sprintf(
        "regime %s, %s, n = %d%s; status on the predictive band",
        pred0$regime[i],
        pred0$modality[i],
        pred0$n[i],
        if (pred0$weight[i] < 1) sprintf(", weight %.1f", pred0$weight[i]) else ""
      ),
      pred_lo = pband[i, 1],
      pred_hi = pband[i, 2]
    )
  }
  for (g in unique(grp)) {
    i <- which(grp == g)
    e <- pred0$n[i] * pred0$pred[i]
    stat <- nh_chisq(pred0$count[i], e)
    sims <- apply(sim[i, , drop = FALSE], 2, nh_chisq, e = e)
    pv <- nh_pred_p(stat, sims)
    rows[[length(rows) + 1]] <- nh_row(
      if (insample[i[1]]) "stage_mix_fit_insample" else "stage_mix_validation",
      if (insample[i[1]]) paste(g, "(in-sample)") else g,
      "chi-square predictive p",
      pv,
      NA_real_,
      NA_real_,
      0.05,
      paste(tg$target_ids[i], collapse = ";"),
      sprintf(
        "Pearson chi-square %.2f vs MLE prediction; %d simulated sets; flag p < 0.05",
        stat,
        length(sims)
      ),
      status = if (pv < 0.05) "flag" else "pass"
    )
  }

  # 2. Worthington detection hazards (consistency, not independent) --------
  wor <- list(
    list("Sym_A", "WOR25A-detEarly", 0.2091, "0/A"),
    list("Sym_B", "WOR25A-detB", 1.1727, "B"),
    list("Sym_C", "WOR25A-detCD", 1.4887, "C/D (pooled)")
  )
  for (w in wor) {
    b <- nh_band(draws[, w[[1]], drop = FALSE])
    rows[[length(rows) + 1]] <- nh_row(
      "worthington_consistency",
      w[[4]],
      paste(w[[1]], "monthly probability"),
      par[[w[[1]]]],
      b[1, 1],
      b[1, 2],
      nh_monthly_prob(w[[3]]),
      sprintf("%s (h = %s per year, unit inferred)", w[[2]], w[[3]]),
      "Not independent: Worthington calibrated to Huang (F12). Sym_D = 1 fixed."
    )
  }

  # 3. False-positive share ---------------------------------------------------
  fp_targets <- list(
    list("Cheng", 71, 0.08, "CHE18-usSpec", "5.9 y"),
    list("Hui", 56, 0.183, "HUI24-newlesC", "4.7 y")
  )
  for (ft in fp_targets) {
    fp0 <- nh_fp_prob(par, base, ft[[2]])
    fp_b <- t(vapply(
      seq_len(n_draw),
      function(b) nh_fp_prob(draw_par(b), base, ft[[2]]),
      numeric(2)
    ))
    fp_band <- nh_band(fp_b)
    for (rg in names(fp0)) {
      rows[[length(rows) + 1]] <- nh_row(
        "false_positive_share",
        paste(ft[[1]], "follow-up", ft[[5]]),
        paste("P(>= 1 false-positive US), regime", rg),
        fp0[[rg]],
        fp_band[rg, 1],
        fp_band[rg, 2],
        ft[[3]],
        ft[[4]],
        paste0(
          "Spec_US ",
          base$Spec_US,
          " per scan from the CSV (fixed); band is degenerate: only Cirrhosis people ",
          "can be false positives and their exit depends on p_HCC and Mu_bg, not ",
          "on the fitted parameters; horizon ",
          ft[[2]],
          " months; target follow-up and definition differ (",
          if (ft[[1]] == "Cheng") {
            "per-patient specificity, US + AFP, mixed cohort"
          } else {
            "first new non-HCC lesion, any cause"
          },
          "): comparability uncertain"
        )
      )
    }
  }

  # 4. Stage-0 sojourn vs Nathani ---------------------------------------------
  theta <- c(Fast = base$Theta_Fast, Int = 1, Slow = base$Theta_Slow)
  pi_k <- unlist(base[TYPE_PI_NAMES])
  soj_b <- nh_sojourn(draws[, "p_0"], theta, pi_k)
  soj0 <- nh_sojourn(par[["p_0"]], theta, pi_k)
  soj_band <- nh_band(soj_b)
  for (k in colnames(soj0)) {
    is_mix <- k == "Mixture"
    rows[[length(rows) + 1]] <- nh_row(
      "nathani_sojourn",
      if (is_mix) "Pi-weighted mixture mean" else paste(k, "type"),
      "mean stage-0 sojourn 1/p_0k (months)",
      soj0[1, k],
      soj_band[k, 1],
      soj_band[k, 2],
      P2_NATHANI_CENTRE,
      "NAT21-sojourn0West",
      if (is_mix) {
        "Compared directly (the fit penalises it); 1-2 cm doubling context (F2)."
      } else {
        "Per-type values are context only: Nathani gives one pooled figure."
      },
      status = if (is_mix) {
        nh_status(P2_NATHANI_CENTRE, soj_band[k, 1], soj_band[k, 2])
      } else {
        "info"
      }
    )
  }

  # 5. F15 exact-median sensitivity -------------------------------------------
  ex <- fit$exact_median$refit$par
  boot_sd <- apply(draws, 2, sd)
  for (nm in colnames(draws)) {
    d <- ex[[nm]] - par[[nm]]
    rows[[length(rows) + 1]] <- nh_row(
      "exact_median_sensitivity",
      "exact-median refit vs MLE (dOrder)",
      nm,
      ex[[nm]],
      NA_real_,
      NA_real_,
      par[[nm]],
      "S7 MLE (Parameters.csv)",
      sprintf(
        "change %+.4f (%+.1f%%); bootstrap SD %.4f; flag if |change| > SD",
        d,
        100 * d / par[[nm]],
        boot_sd[[nm]]
      ),
      status = if (abs(d) > boot_sd[[nm]]) "flag" else "pass"
    )
  }

  tab <- do.call(rbind, rows)
  out_dir <- here::here("papers", "stochastic", "output")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(tab, file.path(out_dir, "validate_natural_history.csv"), row.names = FALSE)

  show <- tab
  num <- c("model", "model_lo", "model_hi", "pred_lo", "pred_hi", "target")
  show[num] <- lapply(show[num], function(x) round(x, 4))
  show$note <- NULL
  show$target_source <- NULL
  options(width = 250)
  print(show, row.names = FALSE, right = FALSE)
  cat("\nFlags:", sum(tab$status == "flag"), "of", nrow(tab), "rows\n")
  print(
    tab[tab$status == "flag", c("comparison", "group", "quantity")],
    row.names = FALSE
  )
  cat(sprintf(
    "\nBands: bootstrap 2.5-97.5%% over %d draws. Runtime %.0f s.\n",
    n_draw,
    as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ))
  invisible(tab)
}

if (!isTRUE(getOption("hcc.skip_report"))) {
  run_validate_nh()
}
