# papers/stochastic/analysis/02_growth_types.R
#
# Growth-type (Fast, Int, Slow) incidence shares Pi_k and progression-rate
# multipliers Theta_k from the Nathani 2021 TVDT meta-analysis band shares.
# Progression rates scale as p_X,k = 1 - (1 - p_X)^theta_k (theta_Int = 1).
# A lognormal TVDT distribution is fitted exactly to the two outer band shares;
# theta_k is the ratio of band-conditional median TVDTs; observed shares are
# de-biased for length bias. Sensitivity grid: {lognormal, midpoint} x
# {debiased, observed}; base = midpoint + observed (plan NH-v1 Amendment 1,
# 2026-12-01: the lognormal spread is inflated by between-study heterogeneity
# and full length-bias correction over-corrects; both are sensitivity variants).
#
# Deterministic (no RNG), base R only. Run from the repo root:
#   Rscript papers/stochastic/analysis/02_growth_types.R
# Exposes growth_types(method, debias) for use by other scripts; the report
# prints only when the script is run directly.

# ----- Data -------------------------------------------------------------------
# Ref: Nathani 2021, TVDT meta-analysis (NAT21-* rows in calibration_targets.csv)
BAND_N <- c(Fast = 418, Int = 328, Slow = 450) # TVDT <3, 3-9, >9 months
BAND_TOTAL <- 1196
CUT_LO <- 3 # months
CUT_HI <- 9 # months
POOLED_TVDT <- 4.59 # months; mean of study means/medians
PI_OBS <- BAND_N / BAND_TOTAL
# inferred: band midpoints for the open-ended bands (2, 6, 12 months)
MIDPOINTS <- c(Fast = 2, Int = 6, Slow = 12)

# ----- Lognormal fit ----------------------------------------------------------
# ln T ~ N(mu, sigma); P(T < 3) = PI_OBS[Fast], P(T > 9) = PI_OBS[Slow]
# => qnorm(P(T<3)) = (ln 3 - mu) / sigma, qnorm(1 - P(T>9)) = (ln 9 - mu) / sigma
z_lo <- qnorm(PI_OBS[["Fast"]])
z_hi <- qnorm(1 - PI_OBS[["Slow"]])
LN_SIGMA <- (log(CUT_HI) - log(CUT_LO)) / (z_hi - z_lo)
LN_MU <- log(CUT_LO) - LN_SIGMA * z_lo

# Median of the lognormal truncated to a band: F(m) = (F(lo) + F(hi)) / 2
band_median <- function(f_lo, f_hi) {
  exp(LN_MU + LN_SIGMA * qnorm((f_lo + f_hi) / 2))
}
f_cut <- pnorm((log(c(CUT_LO, CUT_HI)) - LN_MU) / LN_SIGMA)
LN_MEDIANS <- c(
  Fast = band_median(0, f_cut[1]),
  Int = band_median(f_cut[1], f_cut[2]),
  Slow = band_median(f_cut[2], 1)
)

# ----- Growth types -----------------------------------------------------------
# theta_k = median_Int / median_k; midpoint variant uses the band midpoints.
# De-biasing: observed tumours are prevalent, so selection is proportional to
# sojourn, which is proportional to 1 / theta; hence pi_k ~ pi_obs,k * theta_k.
# inferred: sojourn proportional to 1 / theta_k
growth_theta <- function(method) {
  ref <- switch(method, lognormal = LN_MEDIANS, midpoint = MIDPOINTS)
  ref[["Int"]] / ref
}

growth_types <- function(method = c("midpoint", "lognormal"), debias = FALSE) {
  method <- match.arg(method)
  theta <- growth_theta(method)
  pi_k <- if (debias) PI_OBS * theta else PI_OBS
  pi_k <- pi_k / sum(pi_k)
  c(
    Pi_Fast = pi_k[["Fast"]],
    Pi_Int = pi_k[["Int"]],
    Pi_Slow = pi_k[["Slow"]],
    Theta_Fast = theta[["Fast"]],
    Theta_Slow = theta[["Slow"]]
  )
}

growth_table <- function() {
  grid <- expand.grid(
    method = c("lognormal", "midpoint"),
    debias = c(TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    g <- growth_types(grid$method[i], grid$debias[i])
    pi_k <- g[c("Pi_Fast", "Pi_Int", "Pi_Slow")]
    theta_k <- c(g[["Theta_Fast"]], 1, g[["Theta_Slow"]])
    data.frame(
      variant = paste(
        grid$method[i],
        if (grid$debias[i]) "debiased" else "observed",
        if (grid$method[i] == "midpoint" && !grid$debias[i]) "(base)" else ""
      ),
      t(g),
      # mean stage-0 sojourn multiplier: E[1 / theta_k] under Pi
      Sojourn_mult = sum(pi_k / theta_k),
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

# ----- Report (only when run as a script) -------------------------------------
if (sys.nframe() == 0) {
  tab <- growth_table()
  stopifnot(all(abs(rowSums(tab[, c("Pi_Fast", "Pi_Int", "Pi_Slow")]) - 1) < 1e-12))
  ln_median <- exp(LN_MU)
  ln_mean <- exp(LN_MU + LN_SIGMA^2 / 2)

  cat(sprintf("Lognormal TVDT fit: mu = %.4f, sigma = %.4f\n", LN_MU, LN_SIGMA))
  cat("Band-conditional median TVDT (months):\n")
  print(round(LN_MEDIANS, 3))
  cat(sprintf(
    "\nLognormal median %.2f and mean %.2f months vs pooled %.2f months.\n",
    ln_median,
    ln_mean,
    POOLED_TVDT
  ))
  cat(
    "Note: the pooled 4.59 months is a mean of study-level means and medians,",
    "not a patient-level mean or median, so a mismatch with the fitted",
    "distribution is expected and is not corrected here.\n\n"
  )
  options(width = 120)
  print(tab, digits = 4)
}
