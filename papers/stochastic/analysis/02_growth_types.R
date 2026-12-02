# papers/stochastic/analysis/02_growth_types.R
#
# Prints the growth-type table. The logic lives in R/growth_types.R (plan QR-v1
# Q1); this script is replaced by 02_growth_types.qmd in Q2.
#   Rscript papers/stochastic/analysis/02_growth_types.R

source(here::here("R", "growth_types.R"))

# ----- Report (only when run as a script) -------------------------------------
local({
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
})
