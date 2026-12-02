# papers/stochastic/analysis/03_validate_natural_history.R
#
# Writes output/validate_natural_history.csv and prints the table. The logic
# lives in R/validate_nh.R (plan QR-v1 Q1); this script is replaced by
# 03_validate_natural_history.qmd in Q2.

options(hcc.paper = "stochastic")
suppressPackageStartupMessages({
  library(hypogeom)
  library(DescTools)
})
for (f in c(
  "setup",
  "model_core",
  "bootstrap",
  "growth_types",
  "calibration_p2",
  "validate_nh"
)) {
  source(here::here("R", paste0(f, ".R")))
}
tab <- nh_write_validation()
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
