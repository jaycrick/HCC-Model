#!/usr/bin/env Rscript
# Sensitivity of the paper-2 natural-history fit to the growth types and to the
# sojourn penalty. Runs the fit stage of tools/fit_p2_natural_history.R for
# each run of p2_sensitivity_runs() and writes one row per run to
# papers/stochastic/data/nh_fit_sensitivity.csv (deterministic: no timestamps).
#
# Usage (from the project root):
#   Rscript tools/fit_p2_sensitivity.R --dir <work dir> [--cores 8]
#       [--dispersed 8] [--base-rds <fit rds>] [--collect-only]
#       [--csv <path>]
#
#   --dir          directory for the fit files (<dir>/<label>/p2_nh_fit.rds);
#                  a run whose file exists is not repeated
#   --cores        forked workers of each fit (default 1)
#   --dispersed    Halton starts added to the 8 starts around Parameters.csv
#                  (default P2_N_DISPERSED_STARTS)
#   --base-rds     use this fit as the base run instead of fitting it; it must
#                  hold the same settings (checked: free parameters, growth
#                  types, no excluded groups, mixed share, 8 + --dispersed starts)
#   --collect-only build the CSV from the fit files in --dir without fitting
#   --csv          output (default papers/stochastic/data/nh_fit_sensitivity.csv)
#
# Only the fit stage is run (no profile, no bootstrap). The fits do not touch
# p2_nh_fit.rds, Parameters.csv or growth_types_fit.csv.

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
source(here::here("R", "fit_p2.R"), local = TRUE)

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NA) {
    i <- match(flag, args)
    if (is.na(i)) default else args[[i + 1]]
  }
  work <- get_arg("--dir")
  stopifnot(!is.na(work))
  cores <- get_arg("--cores", "1")
  dispersed <- as.integer(get_arg("--dispersed", P2_N_DISPERSED_STARTS))
  csv_out <- get_arg(
    "--csv",
    here::here("papers", "stochastic", "data", "nh_fit_sensitivity.csv")
  )
  base_rds <- get_arg("--base-rds")
  collect_only <- "--collect-only" %in% args
  runs <- p2_sensitivity_runs()
  rscript <- file.path(R.home("bin"), "Rscript")
  fit_path <- function(label) file.path(work, label, "p2_nh_fit.rds")

  if (!is.na(base_rds)) {
    chk <- readRDS(base_rds)
    gt <- growth_types_base()
    ok <- identical(chk$free, setdiff(P2_PAR_NAMES, "Sens_B")) &&
      is.null(chk$exclude) &&
      chk$mixed_s == P2_MIXED_S &&
      nrow(chk$starts$table) == 8L + dispersed &&
      isTRUE(all.equal(chk$base_fixed$Pi, gt[1:3], check.attributes = FALSE)) &&
      isTRUE(all.equal(chk$base_fixed$Theta, gt[4:5], check.attributes = FALSE)) &&
      all(names(chk$terms) == P2_TERMS)
    stopifnot(ok)
    dir.create(dirname(fit_path("base")), showWarnings = FALSE, recursive = TRUE)
    stopifnot(file.copy(base_rds, fit_path("base"), overwrite = TRUE))
  }

  rows <- list()
  for (i in seq_len(nrow(runs))) {
    run <- runs[i, ]
    out <- fit_path(run$label)
    if (!file.exists(out) && !collect_only) {
      dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
      cat("==> run", run$label, "\n")
      status <- system2(
        rscript,
        c(
          here::here("tools", "fit_p2_natural_history.R"),
          "--stage",
          "fit",
          "--cores",
          cores,
          "--dispersed",
          dispersed,
          "--growth-variant",
          run$variant,
          "--terms",
          run$terms,
          "--nathani-centre",
          format(run$nathani_centre, digits = 17),
          "--out",
          out
        )
      )
      stopifnot(status == 0)
    }
    stopifnot(file.exists(out))
    fit <- readRDS(out)
    rows[[i]] <- p2_sensitivity_row(fit, run)
    cat(sprintf("\n%s: per-start NLL\n", run$label))
    print(fit$starts$table[, c("start", "nll")], digits = 10, row.names = FALSE)
  }
  tab <- do.call(rbind, rows)
  utils::write.csv(tab, csv_out, row.names = FALSE)
  cat("\nWrote", csv_out, "\n")
}
