#!/usr/bin/env Rscript
# Fixed point of the base length-bias exponent kappa.
#
# kappa fixes the growth types; the natural-history parameters p_0..p_D are
# fitted given the growth types; kappa_model (growth_kappa_model()) is computed
# from the fitted parameters. The base kappa is the value for which the chain
# returns itself. Each round: growth types at kappa -> natural-history fit
# stage (tools/fit_p2_natural_history.R) -> kappa_model. The loop stops when
# two successive kappa differ by less than --tol (default 0.005) or after
# --max-rounds (default 6) rounds, and prints the path.
#
# Usage (from the project root):
#   Rscript tools/fit_kappa_fixed_point.R [--kappa0 <value>] [--cores 8]
#       [--dispersed 0] [--tol 0.005] [--max-rounds 6] [--write]
#
#   --kappa0     starting kappa (default: the base kappa stored in
#                papers/stochastic/data/growth_types_fit.csv)
#   --dispersed  Halton starts added to the 8 starts around the current
#                parameter values (default 0). A round is a full multi-start
#                fit, and with the default it costs half of the 16-start fit of
#                the main tool; the centre start is the previous round's
#                estimates, so the reduced set loses nothing near the optimum.
#   --write      write the final kappa as the base kappa of growth_types_fit.csv
#                (the whole variants table is rebuilt at that kappa).
#
# Without --write every repository file is left unchanged: the growth types,
# the parameter CSV and the fit files of the rounds live in a temporary
# directory, printed at the start. With --write only growth_types_fit.csv is
# written; Parameters.csv and the fit file are refreshed with
# tools/fit_p2_natural_history.R afterwards.
#
# Ref: MODEL_NOTES N-03; growth_kappa_model() in R/growth_types.R; growth fits
# from the fit_growth_types tool.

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
source(here::here("tools", "fit_growth_types.R"), local = TRUE)

#' Iterate kappa to a fixed point.
#'
#' `step(kappa)` runs one round and returns a list with `kappa` (kappa_model
#' after the round) and optionally `nll`. The loop stops when two successive
#' kappa differ by less than `tol`, or after `max_rounds` rounds.
#'
#' @return List: `path` (data frame: round, kappa_in, kappa_out, nll),
#'   `kappa` (last kappa_out) and `converged`.
kappa_fixed_point <- function(step, kappa0, tol = 0.005, max_rounds = 6) {
  rows <- list()
  kappa <- kappa0
  converged <- FALSE
  for (r in seq_len(max_rounds)) {
    out <- step(kappa)
    rows[[r]] <- data.frame(
      round = r,
      kappa_in = kappa,
      kappa_out = out$kappa,
      nll = if (is.null(out$nll)) NA_real_ else out$nll
    )
    converged <- abs(out$kappa - kappa) < tol
    kappa <- out$kappa
    if (converged) {
      break
    }
  }
  list(path = do.call(rbind, rows), kappa = kappa, converged = converged)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default) {
    i <- match(flag, args)
    if (is.na(i)) default else args[[i + 1]]
  }
  cores <- get_arg("--cores", "1")
  dispersed <- get_arg("--dispersed", "0")
  tol <- as.numeric(get_arg("--tol", "0.005"))
  max_rounds <- as.integer(get_arg("--max-rounds", "6"))
  stored <- utils::read.csv(GROWTH_FIT_CSV)
  kappa0 <- as.numeric(get_arg("--kappa0", stored$kappa[stored$variant == "base"]))

  work <- tempfile("kappa_fixed_point_")
  dir.create(work)
  cat("Working directory (temporary):", work, "\n")
  params_csv <- file.path(work, "Parameters.csv")
  growth_csv <- file.path(work, "growth_types_fit.csv")
  stopifnot(file.copy(
    here::here("papers", "stochastic", "data", "Parameters.csv"),
    params_csv
  ))
  fits <- run_growth_fits(kappa = kappa0)$fits # the fits do not depend on kappa
  rscript <- file.path(R.home("bin"), "Rscript")

  step <- function(kappa) {
    write_growth_csv(growth_variants(fits, kappa), growth_csv)
    out <- file.path(work, sprintf("fit_%02d.rds", length(list.files(work, "^fit_"))))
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
        "--params-csv",
        params_csv,
        "--growth-csv",
        growth_csv,
        "--out",
        out
      )
    )
    stopifnot(status == 0)
    fit <- readRDS(out)
    # the fitted values become the temporary parameter set (and the next start)
    tab <- utils::read.csv(params_csv, fileEncoding = "UTF-8-BOM")
    rows <- data.frame(
      PARAMETER = fit$free,
      POINT = unname(fit$mle[fit$free]),
      LOWER = tab$LOWER[match(fit$free, tab$PARAMETER)],
      UPPER = tab$UPPER[match(fit$free, tab$PARAMETER)]
    )
    p2_write_param_rows(params_csv, rows)
    params <- p2_base_params(params_csv, growth_csv)
    kap <- growth_kappa_model(fits$base$est[[1]], fits$base$est[[3]], params = params)
    cat(sprintf(
      "Round: kappa in %.6f, NLL %.10f, kappa_model %.6f\n",
      kappa,
      fit$nll,
      kap$kappa
    ))
    list(kappa = kap$kappa, nll = fit$nll)
  }

  res <- kappa_fixed_point(step, kappa0, tol, max_rounds)
  cat("\nPath of kappa (kappa_in -> kappa_out per round)\n")
  print(res$path, digits = 10, row.names = FALSE)
  cat(sprintf(
    "\n%s after %d round(s); final kappa %.6f (stored %.6f)\n",
    if (res$converged) "Converged" else "Not converged",
    nrow(res$path),
    res$kappa,
    stored$kappa[stored$variant == "base"]
  ))
  if ("--write" %in% args) {
    write_growth_csv(growth_variants(fits, res$kappa), GROWTH_FIT_CSV)
    cat("Wrote base kappa to", GROWTH_FIT_CSV, "\n")
  } else {
    cat("No repository file written (use --write to store the kappa).\n")
  }
}
