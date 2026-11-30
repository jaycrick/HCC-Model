#!/usr/bin/env Rscript
# Reproducible bootstrap resamples of the calibration data (paper 2 on).
#
# Draws N_RESAMPLES parametric bootstrap resamples with
# resample_calibration_inputs() (R/bootstrap.R), from the paper's point MLE,
# with the paper's seed (RESAMPLE_SEED) and RNG kind (RESAMPLE_RNG_KIND).
# The point MLE is fit_mle(list(NM_START, PUBLISHED_MLE)) under the paper's
# calibration data: deterministic, no random numbers.
#
# Paper 1 (2024-cancers) is refused: its resamples are the 2024 HPC output,
# kept as an irreplaceable input.
#
# Usage (from the project root):
#   Rscript tools/make_calibration_resamples.R --paper stochastic [--out <dir>]
#
#   --paper  paper id (required; not 2024-cancers)
#   --out    write to this directory instead of papers/<paper>/data-derived/
#
# Writes papers/<paper>/data-derived/calibration_resamples.rds: a list of
# N_RESAMPLES numeric(8) (m_0..m_D, D_0, D_A, D_alpha) with attribute `recipe`
# (seed, par, data, RNG kind, R version). Rerunning gives an identical object
# apart from `recipe$r_version` if R changes; the draws use only base R
# (stats::rgeom, stats::rbinom, stats::median).

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NA) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1]]
}
paper <- get_arg("--paper")
if (is.na(paper)) {
  stop("--paper is required")
}
if (paper == "2024-cancers") {
  stop("paper 1 resamples are the 2024 HPC output and are not regenerated")
}
options(hcc.paper = paper)

suppressPackageStartupMessages({
  library(hypogeom)
  library(DescTools)
})
source(here::here("R", "setup.R"))
source(here::here("R", "model_core.R"))
source(here::here("R", "bootstrap.R"))

stopifnot(calibration_data$dx[["n_sym"]] == CALIBRATION_N_SYM[[paper]])

message("Point fit (", paper, ", n_sym = ", calibration_data$dx[["n_sym"]], ") ...")
point <- fit_mle(list(NM_START, PUBLISHED_MLE))
print(signif(point$par, 8))
stopifnot(point$convergence == 0L, !any(point$at_bound))

seed <- RESAMPLE_SEED[[paper]]
message("Drawing ", N_RESAMPLES, " resamples, seed ", seed, " ...")
res <- resample_calibration_inputs(N_RESAMPLES, point$par, seed)

out_dir <- get_arg("--out", paper_path("data-derived"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
path <- file.path(out_dir, "calibration_resamples.rds")
saveRDS(res, path)
message("Wrote ", path)
