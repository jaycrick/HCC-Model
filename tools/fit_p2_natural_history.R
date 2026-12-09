#!/usr/bin/env Rscript
# Paper-2 natural-history fit: multi-start MLE, diagnostics, profile
# likelihoods and a parametric bootstrap of nll_p2() (R/calibration_p2.R).
# The building blocks (start design, profile grid and crossings, bootstrap
# datasets, parameter rows, CSV writer) are in R/fit_p2.R.
#
# Usage (from the project root):
#   Rscript tools/fit_p2_natural_history.R
#       [--stage fit|profile|bootstrap|rows|all] [--B 500] [--cores 1]
#       [--pilot] [--out <path>] [--write-csv] [--csv <path>]
#
#   --stage  which stage(s) to run (default all). A single stage reads the
#            earlier stages from --out, and rewrites --out. Stage `rows`
#            rebuilds only `param_rows` from the stored fit, profile and
#            bootstrap (no refitting).
#   --write-csv  write the ten fitted rows of `param_rows` into the parameter
#            CSV (p2_write_param_rows(): other rows stay byte-identical)
#   --csv    CSV for --write-csv (default papers/stochastic/data/Parameters.csv)
#   --B      bootstrap resamples (default 500; --pilot: 20)
#   --cores  forked workers (default 1); results do not depend on it
#   --pilot  B = 20, 5-point profiles, output to
#            the git-ignored papers/stochastic/output/p2_nh_fit_pilot.rds
#   --free   comma list of free parameters (default: P2_PAR_NAMES without
#            Sens_B, which is fixed at its Parameters.csv value)
#   --exclude  comma list of "dataset|group" stage-mix fit groups to drop
#   --mixed-s  programme share of the mixedNS regime (default P2_MIXED_S)
#   --out    output rds (default papers/stochastic/data-derived/p2_nh_fit.rds)
#   --params-csv  parameter CSV read for the base parameters and the centre
#            start (default papers/stochastic/data/Parameters.csv)
#   --growth-csv  growth-types variants file (default
#            papers/stochastic/data/growth_types_fit.csv)
#   --growth-variant  row of --growth-csv that supplies the growth types
#            (default base)
#   --terms  comma list of likelihood terms (default P2_TERMS: medians,
#            khalili, stage_mix, nathani; "hong_analytic" is also accepted)
#   --nathani-centre  centre (months) of the Nathani stage-0 sojourn term
#            (default P2_NATHANI_CENTRE); not valid with the bootstrap stage
#   --dispersed  number of Halton starts added to the 8 starts around the
#            parameter CSV (default P2_N_DISPERSED_STARTS = 8)
#
# No RNG outside the bootstrap draws (seed P2_NH_SEED, RESAMPLE_RNG_KIND,
# generated serially before any parallel work); no timestamps in the rds, so a
# rerun with the same flags is identical. Parameters.csv is written only with
# --write-csv. The `param_rows` data frame is CSV-ready: POINT = MLE,
# LOWER/UPPER = bootstrap 2.5 / 97.5 % percentiles, except the parameters in
# P2_PROFILE_INTERVAL_PARAMS, which use the profile-likelihood interval
# (p2_param_rows()).

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NA) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1]]
}
pilot <- "--pilot" %in% args
# --smoke: tiny budgets to test the script end to end (not a valid fit)
smoke <- "--smoke" %in% args
stage_sel <- get_arg("--stage", "all")
stopifnot(stage_sel %in% c("fit", "profile", "bootstrap", "rows", "all"))
write_csv <- "--write-csv" %in% args
B <- as.integer(get_arg("--B", if (pilot) 20 else 500))
cores <- as.integer(get_arg("--cores", 1))
options(hcc.paper = "stochastic")
excl <- get_arg("--exclude", "")
excl <- if (nzchar(excl)) strsplit(excl, ",")[[1]] else NULL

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
if (!is.na(get_arg("--mixed-s"))) {
  P2_MIXED_S <- as.numeric(get_arg("--mixed-s"))
}

out_path <- get_arg(
  "--out",
  if (pilot) {
    here::here("papers", "stochastic", "output", "p2_nh_fit_pilot.rds")
  } else {
    here::here("papers", "stochastic", "data-derived", "p2_nh_fit.rds")
  }
)
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
n_grid <- if (smoke) {
  3L
} else if (pilot) {
  5L
} else {
  9L
}
nm_max_fit <- if (smoke) 30 else 4000
nm_max_alt <- if (smoke) 30 else 2000
nc <- fork_cores(cores)
run_stage <- function(name) stage_sel %in% c(name, "all")
tick <- function(label, t0) {
  message(sprintf("[time] %s: %.1f s", label, (proc.time() - t0)[["elapsed"]]))
}

growth_variant <- get_arg("--growth-variant", "base")
terms_sel <- get_arg("--terms", paste(P2_TERMS, collapse = ","))
terms_sel <- strsplit(terms_sel, ",")[[1]]
stopifnot(all(terms_sel %in% c(P2_TERMS, "hong_analytic")))
centre_sel <- as.numeric(get_arg("--nathani-centre", P2_NATHANI_CENTRE))
stopifnot(is.finite(centre_sel), centre_sel > 0)
if (run_stage("bootstrap") && centre_sel != P2_NATHANI_CENTRE) {
  stop("--nathani-centre is not supported with the bootstrap stage")
}

# ----- Setup ---------------------------------------------------------------------

base <- p2_base_params(
  params_csv = get_arg(
    "--params-csv",
    here::here("papers", "stochastic", "data", "Parameters.csv")
  ),
  growth_csv = get_arg("--growth-csv", do.call(here::here, as.list(GROWTH_FIT_CSV))),
  variant = growth_variant
)
FREE <- strsplit(
  get_arg("--free", paste(setdiff(P2_PAR_NAMES, "Sens_B"), collapse = ",")),
  ","
)[[1]]
stopifnot(all(FREE %in% P2_PAR_NAMES))
n_par <- length(FREE)
zb <- p2_z_bounds(FREE)
Z_LO <- zb$lo
Z_HI <- zb$hi
csv_par <- unlist(base[P2_PAR_NAMES])
# fixed values of the ordered chains (Sens_C, Sens_D, Sym_D, and any chain member
# not free), and the full parameter vector from free values
fixed_all <- c(csv_par, Sens_C = base$Sens_C, Sens_D = base$Sens_D, Sym_D = base$Sym_D)
full_par <- function(p, fixed = fixed_all) {
  out <- fixed[P2_PAR_NAMES]
  out[names(p)] <- p
  out
}
to_par <- function(z) p2_z_to_par(z, FREE, fixed_all)
to_z <- function(p) p2_par_to_z(p, FREE, fixed_all)
nll <- function(par, nathani_centre = centre_sel, ...) {
  nll_p2(
    par,
    terms = terms_sel,
    base = base,
    exclude = excl,
    nathani_centre = nathani_centre,
    ...
  )
}

# Objective on the scaled-logit scale; non-finite values get a large penalty.
make_obj <- function(...) {
  function(z) {
    v <- nll(full_par(to_par(z)), ...)
    if (is.finite(v)) as.numeric(v) else FIT_PENALTY
  }
}

# Nelder-Mead (optional) then L-BFGS-B polish, from z0.
fit_from <- function(obj, z0, nm_maxit = nm_max_fit, nm = TRUE) {
  z <- z0
  nm_conv <- NA_integer_
  if (nm) {
    r <- stats::optim(
      z,
      obj,
      method = "Nelder-Mead",
      control = list(maxit = nm_maxit, reltol = 1e-10)
    )
    z <- pmin(pmax(r$par, Z_LO), Z_HI)
    nm_conv <- r$convergence
  }
  r <- stats::optim(
    z,
    obj,
    method = "L-BFGS-B",
    lower = Z_LO,
    upper = Z_HI,
    control = list(factr = 1e3, maxit = 1000)
  )
  list(
    z = r$par,
    value = r$value,
    convergence = r$convergence,
    nm_convergence = nm_conv
  )
}

at_bound <- function(z, tol = 0.01) any(z <= Z_LO + tol | z >= Z_HI - tol)

# ----- Stage 1: point fit and diagnostics ------------------------------------------

res <- if (file.exists(out_path)) readRDS(out_path) else list()
timings <- list()

if (run_stage("fit")) {
  t0 <- proc.time()
  obj <- make_obj()
  z_csv <- to_z(csv_par[FREE])
  design <- p2_start_design(
    z_csv,
    Z_LO,
    Z_HI,
    as.integer(get_arg("--dispersed", P2_N_DISPERSED_STARTS))
  )
  starts <- design$starts
  message("Multi-start fit (", length(starts), " starts) ...")
  fits <- parallel::mclapply(
    starts,
    function(z0) fit_from(obj, z0),
    mc.cores = min(nc, length(starts)),
    mc.preschedule = FALSE
  )
  vals <- vapply(fits, function(f) f$value, numeric(1))
  best <- which.min(vals)
  z_hat <- setNames(fits[[best]]$z, FREE)
  mle <- full_par(to_par(z_hat))
  starts_tbl <- data.frame(
    start = design$labels,
    nll = vals,
    convergence = vapply(fits, function(f) f$convergence, integer(1)),
    nm_convergence = vapply(fits, function(f) f$nm_convergence, integer(1))
  )
  starts_par <- t(vapply(fits, function(f) to_par(f$z), numeric(n_par)))
  colnames(starts_par) <- FREE
  # multimodality: best two NLLs differ by > 0.01 but parameters by > 1e-3
  ord <- order(vals)
  gap <- vals[ord[2]] - vals[ord[1]]
  pdiff <- max(abs(starts_par[ord[2], ] - starts_par[ord[1], ]))
  starts_tbl$multimodal_flag <- gap > 0.01 && pdiff > 1e-3
  message(
    "best start ",
    starts_tbl$start[best],
    ", NLL ",
    format(vals[best], digits = 12)
  )
  tick("multi-start fit", t0)
  timings$fit <- (proc.time() - t0)[["elapsed"]]

  t0 <- proc.time()
  nll_at <- nll(mle)
  nll_csv <- nll(csv_par)
  hess_info <- function(h) {
    h <- (h + t(h)) / 2
    ev <- eigen(h, symmetric = TRUE)
    v <- tryCatch(solve(h), error = function(e) NULL)
    list(
      hessian = h,
      se = setNames(
        if (is.null(v)) rep(NA_real_, n_par) else suppressWarnings(sqrt(diag(v))),
        FREE
      ),
      eigen = list(
        values = ev$values,
        vectors = `dimnames<-`(ev$vectors, list(FREE, NULL)),
        condition = max(ev$values) / min(ev$values)
      )
    )
  }
  # z scale (unconstrained coordinates; also used for the profile grids)
  hz <- hess_info(stats::optimHess(z_hat, obj))
  # natural scale (the parameters as they go into Parameters.csv)
  obj_nat <- function(p) {
    v <- nll(full_par(setNames(p, FREE)))
    if (is.finite(v)) as.numeric(v) else FIT_PENALTY
  }
  hn <- hess_info(stats::optimHess(
    mle[FREE],
    obj_nat,
    control = list(ndeps = pmax(1e-3 * mle[FREE], 1e-6))
  ))
  hess <- hn$hessian
  eigen_out <- hn$eigen
  se_z <- hz$se
  tick("Hessian", t0)
  timings$hessian <- (proc.time() - t0)[["elapsed"]]

  t0 <- proc.time()
  obj_x <- make_obj(median_lik = "exact")
  fx <- fit_from(obj_x, z_hat, nm_maxit = nm_max_alt)
  exact_par <- full_par(to_par(fx$z))
  exact_med <- list(
    nll = nll(mle, median_lik = "exact"),
    refit = list(
      par = exact_par,
      nll = fx$value,
      convergence = fx$convergence,
      change = exact_par - mle
    )
  )
  tick("exact-median refit", t0)
  timings$exact <- (proc.time() - t0)[["elapsed"]]

  res <- list(
    mle = mle,
    free = FREE,
    exclude = excl,
    growth_variant = growth_variant,
    terms_used = terms_sel,
    nathani_centre = centre_sel,
    mixed_s = P2_MIXED_S,
    nll = as.numeric(nll_at),
    terms = attr(nll_at, "terms"),
    csv_values = list(
      par = csv_par,
      nll = as.numeric(nll_csv),
      terms = attr(nll_csv, "terms")
    ),
    starts = list(table = starts_tbl, par = starts_par),
    hessian = hess,
    eigen = eigen_out,
    se_natural = hn$se,
    hessian_z = hz$hessian,
    eigen_z = hz$eigen,
    se_logit = se_z,
    exact_median = exact_med,
    base_fixed = list(
      Pi = unlist(base[TYPE_PI_NAMES]),
      Theta = unlist(base[TYPE_THETA_NAMES]),
      Mu = unlist(base[c("Mu_bg", MORT_HCC_NAMES)]),
      Conf_p = base$Conf_p,
      Sens_C = base$Sens_C,
      Sens_D = base$Sens_D,
      Sym_D = base$Sym_D,
      P2_MIXED_S = P2_MIXED_S
    ),
    session = R.version.string,
    pilot = pilot
  )
}
stopifnot(!is.null(res$mle))
mle <- res$mle
z_hat <- to_z(mle[FREE])
se_z <- res$se_logit

# ----- Stage 2: profile likelihoods ------------------------------------------------

if (run_stage("profile")) {
  t0 <- proc.time()
  obj <- make_obj()
  nll_min <- res$nll
  prof_one <- function(i) {
    nm <- FREE[[i]]
    se <- se_z[[i]]
    vals <- p2_profile_values(nm, FREE, fixed_all, z_hat, se, mle, n_grid)
    npts <- length(vals)
    mid <- which.min(abs(vals - mle[[nm]]))
    out <- vector("list", npts)
    # fit the other free parameters with `nm` pinned at g (the chains are
    # re-mapped around the pin), warm-started from the natural-scale `ps`
    fr <- setdiff(FREE, nm)
    fit_fixed <- function(g, ps) {
      fx <- fixed_all
      fx[[nm]] <- g
      f <- function(w) {
        v <- nll(full_par(p2_z_to_par(w, fr, fx), fx))
        if (is.finite(v)) as.numeric(v) else FIT_PENALTY
      }
      zb <- p2_z_bounds(fr)
      r <- stats::optim(
        p2_par_to_z(ps, fr, fx),
        f,
        method = "L-BFGS-B",
        lower = zb$lo,
        upper = zb$hi,
        control = list(factr = 1e3, maxit = 1000)
      )
      list(
        par = p2_z_to_par(r$par, fr, fx),
        value = r$value,
        convergence = r$convergence
      )
    }
    for (dir in c(1, -1)) {
      ps <- mle[fr]
      idx <- if (dir == 1) mid:npts else mid:1
      for (k in idx) {
        r <- fit_fixed(vals[[k]], ps)
        if (k == mid) {
          r$value <- min(r$value, nll_min)
        }
        ps <- r$par
        out[[k]] <- data.frame(
          param = nm,
          at_range_end = k %in% c(1L, npts),
          value = vals[[k]],
          nll = r$value,
          convergence = r$convergence
        )
      }
    }
    do.call(rbind, out)
  }
  message("Profiles (", n_par, " parameters x ", n_grid, " points) ...")
  prof <- parallel::mclapply(
    seq_len(n_par),
    prof_one,
    mc.cores = min(nc, n_par),
    mc.preschedule = FALSE
  )
  prof <- do.call(rbind, prof)
  prof$delta <- prof$nll - min(res$nll, prof$nll)
  rownames(prof) <- NULL
  flat <- vapply(
    FREE,
    function(nm) {
      d <- prof[prof$param == nm, ]
      d <- d[order(d$value), ]
      d$delta[1] < P2_PROFILE_DELTA && d$delta[nrow(d)] < P2_PROFILE_DELTA
    },
    logical(1)
  )
  # 95% profile interval (delta = P2_PROFILE_DELTA); NA on a side where delta
  # stays below it to the end of the grid
  ints <- p2_profile_intervals(prof, mle, FREE)
  res$profiles <- list(grid = prof, flat = flat, interval = ints, n_grid = n_grid)
  tick("profiles", t0)
  timings$profile <- (proc.time() - t0)[["elapsed"]]
}

# ----- Stage 3: parametric bootstrap -----------------------------------------------

if (run_stage("bootstrap")) {
  t0 <- proc.time()
  message("Drawing ", B, " datasets, seed ", P2_NH_SEED, " ...")
  data_b <- draw_p2_datasets(
    B,
    mle,
    base,
    P2_NH_SEED,
    exclude = excl,
    base_fixed = res$base_fixed
  )
  tick("draws", t0)
  timings$draws <- (proc.time() - t0)[["elapsed"]]

  t0 <- proc.time()
  refit_one <- function(b) {
    d <- data_b[[b]]
    obj <- make_obj(
      meds = d$meds,
      dx = d$dx,
      mix_counts = d$mix_counts,
      nathani_centre = d$nathani_centre
    )
    f <- tryCatch(fit_from(obj, z_hat, nm = FALSE), error = function(e) NULL)
    fallback <- FALSE
    if (is.null(f) || f$convergence != 0 || f$value >= FIT_PENALTY) {
      fallback <- TRUE
      f2 <- tryCatch(
        fit_from(obj, if (is.null(f)) z_hat else f$z, nm_maxit = nm_max_alt),
        error = function(e) NULL
      )
      if (!is.null(f2) && (is.null(f) || f2$value < f$value)) {
        f <- f2
      }
    }
    if (is.null(f)) {
      return(list(
        par = rep(NA_real_, n_par),
        value = NA_real_,
        convergence = NA,
        fallback = fallback,
        at_bound = NA
      ))
    }
    list(
      par = to_par(f$z),
      value = f$value,
      convergence = f$convergence,
      fallback = fallback,
      at_bound = at_bound(f$z)
    )
  }
  message("Refitting ", B, " resamples ...")
  fits <- parallel::mclapply(
    seq_len(B),
    refit_one,
    mc.cores = min(nc, B),
    mc.preschedule = FALSE
  )
  draws <- t(vapply(fits, function(f) f$par, numeric(n_par)))
  colnames(draws) <- FREE
  diag_tbl <- data.frame(
    b = seq_len(B),
    nll = vapply(fits, function(f) f$value, numeric(1)),
    convergence = vapply(fits, function(f) as.integer(f$convergence), integer(1)),
    fallback = vapply(fits, function(f) f$fallback, logical(1)),
    at_bound = vapply(fits, function(f) as.logical(f$at_bound), logical(1))
  )
  res$boot <- list(
    draws = draws,
    diagnostics = diag_tbl,
    recipe = attr(data_b, "recipe"),
    data = data_b
  )
  tick("bootstrap refits", t0)
  timings$bootstrap <- (proc.time() - t0)[["elapsed"]]
}

# ----- CSV-ready rows --------------------------------------------------------------

if (!is.null(res$boot)) {
  res$param_rows <- p2_param_rows(res)
} else if (stage_sel == "rows") {
  stop("stage 'rows' needs the bootstrap in ", out_path)
}

if (write_csv) {
  stopifnot(!is.null(res$param_rows))
  csv_out <- get_arg(
    "--csv",
    here::here("papers", "stochastic", "data", "Parameters.csv")
  )
  p2_write_param_rows(csv_out, res$param_rows)
  message("Wrote the fitted rows to ", csv_out)
}

saveRDS(res, out_path, version = 3)
message("Wrote ", out_path)
if (length(timings) > 0) {
  message(
    "[time] ",
    paste(
      names(timings),
      vapply(timings, round, numeric(1), 1),
      sep = "=",
      collapse = ", "
    )
  )
}
