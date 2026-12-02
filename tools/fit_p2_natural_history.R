#!/usr/bin/env Rscript
# Paper-2 natural-history fit: multi-start MLE, diagnostics, profile
# likelihoods and a parametric bootstrap of nll_p2() (R/calibration_p2.R).
# Plan NH-v1 S7, findings F11 (identifiability) and F15 (median likelihood).
#
# Usage (from the project root):
#   Rscript tools/fit_p2_natural_history.R [--stage fit|profile|bootstrap|all]
#                                          [--B 500] [--cores 1] [--pilot]
#                                          [--out <path>]
#
#   --stage  which stage(s) to run (default all). A single stage reads the
#            earlier stages from --out, and rewrites --out.
#   --B      bootstrap resamples (default 500; --pilot: 20)
#   --cores  forked workers (default 1); results do not depend on it
#   --pilot  B = 20, 5-point profiles, output to
#            the git-ignored papers/stochastic/output/p2_nh_fit_pilot.rds
#   --free   comma list of free parameters (default: P2_PAR_NAMES without
#            Sens_B, which is fixed at its Parameters.csv value, plan F11)
#   --exclude  comma list of "dataset|group" stage-mix fit groups to drop
#   --mixed-s  programme share of the mixedNS regime (default P2_MIXED_S)
#   --out    output rds (default papers/stochastic/data-derived/p2_nh_fit.rds)
#
# No RNG outside the bootstrap draws (seed P2_NH_SEED, RESAMPLE_RNG_KIND,
# generated serially before any parallel work); no timestamps in the rds, so a
# rerun with the same flags is identical. Does not touch Parameters.csv; the
# `param_rows` data frame is CSV-ready (POINT = MLE, LOWER/UPPER = bootstrap
# 2.5 / 97.5 %).

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NA) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1]]
}
pilot <- "--pilot" %in% args
# --smoke: tiny budgets to test the script end to end (not a valid fit)
smoke <- "--smoke" %in% args
stage_sel <- get_arg("--stage", "all")
stopifnot(stage_sel %in% c("fit", "profile", "bootstrap", "all"))
B <- as.integer(get_arg("--B", if (pilot) 20 else 500))
cores <- as.integer(get_arg("--cores", 1))
options(hcc.paper = "stochastic")
excl <- get_arg("--exclude", "")
excl <- if (nzchar(excl)) strsplit(excl, ",")[[1]] else NULL

suppressPackageStartupMessages({
  library(hypogeom)
  library(DescTools)
})
source(here::here("R", "setup.R"))
source(here::here("R", "model_core.R"))
source(here::here("R", "bootstrap.R"))
source(here::here("R", "growth_types.R"))
source(here::here("R", "calibration_p2.R"))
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

# ----- Setup ---------------------------------------------------------------------

base <- p2_base_params()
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
nll <- function(par, ...) nll_p2(par, base = base, exclude = excl, ...)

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

# Deterministic start perturbations on the logit scale (no RNG).
perturb_z <- function(z, j) {
  amp <- c(0.5, 0.5, 0.5, 0.5, 1, 1, 1)[j]
  sg <- sign(sin(seq_along(z) * j * 1.7))
  pmin(pmax(z + amp * sg, Z_LO + 0.1), Z_HI - 0.1)
}

at_bound <- function(z, tol = 0.01) any(z <= Z_LO + tol | z >= Z_HI - tol)

# ----- Stage 1: point fit and diagnostics ------------------------------------------

res <- if (file.exists(out_path)) readRDS(out_path) else list()
timings <- list()

if (run_stage("fit")) {
  t0 <- proc.time()
  obj <- make_obj()
  z_csv <- to_z(csv_par[FREE])
  starts <- c(list(z_csv), lapply(1:7, function(j) perturb_z(z_csv, j)))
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
    start = c("csv", paste0("perturb", 1:7)),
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
    se <- if (is.finite(se_z[[i]])) se_z[[i]] else 1
    feas <- p2_feasible(nm, FREE, fixed_all)
    # grid: MLE +- 5 SE in the z coordinate of this parameter (others at their
    # MLE z), clipped to the feasible interval, plus both ends of that interval
    vk <- vapply(
      seq(-5, 5, length.out = n_grid),
      function(k) {
        zz <- z_hat
        zz[[i]] <- z_hat[[i]] + k * se
        to_par(zz)[[nm]]
      },
      numeric(1)
    )
    vals <- sort(unique(c(
      feas[[1]],
      pmin(pmax(vk, feas[[1]]), feas[[2]]),
      mle[[nm]],
      feas[[2]]
    )))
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
      d$delta[1] < 1.92 && d$delta[nrow(d)] < 1.92
    },
    logical(1)
  )
  # 95% profile interval (delta = 1.92) by linear interpolation in the
  # parameter value; NA on a side where delta stays below 1.92 to the bound
  cross <- function(v, d, side) {
    o <- order(v, decreasing = side == "lower")
    v <- v[o]
    d <- d[o]
    j <- which(d > 1.92)
    j <- j[j > which.min(d)]
    if (length(j) == 0) {
      return(NA_real_)
    }
    j <- j[1]
    v[j - 1] + (1.92 - d[j - 1]) / (d[j] - d[j - 1]) * (v[j] - v[j - 1])
  }
  ints <- t(vapply(
    FREE,
    function(nm) {
      d <- prof[prof$param == nm, ]
      lo <- d[d$value <= mle[[nm]], ]
      hi <- d[d$value >= mle[[nm]], ]
      c(
        lower = cross(lo$value, lo$delta, "lower"),
        upper = cross(hi$value, hi$delta, "upper")
      )
    },
    numeric(2)
  ))
  res$profiles <- list(grid = prof, flat = flat, interval = ints, n_grid = n_grid)
  tick("profiles", t0)
  timings$profile <- (proc.time() - t0)[["elapsed"]]
}

# ----- Stage 3: parametric bootstrap -----------------------------------------------

#' Draw B synthetic datasets from the fitted model (serially, seeded).
#' Order per dataset: stage medians (D to 0: type counts by Pi, then
#' r_hypogeom() per type, shift (6 - k) as resample_calibration_inputs()),
#' Khalili Dx_0 and Dx_A, then one multinomial per stage-mix fit group, then
#' (after all replicates) a lognormal Nathani centre per replicate.
draw_p2_datasets <- function(B, mle, base, seed) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
  })
  do.call(set.seed, c(list(seed = seed), as.list(RESAMPLE_RNG_KIND)))
  cal <- calibration_data_for("stochastic")
  mlen <- cal$stage$mlen
  pt <- p2_par_types(mle, base)
  ab <- p2_absorb(mle, base)
  fit_rows <- p2_stage_mix_pred(mle, base)
  fit_rows <- fit_rows[fit_rows$use == "fit", ]
  fit_rows <- fit_rows[!paste(fit_rows$dataset, fit_rows$group, sep = "|") %in% excl, ]
  key <- paste(fit_rows$dataset, fit_rows$group)
  groups <- unique(key)
  out <- vector("list", B)
  for (b in seq_len(B)) {
    meds <- numeric(5)
    for (k in 5:1) {
      nt <- as.vector(rmultinom(1, mlen[k], pt$w))
      x <- unlist(Map(
        function(n, p) if (n > 0) r_hypogeom(n, p[k:5]) else numeric(0),
        nt,
        pt$types
      ))
      meds[k] <- stats::median((6 - k) + x)
    }
    dx <- cal$dx
    dx[["Dx_0"]] <- rbinom(1, dx[["n_early"]], ab[1])
    dx[["Dx_A"]] <- rbinom(1, dx[["n_early"]] - dx[["Dx_0"]], ab[2] / (1 - ab[1]))
    cnt <- numeric(nrow(fit_rows))
    for (g in groups) {
      r <- which(key == g)
      cnt[r] <- as.vector(rmultinom(1, fit_rows$n[r[1]], fit_rows$pred[r]))
    }
    out[[b]] <- list(meds = meds, dx = dx, mix_counts = cnt)
  }
  # Nathani is treated as data: each replicate draws its centre around the
  # fitted mixture sojourn (plan NH-v1 Amendment 7). Drawn after the loop so
  # the other draws match the fixed-centre bootstrap.
  sojourn_hat <- sum(pt$w / vapply(pt$types, function(p) p[[1]], numeric(1)))
  nat <- exp(stats::rnorm(B, log(sojourn_hat), P2_NATHANI_SD))
  for (b in seq_len(B)) {
    out[[b]]$nathani_centre <- nat[b]
  }
  attr(out, "recipe") <- list(
    seed = seed,
    rng_kind = RESAMPLE_RNG_KIND,
    mle = mle,
    base_fixed = res$base_fixed,
    data = cal,
    r_version = R.version.string
  )
  out
}

if (run_stage("bootstrap")) {
  t0 <- proc.time()
  message("Drawing ", B, " datasets, seed ", P2_NH_SEED, " ...")
  data_b <- draw_p2_datasets(B, mle, base, P2_NH_SEED)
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
  ok <- is.finite(res$boot$draws[, 1])
  q <- apply(res$boot$draws[ok, , drop = FALSE], 2, quantile, c(0.025, 0.975))
  res$param_rows <- data.frame(
    PARAMETER = FREE,
    POINT = unname(mle[FREE]),
    LOWER = unname(q[1, ]),
    UPPER = unname(q[2, ])
  )
}

saveRDS(res, out_path, version = 3)
message("Wrote ", out_path)
message(
  "[time] ",
  paste(
    names(timings),
    vapply(timings, round, numeric(1), 1),
    sep = "=",
    collapse = ", "
  )
)
