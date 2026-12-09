# Paper-2 natural-history fit: building blocks (file R/fit_p2.R)
# The start design, the profile grid and crossing search, the parametric
# bootstrap datasets, the CSV-ready parameter rows and the writer that puts
# them into Parameters.csv. tools/fit_p2_natural_history.R runs the stages
# (optimiser, profile fits, bootstrap refits) with these functions.
# Requires: R/setup.R, R/model_core.R, R/bootstrap.R, R/calibration_p2.R.

# ----- Constants --------------------------------------------------------------

# Parameters whose LOWER and UPPER in Parameters.csv are the profile-likelihood
# interval (change in NLL of P2_PROFILE_DELTA) instead of the bootstrap
# percentiles (MODEL_NOTES N-13). p_D: the stage-D median sits on an integer
# boundary of the monthly step, so the bootstrap distribution of p_D is bimodal
# and one-sided and its percentiles do not describe the likelihood.
P2_PROFILE_INTERVAL_PARAMS <- "p_D"

# Change in NLL at the 95% profile-likelihood limits (chi-square, 1 df / 2).
P2_PROFILE_DELTA <- 1.92

# Half-width of the z box of the dispersed starts: z in [-6, 6] covers
# probabilities and ordering ratios from 0.0025 to 0.9975 (the full z bounds
# reach 1e-6 and are saturated there).
P2_START_Z_HALF_WIDTH <- 6

# Number of dispersed starts of the multi-start fit.
P2_N_DISPERSED_STARTS <- 8L

# Halton points skipped before the first dispersed start (the first points of
# the high-base coordinates are nearly collinear).
P2_HALTON_SKIP <- 20L

# ----- Start design ------------------------------------------------------------

#' Deterministic start perturbation on the z scale.
#'
#' Moves every coordinate by +/- `amp` (sign pattern `sin(i * j * 1.7)`), then
#' clips into the interior of the z box.
#'
#' @param z     Named z vector (the centre).
#' @param j     Perturbation index, 1 to 7 (amplitudes 0.5 for 1-4, 1 for 5-7).
#' @param z_lo,z_hi  Bounds of the z box (as `p2_z_bounds()`).
#' @return Named z vector.
p2_perturb_z <- function(z, j, z_lo, z_hi) {
  amp <- c(0.5, 0.5, 0.5, 0.5, 1, 1, 1)[j]
  sg <- sign(sin(seq_along(z) * j * 1.7))
  pmin(pmax(z + amp * sg, z_lo + 0.1), z_hi - 0.1)
}

#' Halton sequence (no RNG).
#'
#' Radical inverses of `skip + 1, ..., skip + n` in the first `d` prime bases.
#'
#' @param n     Number of points.
#' @param d     Dimension (at most 25).
#' @param skip  Leading points skipped.
#' @return Matrix `n x d` in (0, 1).
p2_halton <- function(n, d, skip = 0L) {
  primes <- c(
    2,
    3,
    5,
    7,
    11,
    13,
    17,
    19,
    23,
    29,
    31,
    37,
    41,
    43,
    47,
    53,
    59,
    61,
    67,
    71,
    73,
    79,
    83,
    89,
    97
  )
  stopifnot(d <= length(primes))
  out <- matrix(NA_real_, n, d)
  for (j in seq_len(d)) {
    b <- primes[[j]]
    for (i in seq_len(n)) {
      k <- skip + i
      f <- 1
      r <- 0
      while (k > 0) {
        f <- f / b
        r <- r + f * (k %% b)
        k <- k %/% b
      }
      out[i, j] <- r
    }
  }
  out
}

#' Starts of the multi-start fit.
#'
#' Eight starts around `z_csv` (the centre and seven deterministic
#' perturbations, `p2_perturb_z()`) plus `n_dispersed` starts from a Halton
#' sequence over the box `[-P2_START_Z_HALF_WIDTH, P2_START_Z_HALF_WIDTH]`
#' clipped to the z bounds. The dispersed starts do not depend on `z_csv` or on
#' Parameters.csv. No random numbers are drawn.
#'
#' @param z_csv        Named z vector of the centre start.
#' @param z_lo,z_hi    Named bounds of the z box (`p2_z_bounds()`).
#' @param n_dispersed  Number of Halton starts.
#' @return List: `starts` (list of named z vectors) and `labels` ("csv",
#'   "perturb1".."perturb7", "halton1"..).
p2_start_design <- function(z_csv, z_lo, z_hi, n_dispersed = P2_N_DISPERSED_STARTS) {
  near <- c(list(z_csv), lapply(1:7, function(j) p2_perturb_z(z_csv, j, z_lo, z_hi)))
  lab <- c("csv", paste0("perturb", 1:7))
  if (n_dispersed > 0) {
    lo <- pmax(z_lo, -P2_START_Z_HALF_WIDTH)
    hi <- pmin(z_hi, P2_START_Z_HALF_WIDTH)
    h <- p2_halton(n_dispersed, length(z_csv), P2_HALTON_SKIP)
    far <- lapply(seq_len(n_dispersed), function(i) {
      setNames(lo + h[i, ] * (hi - lo), names(z_csv))
    })
    near <- c(near, far)
    lab <- c(lab, paste0("halton", seq_len(n_dispersed)))
  }
  list(starts = near, labels = lab)
}

# ----- Profile grid and crossings ------------------------------------------------

#' Grid of values of one parameter for its profile likelihood.
#'
#' The MLE plus and minus 5 standard errors in the z coordinate of the
#' parameter (the other coordinates at their MLE), `n_grid` points, mapped to
#' the natural scale, clipped to the feasible interval, with both ends of that
#' interval and the MLE added.
#'
#' @param nm      Parameter name.
#' @param free    Free parameter names.
#' @param fixed   Values of the fixed chain members (`p2_z_to_par()`).
#' @param z_hat   Named z at the MLE.
#' @param se      Standard error of `z_hat[[nm]]` (1 if not finite).
#' @param mle     Named natural-scale MLE.
#' @param n_grid  Number of grid points before clipping.
#' @return Sorted numeric vector of distinct values.
p2_profile_values <- function(nm, free, fixed, z_hat, se, mle, n_grid) {
  se <- if (is.finite(se)) se else 1
  feas <- p2_feasible(nm, free, fixed)
  vk <- vapply(
    seq(-5, 5, length.out = n_grid),
    function(k) {
      zz <- z_hat
      zz[[nm]] <- z_hat[[nm]] + k * se
      p2_z_to_par(zz, free, fixed)[[nm]]
    },
    numeric(1)
  )
  sort(unique(c(feas[[1]], pmin(pmax(vk, feas[[1]]), feas[[2]]), mle[[nm]], feas[[2]])))
}

#' One limit of a profile-likelihood interval.
#'
#' Walks away from the minimum on one side and interpolates linearly, in the
#' parameter value, where the change in NLL first exceeds `level`.
#'
#' @param v     Parameter values on the side (any order).
#' @param d     Change in NLL at `v`.
#' @param side  "lower" (values decreasing from the MLE) or "upper".
#' @param level Change in NLL at the limit.
#' @return The limit, or NA if the profile stays below `level` to the end of
#'   the grid on that side.
p2_profile_crossing <- function(v, d, side, level = P2_PROFILE_DELTA) {
  o <- order(v, decreasing = side == "lower")
  v <- v[o]
  d <- d[o]
  j <- which(d > level)
  j <- j[j > which.min(d)]
  if (length(j) == 0) {
    return(NA_real_)
  }
  j <- j[1]
  v[j - 1] + (level - d[j - 1]) / (d[j] - d[j - 1]) * (v[j] - v[j - 1])
}

#' Profile-likelihood intervals of all profiled parameters.
#'
#' @param prof   Profile grid: data frame with `param`, `value`, `delta`.
#' @param mle    Named natural-scale MLE.
#' @param free   Parameter names to summarise.
#' @param level  Change in NLL at the limits.
#' @return Matrix with rows `free` and columns `lower`, `upper`.
p2_profile_intervals <- function(prof, mle, free, level = P2_PROFILE_DELTA) {
  t(vapply(
    free,
    function(nm) {
      d <- prof[prof$param == nm, ]
      lo <- d[d$value <= mle[[nm]], ]
      hi <- d[d$value >= mle[[nm]], ]
      c(
        lower = p2_profile_crossing(lo$value, lo$delta, "lower", level),
        upper = p2_profile_crossing(hi$value, hi$delta, "upper", level)
      )
    },
    numeric(2)
  ))
}

# ----- Parametric bootstrap datasets ----------------------------------------------

#' Draw B synthetic datasets from the fitted model (serially, seeded).
#'
#' Order per dataset: stage medians (D to 0: type counts by Pi, then
#' `r_hypogeom()` per type, shift `6 - k` as `resample_calibration_inputs()`),
#' Khalili Dx_0 and Dx_A, then one multinomial per stage-mix fit group, then
#' (after all replicates) a lognormal Nathani centre per replicate. The Nathani
#' centre is treated as data: each replicate draws it around the fitted mixture
#' sojourn, with log-scale SD `P2_NATHANI_SD`; it is drawn after the loop so
#' the other draws do not depend on it. The caller's RNG state and kind are
#' restored on exit.
#'
#' @param B           Number of datasets.
#' @param mle         Named natural-scale MLE over `P2_PAR_NAMES`.
#' @param base        Base parameter list, `p2_base_params()`.
#' @param seed        Integer seed (with `RESAMPLE_RNG_KIND`).
#' @param exclude     NULL, or "dataset|group" keys of stage-mix groups to drop.
#' @param base_fixed  Stored with the recipe attribute (the fixed inputs of the
#'   fit, from the fit file).
#' @return List of B lists (`meds`, `dx`, `mix_counts`, `nathani_centre`) with
#'   the attribute "recipe".
draw_p2_datasets <- function(B, mle, base, seed, exclude = NULL, base_fixed = NULL) {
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
  fit_rows <- fit_rows[
    !paste(fit_rows$dataset, fit_rows$group, sep = "|") %in% exclude,
  ]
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
  sojourn_hat <- sum(pt$w / vapply(pt$types, function(p) p[[1]], numeric(1)))
  nat <- exp(stats::rnorm(B, log(sojourn_hat), P2_NATHANI_SD))
  for (b in seq_len(B)) {
    out[[b]]$nathani_centre <- nat[b]
  }
  attr(out, "recipe") <- list(
    seed = seed,
    rng_kind = RESAMPLE_RNG_KIND,
    mle = mle,
    base_fixed = base_fixed,
    data = cal,
    r_version = R.version.string
  )
  out
}

# ----- Parameter rows ----------------------------------------------------------------

#' CSV-ready rows of the fitted parameters.
#'
#' POINT is the MLE. LOWER and UPPER are the 2.5% and 97.5% percentiles of the
#' bootstrap refits (finite refits only), except for the parameters in
#' `P2_PROFILE_INTERVAL_PARAMS` that are free, whose limits are the
#' profile-likelihood interval of the fit. The limits of `Sens_A` and `p_B`
#' that sit on their bounds (the ordering bound `Sens_B`, the probability
#' bound `P2_UB`) are the bootstrap percentiles themselves: the refits are
#' bounded by the same coordinates.
#'
#' @param fit  Fit list (as stored in the fit file): `mle`, `free`,
#'   `boot$draws`, and `profiles$interval` when a profile-interval parameter
#'   is free.
#' @return Data frame with columns PARAMETER, POINT, LOWER, UPPER, one row per
#'   free parameter. Stops if the bootstrap or a needed profile limit is
#'   missing.
p2_param_rows <- function(fit) {
  free <- fit$free
  if (is.null(fit$boot$draws)) {
    stop("p2_param_rows(): the fit has no bootstrap draws (stage 'bootstrap')")
  }
  draws <- fit$boot$draws
  ok <- is.finite(draws[, 1])
  q <- apply(draws[ok, , drop = FALSE], 2, quantile, c(0.025, 0.975))
  rows <- data.frame(
    PARAMETER = free,
    POINT = unname(fit$mle[free]),
    LOWER = unname(q[1, free]),
    UPPER = unname(q[2, free])
  )
  for (nm in intersect(P2_PROFILE_INTERVAL_PARAMS, free)) {
    iv <- fit$profiles$interval
    if (is.null(iv) || !nm %in% rownames(iv) || anyNA(iv[nm, c("lower", "upper")])) {
      stop(
        "p2_param_rows(): the profile-likelihood interval of ",
        nm,
        " is missing or has an open side (stage 'profile'); its limits are not ",
        "the bootstrap percentiles"
      )
    }
    rows[rows$PARAMETER == nm, c("LOWER", "UPPER")] <- unname(iv[
      nm,
      c("lower", "upper")
    ])
  }
  rows
}

#' Write fitted rows into Parameters.csv.
#'
#' Replaces POINT, LOWER and UPPER of the rows named in `rows$PARAMETER` and
#' leaves every other byte of the file (BOM, other rows, line endings) as it
#' is. Numbers are written with 10 significant digits.
#'
#' @param csv   Path of the parameter CSV (BOM, header `PARAMETER,POINT,LOWER,UPPER`).
#' @param rows  Data frame from `p2_param_rows()`.
#' @return Invisibly, the path.
p2_write_param_rows <- function(csv, rows) {
  raw <- readBin(csv, "raw", file.info(csv)$size)
  txt <- rawToChar(raw)
  Encoding(txt) <- "UTF-8"
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  trailing <- endsWith(txt, "\n")
  fmt <- function(x) as.character(signif(x, 10))
  key <- sub(",.*$", "", sub("^\\ufeff", "", lines))
  for (i in seq_len(nrow(rows))) {
    k <- which(key == rows$PARAMETER[i])
    if (length(k) != 1) {
      stop(
        "p2_write_param_rows(): row '",
        rows$PARAMETER[i],
        "' not found once in ",
        csv
      )
    }
    # `[^,\r]` keeps a CRLF line ending (Windows checkouts) in `rest`
    rest <- sub("^[^,]*,[^,]*,[^,]*,[^,\r]*", "", lines[k])
    lines[k] <- paste0(
      rows$PARAMETER[i],
      ",",
      fmt(rows$POINT[i]),
      ",",
      fmt(rows$LOWER[i]),
      ",",
      fmt(rows$UPPER[i]),
      rest
    )
  }
  out <- paste0(paste(lines, collapse = "\n"), if (trailing) "\n")
  writeBin(charToRaw(out), csv)
  invisible(csv)
}

# ----- Sensitivity fits ---------------------------------------------------------

# Within this NLL distance of the best start, a start "agrees" with the best.
P2_START_AGREE_TOL <- 1e-4

#' Runs of the sensitivity analysis of the natural-history fit.
#'
#' Base; the growth-type variants V1 (kappa 0), V2 (kappa 1), V3 (no
#' aetiology shift), V5 (whole-cohort ratio) and V6 (without the primary Rich
#' row); the base without the Nathani sojourn term; and the base with the
#' Nathani centre multiplied by the base shift of the growth types (3 volume
#' doublings times the shifted TVDT).
#'
#' @param growth_csv Variants file (`growth_types_fit.csv`).
#' @return Data frame: label, description, variant, terms (comma list),
#'   nathani_centre (months).
p2_sensitivity_runs <- function(
  growth_csv = do.call(here::here, as.list(GROWTH_FIT_CSV))
) {
  tab <- utils::read.csv(growth_csv)
  ids <- c("V1", "V2", "V3", "V5", "V6")
  stopifnot(all(c("base", ids) %in% tab$variant))
  shift <- tab$shift[tab$variant == "base"]
  all_terms <- paste(P2_TERMS, collapse = ",")
  no_pen <- paste(setdiff(P2_TERMS, "nathani"), collapse = ",")
  data.frame(
    label = c("base", ids, "no_sojourn_penalty", "centre_x_shift"),
    description = c(
      "base",
      "kappa 0",
      "kappa 1",
      "no aetiology shift",
      "whole-cohort ratio",
      "without the primary Rich row",
      "base without the sojourn penalty",
      "base, sojourn centre multiplied by the base shift"
    ),
    variant = c("base", ids, "base", "base"),
    terms = c(rep(all_terms, 6), no_pen, all_terms),
    nathani_centre = c(rep(P2_NATHANI_CENTRE, 7), P2_NATHANI_CENTRE * shift),
    stringsAsFactors = FALSE
  )
}

#' One row of the sensitivity table from a fit stage result.
#'
#' Columns: label, description, variant, terms, nathani_centre, nll, the free
#' parameters, the stage-0 sojourn (1 / p_0, months) of each growth type and of
#' the mixture (sum of Pi / p_0), the number of starts, the number within
#' `P2_START_AGREE_TOL` of the best NLL ("start agreement") and the worst start
#' NLL.
#'
#' @param fit   Fit list from the fit stage (`mle`, `free`, `nll`, `starts`,
#'   `base_fixed`).
#' @param run   One row of `p2_sensitivity_runs()`.
#' @return One-row data frame.
p2_sensitivity_row <- function(fit, run) {
  b <- list()
  b[names(fit$base_fixed$Pi)] <- as.list(fit$base_fixed$Pi)
  b[names(fit$base_fixed$Theta)] <- as.list(fit$base_fixed$Theta)
  pt <- p2_par_types(fit$mle, b)
  soj <- vapply(pt$types, function(p) 1 / p[[1]], numeric(1))
  names(soj) <- paste0(
    "soj0_",
    sub("^Pi_", "", names(fit$base_fixed$Pi)[fit$base_fixed$Pi > 0])
  )
  vals <- fit$starts$table$nll
  est <- as.list(fit$mle[fit$free])
  out <- c(
    list(
      label = run$label,
      description = run$description,
      variant = run$variant,
      terms = run$terms,
      nathani_centre = run$nathani_centre,
      nll = fit$nll
    ),
    est,
    as.list(soj),
    list(
      soj0_mixture = sum(pt$w * soj),
      n_starts = length(vals),
      start_agreement = sum(vals <= min(vals) + P2_START_AGREE_TOL),
      nll_start_max = max(vals)
    )
  )
  as.data.frame(out, stringsAsFactors = FALSE)
}
