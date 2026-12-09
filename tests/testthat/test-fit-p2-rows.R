# The fitted rows of Parameters.csv equal the stored natural-history fit.
#
# Expected shape of the fit file's `param_rows` element: a data frame with
# columns PARAMETER, POINT, LOWER, UPPER, one row per fitted parameter.

P2_FITTED_ROWS <- c(
  "p_0",
  "p_A",
  "p_B",
  "p_C",
  "p_D",
  "Sens_0",
  "Sens_A",
  "Sym_A",
  "Sym_B",
  "Sym_C"
)

# Returns a character vector of mismatch messages (empty when the CSV rows
# equal `param_rows` to relative tolerance `tol`).
fit_rows_mismatch <- function(csv, param_rows, tol = 1e-9) {
  tab <- read.csv(csv, row.names = 1, fileEncoding = "UTF-8-BOM")
  fit <- param_rows[match(P2_FITTED_ROWS, param_rows$PARAMETER), ]
  out <- character()
  if (anyNA(fit$PARAMETER)) {
    return("param_rows lacks one or more fitted parameters")
  }
  for (col in c("POINT", "LOWER", "UPPER")) {
    a <- tab[P2_FITTED_ROWS, col]
    b <- fit[[col]]
    bad <- abs(a - b) > tol * pmax(abs(a), abs(b))
    for (i in which(bad)) {
      out <- c(
        out,
        sprintf("%s %s: CSV %.12g vs fit %.12g", P2_FITTED_ROWS[i], col, a[i], b[i])
      )
    }
  }
  out
}

test_that("fit_rows_mismatch detects a changed digit", {
  rows <- data.frame(
    PARAMETER = P2_FITTED_ROWS,
    POINT = seq(0.1, 0.9, length.out = 10),
    LOWER = seq(0.05, 0.45, length.out = 10),
    UPPER = seq(0.2, 1, length.out = 10)
  )
  tmp <- withr::local_tempfile(fileext = ".csv")
  write.csv(rows, tmp, row.names = FALSE)
  expect_length(fit_rows_mismatch(tmp, rows), 0)
  rows$POINT[1] <- rows$POINT[1] + 0.01
  expect_match(fit_rows_mismatch(tmp, rows), "^p_0 POINT")
})

test_that("Parameters.csv fitted rows equal the stored fit's param_rows", {
  stoch <- here::here("papers", "stochastic")
  fit <- readRDS(file.path(stoch, "data-derived", "p2_nh_fit.rds"))
  if (is.null(fit$param_rows)) {
    skip("p2_nh_fit.rds has no param_rows")
  }
  expect_identical(
    fit_rows_mismatch(file.path(stoch, "data", "Parameters.csv"), fit$param_rows),
    character()
  )
})
