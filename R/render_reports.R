# File R/render_reports.R
# Render the paper-2 Quarto reports to self-contained HTML and PDF. Skips with a
# message if quarto or rmarkdown is missing; a failed render is an error.
# Ref: MODEL_NOTES N-24.

# Paths of the paper-2 report sources, in run order.
report_sources <- function(dir = here::here("papers", "stochastic", "analysis")) {
  file.path(
    dir,
    c(
      "00_quickstart.qmd",
      "01_adherence_report.qmd",
      "02_growth_types.qmd",
      "03_validate_natural_history.qmd",
      "S1_bayesian_model.qmd"
    )
  )
}

# Render each source to HTML and PDF in `out_dir`; returns the output paths
# (invisibly), or NULL when rendering is skipped.
render_reports <- function(
  sources = report_sources(),
  out_dir = here::here("papers", "stochastic", "output", "reports")
) {
  quarto <- Sys.which("quarto")
  if (!nzchar(quarto) || !requireNamespace("rmarkdown", quietly = TRUE)) {
    message("quarto or rmarkdown not found: skipping report rendering.")
    return(invisible(NULL))
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (src in sources) {
    message("==> Rendering ", basename(src), " ...")
    status <- system2(
      quarto,
      c("render", shQuote(src), "--to", "html,pdf", "--output-dir", shQuote(out_dir))
    )
    if (status != 0) {
      stop("quarto render failed for ", basename(src), call. = FALSE)
    }
  }
  base <- sub("\\.qmd$", "", basename(sources))
  invisible(file.path(out_dir, paste0(rep(base, each = 2), c(".html", ".pdf"))))
}
