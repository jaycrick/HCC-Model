# Run all analyses for paper 2, stochastic model (file papers/stochastic/run_all.R)
# Run from the project root (where MODEL.Rproj lives):
#
#   Rscript papers/stochastic/run_all.R [--bootstrap]
#
# Uses only the committed aggregate table data/adherence_counts.csv (and its
# sensitivity variants); the raw data are not needed. The adherence bootstrap
# in data-derived/ is reused if present; --bootstrap reruns it. The Quarto
# reports (analysis/*.qmd) are rendered to output/reports/ when quarto and
# rmarkdown are installed.

options(hcc.paper = "stochastic")
library(here)

paper_dir <- here("papers", "stochastic")

message("==> Running 01_fit_adherence.R ...")
source(file.path(paper_dir, "analysis", "01_fit_adherence.R"))

message("==> Writing the natural-history validation CSV ...")
suppressPackageStartupMessages({
  library(hypogeom)
  library(DescTools)
})
for (f in c(
  "setup",
  "model_core",
  "bootstrap",
  "tvdt_fit",
  "growth_types",
  "calibration_p2",
  "fit_p2",
  "validate_nh",
  "render_reports"
)) {
  source(here("R", paste0(f, ".R")))
}
tab <- nh_write_validation()
message(sprintf("    %d rows, %d flags.", nrow(tab), sum(tab$status == "flag")))

message("==> Rendering the Quarto reports (HTML and PDF) ...")
render_reports()

message("==> Done. Reports in ", file.path(paper_dir, "output", "reports"))
