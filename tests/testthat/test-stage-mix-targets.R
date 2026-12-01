# Structure checks for papers/stochastic/data/stage_mix_targets.csv.

targets <- read.csv(
  here::here("papers", "stochastic", "data", "stage_mix_targets.csv"),
  stringsAsFactors = FALSE
)
calib <- read.csv(
  here::here("papers", "stochastic", "literature", "calibration_targets.csv"),
  stringsAsFactors = FALSE
)
key <- paste(targets$dataset, targets$group, sep = "|")

test_that("columns are exactly as specified", {
  expect_identical(
    names(targets),
    c(
      "dataset",
      "group",
      "stage_set",
      "stage",
      "count",
      "n",
      "regime",
      "modality",
      "use",
      "weight",
      "target_ids",
      "note"
    )
  )
})

test_that("counts are within 0..n and sum to n per group", {
  expect_true(all(targets$count >= 0 & targets$count <= targets$n))
  expect_true(all(tapply(targets$count, key, sum) == tapply(targets$n, key, max)))
  expect_true(all(tapply(targets$n, key, function(x) length(unique(x))) == 1))
})

test_that("every target id exists in calibration_targets.csv", {
  ids <- unlist(strsplit(targets$target_ids, ";", fixed = TRUE))
  expect_true(all(nzchar(ids)))
  expect_true(all(ids %in% calib$target_id))
})

test_that("categorical columns take allowed values", {
  expect_true(all(targets$regime %in% c("none", "consistent6", "programme", "mixedNS")))
  expect_true(all(targets$modality %in% c("US", "US_AFP")))
  expect_true(all(targets$use %in% c("fit", "validate")))
})

test_that("weights are positive", {
  expect_true(all(is.finite(targets$weight) & targets$weight > 0))
})
