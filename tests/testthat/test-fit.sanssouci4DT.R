## Unit and functional test of fit.sanssouci4DT()
##
## two designs are used :
##  - 2 vs 2 (row_limma_tests, 0 permutations)
##  - 12 vs 12 (row_welch_tests, permutations)

## ---------------------------------------------------------------------------
## Utils
## ---------------------------------------------------------------------------

make_sanssouci4DT <- function(n1 = 2, n0 = 2, p = 10, seed = 1234) {
  set.seed(seed)
  n <- n1 + n0
  numdata <- data.frame(
    matrix(rnorm(n * p), ncol = n),
    names = paste0("Prot", seq_len(p))
  )
  colnames(numdata)[seq_len(n)] <- paste0("S", seq_len(n))
  obj <- QFeatures::readQFeatures(
    numdata,
    quantCols = seq_len(n),
    fnames = "names",
    name = "datatest"
  )
  coldata <- data.frame(
    quantCols = paste0("S", seq_len(n)),
    Condition = rep(c("C1", "C2"), times = c(n1, n0)),
    Bio.Rep = as.character(seq_len(n))
  )
  rownames(coldata) <- coldata$quantCols
  SummarizedExperiment::colData(obj) <- coldata
  sanssouci4DT(obj)
}

## Design 2 vs 2 : row_limma_tests and no permutations
## (2 < 10 replicates per condition).
make_ssd_limma <- function(seed = 1234) {
  make_sanssouci4DT(n1 = 2, n0 = 2, p = 10, seed = seed)
}

## Design 12 vs 12 : row_welch_tests permutations
## (12 >= 10 replicates per condition).
make_ssd_welch <- function(seed = 1234) {
  make_sanssouci4DT(n1 = 12, n0 = 12, p = 10, seed = seed)
}

## Provide a sanssouci_data class (remove sanssouci4DT class)
## to call directly fit_kfwer pour comparaison.
declass <- function(x) {
  structure(unclass(x), class = "sanssouci_data")
}

## ---------------------------------------------------------------------------
## Unit tests : method selection / n_permutations (recommandations)
## ---------------------------------------------------------------------------

test_that("UT: row_limma_tests without n_permutations -> Simes, B = 0", {
  object <- make_ssd_limma()
  res <- fit(object, alpha = 0.5)

  expect_s3_class(res, "ref_family_kfwer")
  expect_identical(res$parameters$setting, "kFWER")
  expect_identical(res$parameters$method, "Simes")
  expect_identical(res$parameters$template, "Simes")
  expect_identical(res$parameters$n_permutations, 0)
  expect_identical(res$parameters$adapt, FALSE)
  expect_identical(res$parameters$step_down, TRUE)
  expect_equal(res$parameters$K, object$n_hypotheses)
  expect_equal(res$parameters$alpha, 0.5)
})

test_that("UT: row_limma_tests with n_permutations = 0 -> Simes", {
  object <- make_ssd_limma()
  res <- fit(object, alpha = 0.5, n_permutations = 0)
  expect_identical(res$parameters$method, "Simes")
  expect_identical(res$parameters$n_permutations, 0)
})

test_that(paste(
  "UT: row_limma_tests with n_permutations > 0",
  "-> lambda-calibration + warning"
), {
  object <- make_ssd_limma()
  expect_warning(
    res <- fit(object, alpha = 0.5, n_permutations = 3),
    "With the row_limma_tests function, we do not provide any"
  )
  expect_identical(res$parameters$method, "lambda-calibration")
  expect_identical(res$parameters$n_permutations, 3)
  expect_identical(res$parameters$template, "Simes")
  expect_equal(length(res$thr), object$n_hypotheses)
})

test_that(paste(
  "UT: row_welch_tests without n_permutations",
  "-> lambda-calibration with B recommended"
), {
  object <- make_ssd_welch()
  ## 12 vs 12 : B recommanded = min(1000, choose(24, 12)) = 1000
  expected_B <- min(1000, choose(24, 12))
  res <- fit(object, alpha = 0.5)
  expect_identical(res$parameters$method, "lambda-calibration")
  expect_identical(res$parameters$n_permutations, expected_B)
})

test_that("UT: row_welch_tests with n_permutations = 0 -> Simes", {
  object <- make_ssd_welch()
  res <- fit(object, alpha = 0.5, n_permutations = 0)
  expect_identical(res$parameters$method, "Simes")
  expect_identical(res$parameters$n_permutations, 0)
})

test_that(paste(
  "UT: row_welch_tests with n_permutations > 0",
  "-> lambda-calibration, without warning"
), {
  object <- make_ssd_welch()
  expect_no_warning(
    res <- fit(object, alpha = 0.5, n_permutations = 3)
  )
  expect_identical(res$parameters$method, "lambda-calibration")
  expect_identical(res$parameters$n_permutations, 3)
})

## ---------------------------------------------------------------------------
## Unit tests : check setting and max_step_down
## ---------------------------------------------------------------------------

test_that("UT: setting != 'kFWER' -> warning and set to 'kFWER'", {
  object <- make_ssd_limma()
  expect_warning(
    res <- fit(object, alpha = 0.5, setting = "level sets"),
    "only the kFWER setting is available"
  )
  expect_identical(res$parameters$setting, "kFWER")
})

test_that("UT: max_step_down = 0 -> step_down FALSE ; > 0 -> step_down TRUE", {
  object <- make_ssd_limma()
  res_no <- fit(object, alpha = 0.5, n_permutations = 0, max_step_down = 0)
  expect_identical(res_no$parameters$step_down, FALSE)

  res_yes <- fit(object, alpha = 0.5, n_permutations = 0, max_step_down = 3)
  expect_identical(res_yes$parameters$step_down, TRUE)
})

test_that("UT: max_step_down negative -> errorr", {
  object <- make_ssd_limma()
  expect_error(
    fit(object, alpha = 0.5, max_step_down = -1),
    "Please provide a positive max_step_down."
  )
})

## ---------------------------------------------------------------------------
## Unit tests : errors
## ---------------------------------------------------------------------------

test_that("UT: alpha out of [0,1] -> error", {
  object <- make_ssd_limma()
  expect_error(
    fit(object, alpha = 1.5),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
  expect_error(
    fit(object, alpha = -0.1),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
  expect_error(
    fit(object, alpha = "0.5"),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
})

test_that("UT: method invalid -> error match.arg", {
  object <- make_ssd_limma()
  expect_error(
    fit(object, alpha = 0.5, method = "Heterogeneous Simes")
  )
})

test_that(paste(
  "UT: n_permutations negative or non numeric",
  "-> error (row_welch_tests)"
), {
  object <- make_ssd_welch()
  expect_error(
    fit(object, alpha = 0.5, n_permutations = -1),
    "n_permutations must be a positive integer"
  )
  expect_error(
    fit(object, alpha = 0.5, n_permutations = "10"),
    "n_permutations must be a positive integer"
  )
})

## ---------------------------------------------------------------------------
## Functional tests : cohérence avec sanssouci::fit_kfwer
## ---------------------------------------------------------------------------

test_that("FT: Simes identical to direct fit_kfwer", {
  object <- make_ssd_limma()
  res <- fit(object, alpha = 0.5, n_permutations = 0, max_step_down = 0)
  direct <- sanssouci::fit_kfwer(
    declass(object),
    alpha = 0.5, method = "Simes",
    step_down = FALSE, n_permutations = 0
  )
  expect_identical(res, direct)
})

test_that("FT: lambda-calibration identical to direct fit_kfwer (same seed)", {
  object <- make_ssd_welch()
  set.seed(2468)
  res <- fit(object, alpha = 0.5, n_permutations = 5, max_step_down = 0)
  set.seed(2468)
  direct <- sanssouci::fit_kfwer(
    declass(object),
    alpha = 0.5, method = "lambda-calibration",
    step_down = FALSE, n_permutations = 5,
    max_step_down = 0
  )
  expect_equal(res, direct)
})

test_that("FT: thr Simes alpha * k / m, lambda and hat_m0", {
  object <- make_ssd_limma()
  m <- object$n_hypotheses
  res <- fit(object, alpha = 0.5)
  expect_equal(res$thr, 0.5 * (seq_len(m)) / m)
  expect_equal(res$lambda, 0.5)
  expect_equal(res$hat_m0, m)
  expect_equal(length(res$thr), m)
  expect_identical(
    sanssouci::get_p_values(res),
    sanssouci::get_p_values(object)
  )
})

test_that("FT: lambda-calibration B = 0 -> thr Simes", {
  object <- make_ssd_welch()
  res <- fit(object, alpha = 0.5, n_permutations = 0)
  res_simes <- sanssouci::fit_kfwer(
    declass(object),
    alpha = 0.5, method = "Simes"
  )
  expect_equal(res$thr, res_simes$thr)
  expect_equal(res$lambda, res_simes$lambda)
})

test_that("FT: lambda-calibration reproductible with fixed seed", {
  object <- make_ssd_welch()
  set.seed(1357)
  res1 <- fit(object, alpha = 0.5, n_permutations = 5, max_step_down = 0)
  set.seed(1357)
  res2 <- fit(object, alpha = 0.5, n_permutations = 5, max_step_down = 0)
  expect_equal(res1, res2)
})

## ---------------------------------------------------------------------------
## Functional tests : result usability (predict, get_*)
## ---------------------------------------------------------------------------

test_that("FT: result usability (predict, get_*)", {
  object <- make_ssd_limma()
  res <- fit(object, alpha = 0.5)
  m <- object$n_hypotheses

  bounds <- stats::predict(res, selection = seq_len(m), what = c("TP", "FDP"))
  expect_type(bounds, "double")
  expect_identical(names(bounds), c("TP", "FDP"))

  bounds_manual <- sanssouci::posthoc_bound(
    p_values = as.vector(sanssouci::get_p_values(res)),
    thr = sanssouci::get_thresholds(res),
    lab = sanssouci::get_templates(res),
    what = c("TP", "FDP"), all = FALSE
  )
  expect_equal(unname(bounds), bounds_manual$bound)

  expect_identical(sanssouci::get_n_permutations(res), 0)
  expect_identical(sanssouci::get_templates(res), "Simes")
  expect_identical(sanssouci::get_thresholds(res), res$thr)
  expect_identical(sanssouci::get_p_values(res), res$p_values)
})
