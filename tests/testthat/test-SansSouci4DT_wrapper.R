test_that("unit test of sanssouci4DT()", {
  numdata <- data.frame(
    S1 = c(2, 5, 9, 10, 7, 8, 6, 8, 6, 7),
    S2 = c(7, 8, 5, 5, 7, 9, 9, 4, 9, 1),
    S3 = c(4, 1, 4, 9, 6, 8, 5, 3, 4, 3),
    S4 = c(9, 8, 9, 8, 3, 6, 4, 1, 4, 5),
    names = paste0("Prot", seq_len(10))
  )
  obj <- QFeatures::readQFeatures(numdata,
                                  quantCols = seq_len(4),
                                  fnames = "names",
                                  name = "datatest")

  coldata <- data.frame(
    quantCols = c("S1", "S2", "S3", "S4"),
    Condition = c("C1", "C1", "C2", "C2"),
    Bio.Rep = as.character(seq_len(4))
  )
  rownames(coldata) <- coldata$quantCols
  SummarizedExperiment::colData(obj) <- coldata

  res <- sanssouci4DT(obj)

  expect_is(res, "sanssouci_data")
  expect_is(res, "sanssouci4DT")
  expect_equal(length(res), 17)
  expect_true(all(get_y(res) == numdata[, -5]))

  expect_error(sanssouci4DT())
  expect_error(sanssouci4DT(obj[[1]]))
  expect_error(sanssouci4DT(obj, i = c(1, 2)))
  expect_error(sanssouci4DT(obj, i = "test"))
  expect_error(sanssouci4DT(obj, i = 3))
})

test_that("sanssouci4DT() recovers the name of the test function", {
  numdata <- data.frame(
    S1 = c(2, 5, 9, 10, 7, 8, 6, 8, 6, 7),
    S2 = c(7, 8, 5, 5, 7, 9, 9, 4, 9, 1),
    S3 = c(4, 1, 4, 9, 6, 8, 5, 3, 4, 3),
    S4 = c(9, 8, 9, 8, 3, 6, 4, 1, 4, 5),
    names = paste0("Prot", seq_len(10))
  )
  obj <- QFeatures::readQFeatures(numdata,
                                  quantCols = seq_len(4),
                                  fnames = "names",
                                  name = "datatest")

  coldata <- data.frame(
    quantCols = c("S1", "S2", "S3", "S4"),
    Condition = c("C1", "C1", "C2", "C2"),
    Bio.Rep = as.character(seq_len(4))
  )
  rownames(coldata) <- coldata$quantCols
  SummarizedExperiment::colData(obj) <- coldata

  ## Default: the test is chosen by recommendation_test() from the design.
  ## 2 vs 2 samples -> row_limma_tests is recommended.
  res <- sanssouci4DT(obj)
  expect_equal(sanssouci::get_test_fun_name(res), "row_limma_tests")

  ## Explicit function, passed through a variable (the case reported).
  res <- sanssouci4DT(obj, row_test_fun = sanssouci::row_welch_tests)
  expect_equal(sanssouci::get_test_fun_name(res), "row_welch_tests")

  ## Function obtained dynamically, e.g. via get().
  res <- sanssouci4DT(obj, row_test_fun = get("row_limma_tests"))
  expect_equal(sanssouci::get_test_fun_name(res), "row_limma_tests")
})
