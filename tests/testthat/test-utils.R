test_that("Sanity checks of '.check_groups' throw errors when expected to", {
  n <- 10

  vec <- rep(1, 5)
  expect_error(
    .check_groups(vec, n),
    "vec should be of length 10, not 5"
  )

  expect_no_error(.check_groups(c(0, 1, 0, 1), 4))

  expect_error(.check_groups(c(1, 2, 1, 2), 4),
    regexp =
      "should consist only of '0' and '1'", fixed = FALSE
  )

  expect_no_error(.check_groups(c(1, 2, 3, 4), 4))
})

test_that("UT for as.sanssouci4DT", {
  ss_obj <- suppressMessages(
    sanssouci::new_sanssouci_data(Y = matrix(rnorm(10), ncol = 2))
  )
  ss4DT_obj <- as.sanssouci4DT(ss_obj)
  expect_equal(class(ss4DT_obj), c("sanssouci4DT", "sanssouci_data"))
  expect_error(as.sanssouci4DT(1))
})
