test_that("Unit test and fonctional test of recommendation_n_permutations", {
  N1 <- c(2, 100, 10, 5)
  N0 <- c(2, 5, 10, 100)
  for (i in seq_along(N1)) {
    n1 <- N1[i]
    n0 <- N0[i]
    group <- rep(c("1", "0"), times = c(n1, n0))
    
    expect_true(is.numeric(recommendation_n_permutations(group)))
    min_n_groups <- min(n1, n0)
    B <- ifelse(min_n_groups < 10, 0, min(1000, choose(n1 + n0, n1)))
    expect_equal(recommendation_n_permutations(group), 
                 B)
  }
})

test_that("Unit test and fonctional test of recommendation_n_permutations", {
  N1 <- c(2, 100, 10, 5)
  N0 <- c(2, 5, 10, 100)
  for (i in seq_along(N1)) {
    n1 <- N1[i]
    n0 <- N0[i]
    group <- rep(c("1", "0"), times = c(n1, n0))
    
    expect_true(is.function(recommendation_test(group)))
    min_n_groups <- min(n1, n0)
    test <- ifelse(min_n_groups < 10, rowLimmaTest, row_welch_tests)
    expect_identical(recommendation_test(group), 
                     test)
  }
})
