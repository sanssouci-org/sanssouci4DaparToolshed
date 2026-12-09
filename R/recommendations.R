#' @title Recommended value for B
#'
#' @description
#' Provides a recommended value for B, the number of permutation. It gives the
#' minimum value between 1000 and the maximal number of possible permutation for
#' the design in group. The maximal number of possible permutation is
#' \deqn{\binom{n_1 + n_0}{n_1}}, with \eqn{n_1} and \eqn{n_0} respectively the
#' number of 1 and 0 in the vector.
#'
#' @param groups A vector of '1' and '0
#'
#' @returns A `numeric(1)`, the recommended value of B
#'
#' @author Nicolas Enjalbert Courrech
#'
#' @export
#'
#' @examples
#' recommendation_n_permutations(rep(c("1", "0"), times = c(10, 4)))
#'
recommendation_n_permutations <- function(groups) {
  .check_groups(groups, length(groups))
  n <- length(groups)
  n1 <- sum(as.character(groups) == "1")
  min_n_groups <- min(n1, n - n1)
  if (min_n_groups < 10) {
    return(0)
  } else {
    return(min(1000, choose(n, n1)))
  }
}

#' Recommended statistical test
#'
#' @param groups a vector of 0 and 1
#'
#' @returns a statistical test function usable in `sanssouci`.
#' If the smallest group is less than 10, then the `rowLimmaTest` is returned,
#' in the other wise, the `sanssouci::row_welch_tests` is returned.
#' @export
#'
#' @examples
#' recommendation_test(rep(c(1, 0), times = c(10, 4)))
recommendation_test <- function(groups) {
  .check_groups(groups, length(groups))
  n <- length(groups)
  n1 <- sum(as.character(groups) == "1")
  min_n_groups <- min(n1, n - n1)
  if (min_n_groups < 10) {
    return(rowLimmaTest)
  } else {
    return(sanssouci::row_welch_tests)
  }
}
