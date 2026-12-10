#' @title Check design vector
#'
#' @description
#' Check whether the design vector is valid.
#'
#' @param categ A vector of design. Should consist only of '0' and '1'.
#' If not return an error.
#' @param n A `numeric(1)`, expected length of categ.
#'
#' @keywords internal
#'
#' @returns NULL if the design vector is valid, or an error if the design
#' vector is invalid.
#'
#' @author Nicolas Enjalbert Courrech from package sanssouci
.check_groups <- function(categ, n) {
  name <- as.character(substitute(categ))
  if (length(categ) != n) {
    stop(name, " should be of length ", n, ", not ", length(categ))
  }
  categ <- as.factor(categ)
  cats <- levels(categ)
  if (!identical(cats, c("0", "1")) && length(cats) <= 2) {
    txt <- paste0("'", name, "' should consist only of '0' and '1' or distinct
                  continuous values.")
    stop(txt)
  }
}

#' Check if the design allows permutations in lambda calibration.
#' 
#' @details
#' The current decision effectively allows swaps if the condition with the
#'  fewest replicates contains more than nb_replicat.
#' 
#'
#' @param groups A charcater vector of design.
#'  Should consist only of '0' and '1'.
#' @param nb_replicat The minimal number of replicat to do permutation
#'
#' @returns A logical, TRUE to do permutations, else FALSE
#'
#' @keywords internal
.check_do_permutations <- function(groups, nb_replicat = 10){
  n <- length(groups)
  n1 <- sum(as.character(groups) == "1")
  min_n_groups <- min(n1, n - n1)
  if (min_n_groups < nb_replicat) {
    return(FALSE)
  } else {
    return(TRUE)
  }
}

#' Add "sanssouci4DT" class to a "sanssouci_data" object
#'
#' @param x a `sanssouci_data` object
#'
#' @returns a `sanssouci4DT` object
#'
#' @author Nicolas Enjalbert Courrech
#' @keywords internal
as.sanssouci4DT <- function(x) {
  stopifnot(inherits(x, "sanssouci_data"))
  class(x) <- c("sanssouci4DT", class(x))
  return(x)
}

#' Get the binding name of a function in its defining environment
#'
#' When a function is passed through a variable (e.g. `f <- row_welch_tests`),
#' `substitute()` in the callee can no longer recover the original name. This
#' helper looks up the function by identity (`identical()`) among the bindings
#' of its own environment, so the real name (e.g. `"row_welch_tests"`) is
#' found regardless of the name of the variable it was stored in.
#'
#' @param fun A function.
#'
#' @returns A `character(1)` with the name under which `fun` is bound in its
#'   environment, or `NULL` if no such binding exists (e.g. for closures).
#'
#' @keywords internal
.get_test_fun_name <- function(fun) {
  env <- environment(fun)
  if (is.null(env)) {
    return(NULL)
  }
  fun_names <- ls(env, all.names = TRUE)
  for (fun_name in fun_names) {
    obj <- get0(fun_name, envir = env, inherits = FALSE)
    if (is.function(obj) && identical(obj, fun)) {
      return(fun_name)
    }
  }
  return(NULL)
}
