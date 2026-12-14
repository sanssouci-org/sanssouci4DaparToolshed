#' @title Convert a QFeatures in sanssouci4DT object
#'
#' @description
#' Convert an assay of an object of class `QFeatures` in a `sanssouci4DT`
#' object. A `sanssouci4DT` object inherits from the `sanssouci_data` object
#'  class.
#'
#' @param obj An object of class `QFeatures`.
#' @param i An `integer(1)` index or a `character(1)` name of the assay which
#' will be converted. If NULL, the last assay will be selected by default.
#' @param row_test_fun A function of test from sanssouci package (type row_*).
#' For external function, please use parameters as `X`, `groups` and
#' `alternative`. See [sanssouci::row_welch_tests] or
#'  [sanssouci::row_wilcoxon_tests] as examples.
#'  See documentation of parameter `test_fun` in
#'   [sanssouci::new_sanssouci_data] for more detail
#' @param alternative A character string specifying the alternative hypothesis
#' for the function provides in `test_fun`. Must be one of "two.sided"
#'  (default), "greater" or "less".
#'
#' @returns An object of class `sanssouci4DT`.
#'
#' @importFrom SummarizedExperiment assay
#' @importFrom DaparToolshed design_qf
#' @importFrom sanssouci SansSouci
#'
#' @author Manon Gaudin
#'
#' @export
#'
#' @examples
#' numdata <- data.frame(
#'   S1 = c(2, 5, 9, 10, 7, 8, 6, 8, 6, 7),
#'   S2 = c(7, 8, 5, 5, 7, 9, 9, 4, 9, 1),
#'   S3 = c(4, 1, 4, 9, 6, 8, 5, 3, 4, 3),
#'   S4 = c(9, 8, 9, 8, 3, 6, 4, 1, 4, 5),
#'   names = paste0("Prot", seq_len(10))
#' )
#' obj <- QFeatures::readQFeatures(numdata,
#'   quantCols = seq_len(4),
#'   fnames = "names",
#'   name = "datatest"
#' )
#'
#' coldata <- data.frame(
#'   quantCols = c("S1", "S2", "S3", "S4"),
#'   Condition = c("C1", "C1", "C2", "C2"),
#'   Bio.Rep = as.character(seq_len(4))
#' )
#' rownames(coldata) <- coldata$quantCols
#' SummarizedExperiment::colData(obj) <- coldata
#'
#' ss_obj <- sanssouci4DT(obj)
#' ss_obj
sanssouci4DT <- function(obj, i = NULL, row_test_fun = NULL,
                         alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  if (missing(obj)) {
    stop("'obj' is required.")
  }
  if (!inherits(obj, "QFeatures")) {
    stop("'obj' must be an object of class QFeatures.")
  }
  if (is.null(i)) {
    i <- length(obj)
  }
  if (length(i) != 1) {
    stop("'i' must be of length 1.")
  }
  if (!is.numeric(i) && !(i %in% names(obj))) {
    stop("'i' must either be numeric or be the name of one obj assay.")
  }
  if (is.numeric(i) && (i > length(obj))) {
    txt <- paste0(
      "'i' is out of bounds. Numeric 'i' must be between 1 and ",
      length(obj), "."
    )
    stop(txt)
  }

  Y <- SummarizedExperiment::assay(obj[[i]])

  design <- as.factor(DaparToolshed::design_qf(obj)$Condition)
  label_grp <- c(0, 1)
  names(label_grp) <- levels(design)
  groups <- design
  levels(groups) <- label_grp
  groups <- as.numeric(groups) - 1

  if (is.null(row_test_fun)) {
    row_test_fun <- recommendation_test(groups = groups)
  }
  ## Only design for two conditions comparison.
  SansSouciobj <- sanssouci::new_sanssouci_data(
    Y = Y,
    X = groups,
    test_fun = row_test_fun,
    alternative = alternative
  )
  ## new_sanssouci_data() stores the name of `test_fun` with substitute(),
  ## which captures the local variable name ("row_test_fun") instead of the
  ## function name. Recover the real name from the function's environment.
  fun_name <- .get_test_fun_name(row_test_fun)
  if (!is.null(fun_name)) {
    SansSouciobj$test_fun_name <- fun_name
  }

  ## adapt contrast name
  contrast_name <- paste(names(label_grp[label_grp == 0]),
                         names(label_grp[label_grp == 1]),
                         sep = " vs ")
  rownames(SansSouciobj$p_values) <- contrast_name
  rownames(SansSouciobj$estimates) <- contrast_name
  SansSouciobj$contrast_name <- contrast_name

  ## add sanssouci4DT class object
  SansSouciobj <- as.sanssouci4DT(SansSouciobj)
  return(SansSouciobj)
}
