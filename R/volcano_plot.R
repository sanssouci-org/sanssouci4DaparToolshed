#' @title Volcano plot
#'
#' @description
#' Create a volcano plot from a `sanssouci4DT` object. This volcano plot is made
#' with `ggplot2` and indicates the number of selected proteins with the given
#' thresholds, as well as the minimal number of true positives.
#'
#' @param x A `sanssouci4DT` object.
#' @param ref_family_obj A ref_family_* object. Must be calibrated using the
#' function `sanssouci::fit` on the `sanssouci4DT` object.
#' @param pval_thr A `numeric(1)` which is the p-value threshold under which
#' proteins are selected.
#' @param qval_thr A `numeric(1)` which is the q-value threshold under which
#' proteins are selected.
#' @param logfc_thr A `numeric(1)` which is the absolute log(fold change)
#' threshold above which proteins are selected.
#' @param conditions A `character(2)` containing the names of both conditions.
#' @param pal A `character(2)` containing the colors used for non-differential
#' and differential proteins.
#' @param interactive A `logical(1)` defining if the volcano plot should be
#' interactive and use plotly (TRUE) or not and use ggplot2 (FALSE).
#' @param ... unused
#'
#' @returns If `interactive` is TRUE, a `plotly` object providing a volcano
#' plot. Else, a `ggplot2` object providing a volcano plot.
#'
#' @import ggplot2
#' @import sanssouci
#' @importFrom plotly ggplotly
#' @importFrom plotly layout
#' @importFrom stats p.adjust
#'
#' @author Manon Gaudin, Nicolas Enjalbert Courrech
#'
#' @exportS3Method sanssouci::volcano_plot
#'
#' @examples
#' library(sanssouci)
#' n <- 20
#' p <- 32
#' X <- as.data.frame(matrix(rnorm(n * p), ncol = n))
#' colnames(X) <- paste0("S", seq_len(n))
#' X[, "names"] <- paste0("Prot", seq_len(p))
#' group <- rep(c(0, 1), length.out = n)
#' obj <- QFeatures::readQFeatures(X,
#'   quantCols = seq_len(n),
#'   fnames = "names",
#'   name = "datatest"
#' )
#'
#' coldata <- data.frame(
#'   quantCols = paste0("S", seq_len(n)),
#'   Condition = group,
#'   Bio.Rep = as.character(seq_len(n))
#' )
#' rownames(coldata) <- coldata$quantCols
#' SummarizedExperiment::colData(obj) <- coldata
#'
#' ssd_obj <- sanssouci4DT(obj)
#' ss_obj <- sanssouci::fit(ssd_obj,
#'   alpha = 0.5, n_permutations = 100,
#'   setting = "kFWER", method = "lambda-calibration"
#' )
#'
#' volcano_plot(
#'   x = ssd_obj, ref_family_obj = ss_obj,
#'   pval_thr = 0.5, logfc_thr = 0.05
#' )
#' \dontrun{
#' volcano_plot(ss_obj, pval_thr = 0.5, logfc_thr = 0.05, interactive = TRUE)
#' }
#'
volcano_plot.sanssouci4DT <- function(x,
                                      ref_family_obj,
                                      pval_thr = 1,
                                      qval_thr = 1,
                                      logfc_thr = 0,
                                      conditions = NULL,
                                      pal = NULL,
                                      interactive = FALSE, ...) {
  if (missing(x)) {
    stop("'x' is required.")
  }
  sanssouci_object <- x
  p_values <- sanssouci::get_p_values(sanssouci_object)
  fold_changes <- sanssouci::get_fold_changes(sanssouci_object)
  if (is.null(p_values)) {
    stop(
      "'sanssouci_object' has no p-values associated.",
      " ('get_p_values(sanssouci_object)' returns NULL)"
    )
  }
  if (is.null(fold_changes)) {
    stop(
      "'sanssouci_object' has no fold-changes associated.",
      "('get_fold_changes(sanssouci_object)' returns NULL)"
    )
  }
  if (length(p_values) != length(fold_changes)) {
    stop(
      "p-values and fold-changes associated to 'sanssouci_object'",
      "must be of equal length. ('get_p_values(sanssouci_object)' and",
      "'get_fold_changes(sanssouci_object)' are not of equal length)."
    )
  }
  if (!is.numeric(pval_thr)) {
    stop("'pval_thr' must be numeric.")
  }
  if (length(pval_thr) != 1) {
    stop("'pval_thr' must be of length 1.")
  }
  if ((pval_thr < 0) || (pval_thr > 1)) {
    stop("'pval_thr' must be between 0 and 1.")
  }
  if (!is.numeric(qval_thr)) {
    stop("'qval_thr' must be numeric.")
  }
  if (length(qval_thr) != 1) {
    stop("'qval_thr' must be of length 1.")
  }
  if ((qval_thr < 0) || (qval_thr > 1)) {
    stop("'qval_thr' must be between 0 and 1.")
  }
  if (!is.numeric(logfc_thr)) {
    stop("'logfc_thr' must be numeric.")
  }
  if (length(logfc_thr) != 1) {
    stop("'logfc_thr' must be of length 1.")
  }
  if (logfc_thr < 0) {
    stop("'logfc_thr' must be positive.")
  }
  if (!is.logical(interactive)) {
    stop("'interactive' must be logical.")
  }
  if (length(interactive) != 1) {
    stop("'interactive' must be of length 1.")
  }

  if ((pval_thr < 1) && (qval_thr < 1)) {
    warning("Filtering both on p-values and BH-adjusted p-values")
  }

  ### check ref_family_obj
  if (is.null(ref_family_obj)) {
    stop("'ref_family_obj' can not be NULL")
  } else if (!inherits(ref_family_obj, "ref_family_kfwer")) {
    stop("'ref_family_obj' must be a 'ref_family_kfwer' class object.")
  } else if (is.null(sanssouci::get_p_values(ref_family_obj))) {
    stop(
      "'ref_family_object' must contain a vector of p-values in",
      " $p_values and get with get_p_values()."
    )
  } else if (is.null(sanssouci::get_thresholds(ref_family_obj))) {
    stop(
      "'ref_family_object' must contains a vector of thresholds in",
      " $thr and get with get_thresholds."
    )
  }

  if (is.null(pal)) {
    pal <- c(Out = "gray", In = "orange", "white")
  } else if (length(pal) != 2) {
    warning("'pal' must be of length 2. Colors set to default.")
    pal <- c(Out = "gray", In = "orange", "white")
  } else {
    pal <- c(Out = pal[1], In = pal[2], "white")
  }

  p <- volcano_plot(
    x = as.vector(fold_changes),
    p_values = as.vector(p_values),
    thr = sanssouci::get_thresholds(ref_family_obj),
    p_value_bound = sanssouci::get_p_values(ref_family_obj),
    p = pval_thr,
    q = qval_thr,
    r = logfc_thr,
    pch = 20,
    cex = c(2, 2),
    col = pal,
    feature_label = "protein",
    add_signed_selections = FALSE
  )

  if (!is.null(conditions) && length(conditions) == 2) {
    sanssouci_object$contrast_name <- paste(conditions[1], " vs ",
      conditions[2],
      sep = ""
    )
  }

  if (!is.null(sanssouci_object$contrast_name)) {
    p@labels$title <- paste0(sanssouci_object$contrast_name,
      " - ", p@labels$title,
      sep = ""
    )
    p@labels$x <- paste0(p@labels$x, " - ", sanssouci_object$contrast_name,
      sep = ""
    )
  }

  if (interactive) {
    p <- plotly::ggplotly(p, tooltip = "text") |>
      plotly::layout(
        margin = list(t = 60, b = 70)
      )
  }
  return(p)
}
