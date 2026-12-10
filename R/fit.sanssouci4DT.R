#' Fit Joint Error Rate Controlling Reference Family
#'
#' @param object An object of class `sanssouci4DT`.
#' @param alpha A numeric value in `[0,1]`, the target (JER) risk.
#' @param method A character value, the method used to obtain JER control for a
#' given setting:
#'
#'   - `"Simes"`: the Simes reference family (Goeman and Solari, 2011)
#'
#'   - (default) `"lambda-calibration"`: calibration method of Blanchard
#'    et al. (2020).
#' see [sanssouci::fit_kfwer] for more details.
#' @param n_permutations An integer value, the number of permutations to be
#'   performed for lambda-calibration. See [recommendation_n_permutations] for
#'   suggest value.
#' @param max_step_down A numeric value, the maximum number of steps down to
#'   perform. Defaults to 10 (but the algorithm generally converges in 1 or 2
#'   steps).
#' @param setting A character value, the considered setting for joint
#'  k-Family-Wise Error Rate control (Blanchard et al. 2020)
#' For now only the values "kFWER" and NULL are available implying using 
#' [sanssouci::fit_kfwer].
#' @param ... not used.
#'
#' @references Blanchard, G., Neuvial, P., & Roquain, E. (2020).
#' Post hoc confidence bounds on false positives using reference families.
#' Annals of Statistics, 48(3), 1281-1303.
#' @references Enjalbert-Courrech, N. & Neuvial, P. (2022). Powerful and
#' interpretable control of false discoveries in two-group differential
#' expression studies. Bioinformatics. doi: 10.1093/bioinformatcs/btac693
#'
#' @return An object of class `ref_family_kfwer`.
#' See [fit_kfwer.sanssouci_data] for more details.
#'
#' @export
#' 
#' @importFrom generics fit
#'
#' @examples
#' library(sanssouci)
#' n <- 20
#' p <- 32
#' X <- as.data.frame(matrix(rnorm(n * p), ncol = n))
#' colnames(X) <- paste0("S", seq_len(n))
#' X[, "names"] <- paste0("Prot", seq_len(p))
#' group <- rep(c(1, 0), length.out = n)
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
#' ss_obj <- fit(ssd_obj, alpha = 0.5, n_permutations = 10)
fit.sanssouci4DT <- function(object, alpha,
                             n_permutations = NULL,
                             method = c(NULL, "lambda-calibration", "Simes"),
                             max_step_down = 10, 
                             setting = "kFWER", ...) {
  # check parameters
  method <- match.arg(method)
  
  ## Check setting
  if(setting != "kFWER"){
    warning("For now, only the kFWER setting is available with this analysis.",
            "We set 'setting' to kFWER.")
    setting <- "kFWER"
  }
  
  ## Checking method, n_permutations and template according to recommendation
  groups <- object$groups
  test_fun_name <- sanssouci::get_test_fun_name(object)
  
  if(test_fun_name == "rowLimmaTest"){
    if(is.null(n_permutations)){
      n_permutations <- 0
      method <- "Simes"
    } else {
      if(n_permutations > 0){
      warning("With the rowLimmaTest function, we do not provide any ",
           " statistical guarantees when using the lambda-calibration method ",
           "with ", n_permutations, " permutations.", 
           " Please exercise caution when interpreting the results.")
      method <- "lambda-calibration"
      } else {
        method <- "Simes"
      }
    }
  } else {
    if(is.null(n_permutations)){
      n_permutations <- recommendation_n_permutations(groups = groups)
    }
    
    if(n_permutations == 0) {
      method <- "Simes"
    } else {
      method <- "lambda-calibration"
    }
  }
  
  #### for now we manually fix template to Simes 
  template <- "Simes"
  
  
  ## check adapt
  adapt <- FALSE
  
  ## check step_down
  if(max_step_down == 0) {
    step_down <- FALSE
    # message("step_down is set to FALSE.")
  } else if (max_step_down > 0) {
    step_down <- TRUE
    # message("step_down is set to TRUE.")
  } else {
    stop("Please provide a positive max_step_down.")
  }
  
  
  # cal the method fit for the next object class (here, sanssouci_data)
  res <- NextMethod(object, alpha = alpha, setting = setting, 
                    method = method, n_permutations = n_permutations, 
                    adapt = adapt, step_down = step_down,
                    max_step_down = max_step_down)
  return(res)
  
}