test_that("Unit test for volcano_plot", {
  n <- 20
  p <- 32
  Y <- matrix(rnorm(n * p), ncol = n)
  group <- rep(c(1, 0), length.out = n)
  ss_obj <- new_sanssouci_data(Y = Y, X = group)
  ss_obj <- as.sanssouci4DT(ss_obj)
  ss_obj_fit <- fit_kfwer(ss_obj, alpha = 0.5, n_permutations = 100,
                          method = "lambda-calibration")
  
  res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05
  )
  resplotly <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05,
    interactive = TRUE
  )
  
  # tester si la sortie est du bon format
  expect_s3_class(res, "ggplot")
  expect_s3_class(resplotly, "plotly")
  
  # tester si il y a des erreurs en entrée
  ss_obj_fit_nopval <- ss_obj_fit
  ss_obj_fit_nopval$p_values <- NULL
  expect_error(res <- volcano_plot(
    x = ss_obj,
    ref_family_obj = ss_obj_fit_nopval,
    pval_thr = 0.5,
    logfc_thr = 0.05
  ), regexp = "must contain a vector of p-values"
  )
  
  # tester si il y a des erreurs en entrée
  ss_obj_nopval <- ss_obj
  ss_obj_nopval$p_values <- NULL
  expect_error(res <- volcano_plot(
    x = ss_obj_nopval,
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05
  ), regexp = "has no p-values associated."
  )
  
  ss_obj_noFC <- ss_obj
  ss_obj_noFC$estimates <- NULL
  expect_error(res <- volcano_plot(
    x = ss_obj_noFC,
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05
  ), regexp = "has no fold-changes associated")
  
  
  ss_obj_noteq <- ss_obj
  ss_obj_noteq$estimates <- ss_obj_noteq$estimates[-1]
  expect_error(res <- volcano_plot(
    x = ss_obj_noteq,
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05
  ), regexp = "must be of equal length.")
  
  expect_error(res <- volcano_plot(
    pval_thr = 0.5,
    logfc_thr = 0.05
  ))
  expect_error(res <- volcano_plot.sanssouci4DT())
  expect_error(res <- volcano_plot.sanssouci4DT(
    x = matrix(2),
    pval_thr = 0.5,
    logfc_thr = 0.05
  ))
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = "0.5",
    logfc_thr = 0.05
  ), regexp = "'pval_thr' must be numeric")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = c(0.5, 1),
    logfc_thr = 0.05
  ), regexp = "'pval_thr' must be of length 1")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 1.5,
    logfc_thr = 0.05
  ), "'pval_thr' must be between 0 and 1.")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = -0.5,
    logfc_thr = 0.05
  ), regexp = "'pval_thr' must be between 0 and 1.")
  
  ## trest qval_thr parameter
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    qval_thr = "0.5",
    logfc_thr = 0.05
  ), regexp = "'qval_thr' must be numeric")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    qval_thr = c(0.5, 1),
    logfc_thr = 0.05
  ), regexp = "'qval_thr' must be of length 1")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    qval_thr = 1.5,
    logfc_thr = 0.05
  ), "'qval_thr' must be between 0 and 1")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    qval_thr = -0.5,
    logfc_thr = 0.05
  ), "'qval_thr' must be between 0 and 1")
  
  ## test logfc_thr parameter
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = "0.05"
  ), "'logfc_thr' must be numeric")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = c(0.05, 1)
  ), "'logfc_thr' must be of length 1")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = -0.05
  ), regexp = "'logfc_thr' must be positive.")
  expect_warning(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    qval_thr = 0.5,
    logfc_thr = 0.05
  ), regexp = "Filtering both on p-values and BH-adjusted p-values")
  
  ## test interactive
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05,
    interactive = "test"
  ), regexp = "'interactive' must be logical.")
  expect_error(res <- volcano_plot(
    x = ss_obj, 
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05,
    interactive = c(TRUE, TRUE)
  ), regexp = "'interactive' must be of length 1.")
})

test_that("Fonctional test for volcano_plot", {
  n <- 20
  p <- 32
  Y <- matrix(rnorm(n * p), ncol = n)
  group <- rep(c(1, 0), length.out = n)
  ss_obj <- new_sanssouci_data(Y = Y, X = group)
  ss_obj <- as.sanssouci4DT(ss_obj)
  ss_obj_fit <- fit_kfwer(ss_obj, alpha = 0.5, method = "Simes")
  
  pval <- as.vector(get_p_values(ss_obj))
  logFC <- as.vector(get_fold_changes(ss_obj))
  S <- which((pval < 0.5) & abs(logFC) > 0.05)
  PHB <- predict(ss_obj_fit, selection = S)
  
  res <- volcano_plot(
    x = ss_obj,
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05,
    condition = c("group1", "group0"),
    pal = c("red", "blue")
  )
  
  
  expect_equal(
    res@labels$title,
    paste("group1_vs_group0 - ",
          length(S),
          " proteins selected\nAt least ",
          PHB[["TP"]],
          " true positive",
          ifelse(PHB[["TP"]] == 1, "", "s"),
          " (FDP \u2264 ",
          sprintf("%.2f", PHB[["FDP"]]),
          ")",
          sep = ""
    )
  )
  expect_equal(res@labels$x, "Fold change (log scale)")
  expect_equal(res@labels$y, "p-values (-log10 scale)")
  
  point_idx <- which(
    sapply(
      res$layers,
      function(x) inherits(x$geom, "GeomPoint")
    )
  )
  
  point_data <- ggplot_build(res)$data[[point_idx]]
  
  expect_equal(
    sort(unique(point_data$colour)),
    sort(c("red", "blue"))
  )
  
  ####### error in condition
  expect_warning(
    res <- volcano_plot(
      x = ss_obj,
      ref_family_obj = ss_obj_fit,
      pval_thr = 0.5,
      logfc_thr = 0.05,
      conditions = c(
        "group1", "group0",
        "fake_group"
      ),
      pal = c("red", "blue")
    ),
    regexp = "'conditions' must be of length 2. No title added."
  )
  
  
  expect_equal(
    res@labels$title,
    paste(
      length(S),
      " proteins selected\nAt least ",
      PHB[["TP"]],
      " true positive",
      ifelse(PHB[["TP"]] == 1, "", "s"),
      " (FDP \u2264 ",
      sprintf("%.2f", PHB[["FDP"]]),
      ")",
      sep = ""
    )
  )
  expect_equal(res@labels$x, "Fold change (log scale)")
  expect_equal(res@labels$y, ("p-values (-log10 scale)"))
  
  point_idx <- which(
    sapply(
      res$layers,
      function(x) inherits(x$geom, "GeomPoint")
    )
  )
  
  point_data <- ggplot_build(res)$data[[point_idx]]
  
  expect_equal(
    sort(unique(point_data$colour)),
    sort(c("red", "blue"))
  )
  
  ####### error in color palette
  expect_warning(res <- volcano_plot(
    x = ss_obj,
    ref_family_obj = ss_obj_fit,
    pval_thr = 0.5,
    logfc_thr = 0.05,
    conditions = c("group1", "group0"),
    pal = c("red", "blue", "grey")
  ))
  
  
  expect_equal(
    res@labels$title,
    paste("group1_vs_group0 - ",
          length(S),
          " proteins selected\nAt least ",
          PHB[["TP"]],
          " true positive",
          ifelse(PHB[["TP"]] == 1, "", "s"),
          " (FDP \u2264 ",
          sprintf("%.2f", PHB[["FDP"]]),
          ")",
          sep = ""
    )
  )
  expect_equal(res@labels$x, "Fold change (log scale)")
  expect_equal(res@labels$y, "p-values (-log10 scale)")
  
  point_idx <- which(
    sapply(
      res$layers,
      function(x) inherits(x$geom, "GeomPoint")
    )
  )
  
  point_data <- ggplot_build(res)$data[[point_idx]]
  
  expect_equal(
    sort(unique(point_data$colour)),
    sort(c("orange", "gray"))
  )
})
