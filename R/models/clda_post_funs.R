box::use(
  chk = checkmate,
  stats[predict, sd, quantile, model.matrix, na.omit],
  data.table[...],
  utils[combn]
)


#' Functions for extracting and summarising relevant posterior draws of cLDA models
#' 
#' @param mcmc (`CmdStanMCMC`)\cr
#'   A `CmdStanMCMC` object obtained from fitting/sampling a cLDA model.
#' @param model (`CldaSplineModel` or `CldaSplineRobmixModel`)\cr
#'   A cLDA model object.
#' @param tseq (`numeric()`)\cr
#'   A numeric vector of time points for which to evaluate the functions.
#'   Must be >0 and in ascending order.
#' @param trt_labels (`character(2)`)\cr
#'   A vector providing labels for the control and treatment group in that order.
#' @param draws_fit (`draws_clda_fit`)\cr
#'   An object returned by `get_draws_fit()`.
#' @param draws_ate (`draws_clda_ate`)\cr
#'   An object returned by `get_draws_ate()`.
#' @param draws_vcov (`draws_clda_effects_vcov`)\cr
#'   An array returned by `get_draws_vcov_subject_effects()`.
#' @param fun_smry (`function`) \cr
#'   A function that returns a named numeric vector.
#' @param (`as_data_table`)\cr
#'   Whether to return/format output as a `data.table`.
#' @param x (`numeric()`)\cr
#'   A numeric vector.
#' 
#' @name clda_post_funs
NULL


#' @rdname clda_post_funs
#' @export
get_draws_fit = function(mcmc, model, tseq, trt_labels = c("ctrl", "trt")) {
  # Sanity checks
  chk$assert_class(mcmc, c("CmdStanMCMC", "CmdStanFit", "R6"))
  assert_clda(model)
  chk$assert_numeric(tseq, lower = 0, sorted = TRUE)
  chk$assert_character(trt_labels, len = 2)
  
  # Prepare design matrices
  if (is.null(model$spline)) {
    x_ctrl = cbind(1, tseq)
    x_trt = cbind(x_ctrl, tseq)
  } else {
    x_spline = predict(model$spline, tseq)
    x_ctrl = cbind(1, x_spline)
    x_trt = cbind(x_ctrl, x_spline)
  }
  
  # Obtain posterior draws of longitudinal trajectories
  draws_ctrl = mcmc$draws(variables = c("b_intercept", "b_ref"), format = "matrix") %*%
    t(x_ctrl)
  draws_trt = mcmc$draws(variables = c("b_intercept", "b_ref", "b_trt"), format = "matrix") %*%
    t(x_trt)
  
  # Prepare output object
  out = list(draws_ctrl, draws_trt)
  out = lapply(out, function(x) {
    colnames(x) = tseq
    return(x)
  })
  names(out) = trt_labels
  class(out) = "draws_clda_fit"
  
  return(out)
}


#' @rdname clda_post_funs
#' @export
summarise_draws_fit = function(draws_fit, fun_smry = smry) {
  # Sanity checks
  chk$assert_class(draws_fit, "draws_clda_fit")
  chk$assert_function(fun_smry)
  
  # Summary and organisation of results
  dt_out = lapply(names(draws_fit), function(i) {
    dt = as.data.table(t(apply(draws_fit[[i]], 2, fun_smry)))
    dt[, `:=` (time = as.numeric(colnames(draws_fit[[i]])),
               trt = i)]
    return(dt[])
  }) |>
    rbindlist()
  setcolorder(dt_out, neworder = c("time", "trt"))
  
  return(dt_out[])
}


#' @rdname clda_post_funs
#' @export
get_draws_ate = function(mcmc, model, tseq) {
  # Sanity checks
  chk$assert_class(mcmc, c("CmdStanMCMC", "CmdStanFit", "R6"))
  assert_clda(model)
  chk$assert_numeric(tseq, lower = 0, sorted = TRUE)
  
  # Prepare design matrix
  if (is.null(model$spline)) {
    x = matrix(tseq)
  } else {
    x = predict(model$spline, tseq)
  }
  
  # Obtain posterior draws of average treatment effect
  draws_ate = mcmc$draws(variables = "b_trt", format = "matrix")
  draws_ate = draws_ate %*% t(x)
  
  # Prepare output object
  colnames(draws_ate) = tseq
  class(draws_ate) = c("draws_clda_ate", class(draws_ate))
  
  return(draws_ate)
}


#' @rdname clda_post_funs
#' @export
summarise_draws_ate = function(draws_ate, fun_smry = smry) {
  # Sanity checks
  chk$assert_class(draws_ate, "draws_clda_ate")
  chk$assert_function(fun_smry)
  
  # Summary and organisation of results
  dt_out = as.data.table(t(apply(draws_ate, 2, fun_smry)))
  dt_out[, time := as.numeric(colnames(draws_ate))]
  setcolorder(dt_out, new = "time")
  
  return(dt_out[])
}


#' @rdname clda_post_funs
#' @export
get_draws_vcov_subject_effects = function(mcmc, model) {
  # Sanity checks
  chk$assert_class(mcmc, c("CmdStanMCMC", "CmdStanFit", "R6"))
  assert_clda(model)
  
  # Number of subject-specific effects
  n_effects = ncol(model.matrix(model$re_formula, model$data[1, ]))
  
  # Obtain draws of standard deviations and correlations
  draws_sd_cor = mcmc$draws(variables = c("sd_u", "cor_u"), format = "matrix")
  
  # Obtain draws of covariance matrix of subject-specific effects
  draws_vcov = vapply(
    1:nrow(draws_sd_cor),
    \(i) get_one_draw_vcov_subject_effects(draws_sd_cor[i, , drop = TRUE]),
    matrix(NA_real_, nrow = n_effects, ncol = n_effects)
  )
  
  # Prepare output object
  class(draws_vcov) = c("draws_clda_effects_vcov", class(draws_vcov))
  
  return(draws_vcov)
}

#' Helper function for `get_draws_vcov_subject_effects()`
get_one_draw_vcov_subject_effects = function(x) {
  mat_sd = diag(x[grep("^sd_u", names(x))])
  
  x_cor = x[grep("^cor_u", names(x))]
  mat_cor = diag(1, nrow(mat_sd))
  cor_mapping = combn(1:nrow(mat_sd), 2)[2:1, ]
  cor_mapping = cor_mapping[, order(cor_mapping[1, ])]
  for (j in 1:ncol(cor_mapping)) {
    mat_cor[cor_mapping[1, j], cor_mapping[2, j]] = x_cor[[sprintf("cor_u[%d]", j)]]
  }
  mat_cor[upper.tri(mat_cor)] = t(mat_cor)[upper.tri(mat_cor)]
  
  mat_vcov = mat_sd %*% mat_cor %*% mat_sd
  
  return(mat_vcov)
}


#' @rdname clda_post_funs
#' @export
summarise_draws_vcov_subject_effects = function(draws_vcov, fun_smry = mean) {
  # Sanity checks
  chk$assert_class(draws_vcov, "draws_clda_effects_vcov")
  chk$assert_function(fun_smry)
  
  # Summary of draws
  # Note: `fun_smry` should be a function that returns a scalar only in this case
  out = apply(draws_vcov, 1:2, fun_smry)
  
  return(out)
}


#' @rdname clda_post_funs
#' @export
summarise_draws_resid_sd = function(mcmc, fun_smry = mean, variance = FALSE) {
  # Sanity checks
  chk$assert_class(mcmc, c("CmdStanMCMC", "CmdStanFit", "R6"))
  chk$assert_function(fun_smry)
  
  # Modify `fun_smry` for summaries of variance instead of standard deviation
  if (variance) {
    old_fun = fun_smry
    fun_smry = function(x) {
      x = x^2
      old_fun(x)
    }
  }
  
  # Summary
  out = mcmc$summary(variables = "sd_err", fun_smry)
  
  return(out)
}


#' @rdname clda_post_funs
#' @export
summarise_draws_vcov_visits = function(mcmc, model,
                                       tseq, fun_smry = mean,
                                       as_data_table = FALSE) {
  # Sanity checks
  chk$assert_numeric(tseq, lower = 0, sorted = TRUE)
  chk$assert_flag(as_data_table)
  # Other checks are performed by functions called below
  
  vcov_resid = diag(
    summarise_draws_resid_sd(mcmc, fun_smry, variance = TRUE)[[2]],
    length(tseq)
  )
  
  vcov_effects = get_draws_vcov_subject_effects(mcmc, model) |>
    summarise_draws_vcov_subject_effects(fun_smry)
  
  mat_tseq = model.matrix(
    model$re_formula,
    setnames(data.table(tseq), new = model$vars$time)
  )
  
  vcov_visits = vcov_resid + (mat_tseq %*% vcov_effects %*% t(mat_tseq))
  colnames(vcov_visits) = tseq
  rownames(vcov_visits) = tseq
  
  if (as_data_table) {
    vcov_visits[lower.tri(vcov_visits)] = NA_real_
    class(vcov_visits) = "table"
    dt_vcov_visits = na.omit(as.data.table(vcov_visits))
    setnames(dt_vcov_visits, new = c("visit1", "visit2", "cov"))
    dt_vcov_visits[, `:=`(visit1 = as.numeric(visit1),
                          visit2 = as.numeric(visit2))]
    setorder(dt_vcov_visits, visit1)
    return(dt_vcov_visits[])
  } else {
    return(vcov_visits)
  }
}


#' @rdname clda_post_funs
#' @export
smry = function(x) {
  mu = mean(x)
  std = sd(x)
  quants = quantile(x, probs = c(0.025, 0.975))
  
  out = c(mu, std, quants)
  names(out) = c("mean", "sd", "q025", "q975")
  
  return(out)
}


#' Check/assert that `x` is a cLDA model
checkClda = function(x) {
  check1 = chk$test_class(x, c("CldaSplineModel", "R6"))
  check2 = chk$test_class(x, c("CldaSplineRobmixModel", "R6"))
  res = check1 || check2
  
  if (isFALSE(res)) {
    return("Must inherit from class 'CldaSplineModel' or 'CldaSplineRobmixModel'")
  } else {
    return(TRUE)
  }
}

assert_clda = chk$makeAssertionFunction(checkClda)
