box::use(
  chk = checkmate,
  data.table[...]
)


#' Make a table of all simulation scenarios
#' 
#' @param n_trt,n_ctrl,n_hist (`numeric()`)\cr
#'   Treatment, control, and historical control group sample sizes.
#' @param mean_funs (`character()`)\cr
#'   Vector of mean function identifiers.
#' @param ate_final (`numeric()`)\cr
#'   Vector of average treatment effect (ATE) values at final visit.
#' @param prob_missing (`numeric()`)\cr
#'   Vector of missing completely at random (MCAR) probabilities.
#' @param mean_diff_hist (`numeric()`)\cr
#'   Mean differences of the historical control group relative to the 
#'   current control group at the final visit.
#'   
#' @export
make_scenarios = function(n_trt, n_ctrl, n_hist,
                          mean_funs = c("lin", "linlog", "quad"),
                          ate_final = c(0, -4),
                          prob_missing = c(0, 0.1),
                          mean_diff_hist = seq(-3, 3, by = 1)) {
  # Make scenario table
  scenarios = CJ(
    # Sample sizes (number of subjects)
    n_trt = n_trt,
    n_ctrl = n_ctrl,
    n_hist = n_hist,
    # Longitudinal mean trajectories
    mean_fun = mean_funs,
    # Treatment effects at final read-out
    ate_final = ate_final,
    # Probability of missingness (MCAR)
    prob_missing = prob_missing,
    # Mean shift of historical control relative to current control at final visit
    mean_diff_hist = mean_diff_hist
  )
  
  # Add identifier
  scenarios[, scenario.id := 1:.N]
  setcolorder(scenarios, neworder = "scenario.id")
  setkey(scenarios, scenario.id)
  
  return(scenarios[])
}


#' Make list of arguments for simulation function
#' 
#' @param scenario (`data.table()`)\cr
#'   A one-row data.table with simulation parameters.
#' @inheritParams mean_funs
#' @inheritParams make_adh_vcov
#' @param labels (`character()`)\cr
#'   A set of unique labels for different (treatment) groups.
#'   
#' @export
make_sim_args = function(scenario,
                         tseq,
                         y0, y_ctrl,
                         sds, base_cors,
                         fun_tjitter,
                         labels = c("trt", "ctrl", "hist")) {
  # Sanity checks
  chk$assert_data_table(scenario, nrows = 1, ncols = 8)
  chk$assert_set_equal(
    colnames(scenario),
    c("scenario.id", "n_trt", "n_ctrl", "n_hist",
      "mean_fun", "ate_final", "prob_missing", "mean_diff_hist")
  )
  chk$assert_number(y0)
  chk$assert_numeric(
    y_ctrl,
    len = if (scenario$mean_fun == "quad") 2 else 1
  )
  chk$assert_numeric(y_ctrl, min.len = 1, max.len = 2)
  chk$assert_character(labels, unique = TRUE)
  # Other arguments get checked by `make_adh_cov()`
  
  # Easy to extract parameters
  li_num_subjects = as.list(scenario[, .(n_trt, n_ctrl, n_hist)])
  prob_missing = scenario$prob_missing
  vcov = make_adh_vcov(tseq, sds, base_cors)
  
  # Obtain/derive objects for constructing mean functions
  time_eval = tseq[length(tseq)]
  y_trt = y_ctrl + scenario$ate_final
  y_hist = y_ctrl + scenario$mean_diff_hist
  
  # For quadratic function, additional adjustments/calculations are needed
  if (scenario$mean_fun == "quad") {
    time_eval = c(mean(tseq), time_eval)
    y_trt[1] = y_trt[1] - sign(scenario$ate_final) * 0.5
    y_hist[1] = y_hist[1] - sign(scenario$mean_diff_hist) * 0.5
  }
  
  # Construct mean functions
  make_fun = get(paste0("make_fun_", scenario$mean_fun))
  fun_ctrl = make_fun(y0, y_ctrl, time_eval)
  fun_trt = make_fun(y0, y_trt, time_eval)
  fun_hist = make_fun(y0, y_hist, time_eval)
  li_fun_mean = list(fun_trt, fun_ctrl, fun_hist)
  
  # Output object
  li_sim_args = list(
    tseq = tseq,
    fun_tjitter = fun_tjitter,
    li_fun_mean = li_fun_mean,
    vcov = vcov,
    li_num_subjects = li_num_subjects,
    prob_missing = prob_missing,
    labels = labels
  )
  
  return(li_sim_args)
}


#' Construct a heterogeneous ante-dependence covariance matrix
#' 
#' @param tseq (`numeric()`)\cr
#'   An ordered numeric vector of time points / visits for which to construct the 
#'   covariance matrix.
#' @param sds (`numeric(length(tseq))`)\cr
#'   A vector of standard deviations for the different time points / visits.
#' @param base_cors (`numeric(length(tseq) - 1)`)\cr
#'   A vector of "base" correlation parameters that define/imply all other 
#'   correlation parameters.
#'   
#' @returns (`matrix()`)\cr
#'   A covariance matrix with number of rows and columns equal to `length(tseq)`.
#' 
#' @export
make_adh_vcov = function(tseq, sds, base_cors) {
  # Sanity checks
  chk$assert_numeric(tseq, lower = 0, sorted = TRUE, unique = TRUE)
  chk$assert_numeric(sds, lower = 0, len = length(tseq))
  chk$assert_numeric(base_cors, lower = -1, upper = 1, len = length(tseq) - 1)
  
  # Diagonal matrix of standard deviations
  mat_sd = diag(sds)
  
  # Correlation matrix
  n = length(tseq)
  mat_cor = diag(1, nrow = n)
  for (i in 1:(n - 1)) {
    mat_cor[i, (i + 1):n] = cumprod(base_cors[i:(n - 1)])
  }
  mat_cor[lower.tri(mat_cor)] = t(mat_cor)[lower.tri(mat_cor)]
  
  # Covariance matrix
  mat_vcov = mat_sd %*% mat_cor %*% mat_sd
  colnames(mat_vcov) = tseq
  rownames(mat_vcov) = tseq
  
  return(mat_vcov)
}


#' Mean trajectory function constructors
#' 
#' @param y0 (`numeric(1)`)\cr
#'   Value of `y` at time 0, i.e. the intercept term.
#' @param y (`numeric()`)\cr
#'   For `make_fun_lin()` and `make_fun_linlog()` a single numeric value of y
#'   at a given time point.
#'   For `make_fun_quad()` a vector of two values corresponding to two 
#'   different time points.
#' @param time (`numeric()`)\cr
#'   Corresponding time points for `y` argument.
#'   Thus, a single numeric value for `make_fun_lin()` and `make_fun_linlog()` 
#'   and two such values for `make_fun_quad()`.
#' 
#' @returns (`function`)\cr
#'   A function that takes as input a numeric vector `x`.
#' 
#' @name mean_funs
NULL

#' @rdname mean_funs
#' @export
make_fun_lin = function(y0, y, time) {
  b0 = y0
  b1 = (y - y0) / time
  f = \(x) b0 + b1 * x
  return(f)
}

#' @rdname mean_funs
#' @export
make_fun_linlog = function(y0, y, time) {
  b0 = y0
  b1 = (y - y0) / log1p(time)
  f = \(x) b0 + b1 * log1p(x)
  return(f)
}

#' @rdname mean_funs
#' @export
make_fun_quad = function(y0, y, time) {
  b0 = y0
  y_tilde = y - y0
  X = cbind(time, time^2)
  b = drop(solve(X, y_tilde))
  f = \(x) b0 + b[1] * x + b[2] * x^2
  return(f)
}
