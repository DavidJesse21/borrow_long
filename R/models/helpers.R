box::use(
  stats[qunif, as.formula, pt, confint],
  chk = checkmate
)


#' Specify inner and outer knot locations
#' 
#' @param x (`numeric()`)\cr
#'   A numeric vector.
#' @param num_inner_knots (`numeric(1)`)\cr
#'   Number of inner knots.
#'   
#' @return (`list()`)\cr
#'   A list with elements `boundary_knots` and `inner_knots`.
#'   
#' @export
make_knot_locations = function(x, num_inner_knots = 1) {
  # Boundary knots: minimum and maximum observation times
  boundary_knots = range(x)
  
  # Probabilities for which quantiles of observation times should be obtained
  p_inner_knots = 1:num_inner_knots / (num_inner_knots + 1)
  
  # Instead of using the empirical quantiles of observation times, we use the uniform
  # distribution to consider the range of unique values, instead.
  # This might be more reasonable to interpolate the whole observation period better.
  inner_knots = qunif(p_inner_knots, min = boundary_knots[1], max = boundary_knots[2])
  
  # Return named list for brms
  out = list(boundary_knots = boundary_knots, inner_knots = inner_knots)
  return(out)
}


#' Obtain full vector of knot locations of a spline
#' 
#' @param x (`matrix()`)\cr
#'   A splines object, e.g. from packages `splines2` or `splines`.
#'   
#' @returns (`numeric()`)\cr
#'   Ordered vector of knot locations.
#'   
#' @export
get_all_knots = function(x) {
  knots = attributes(x)[c("knots", "Boundary.knots")]
  knots = append(knots$Boundary.knots, knots$knots, after = 1)
  return(knots)
}


#' Create a model formula for an MMRM with cLDA parametrisation
#' 
#' @param outcome_var (`character(1)`)\cr
#'   Name of the outcome variable.
#' @param time_var (`character(1)`)\cr
#'   Name of the time/visit variable.
#' @param time_vals (`character()`)\cr
#'   Vector of unique observation times/visits excluding the baseline visit.
#' @param trt_var (`character(1)`)\cr
#'   Name of the treatment variable.
#' @param trt_val (`character(1)` or `numeric(1)`)\cr
#'   Value indicating assignment to the active treatment.
#' @param id_var (`character(1)`)\cr
#'   Name of the variable for identifying trial subjects.
#' @param cov_struct (`character(1)`)\cr
#'   A string that needs to match one of the available covariance structures in `mmrm`.
#'   
#' @returns (`formula`)\cr
#'   A model formula for an MMRM with cLDA parametrisation.
#'   
#' @export
make_mmrm_clda_form = function(outcome_var,
                               time_var, time_vals,
                               trt_var, trt_val,
                               id_var,
                               cov_struct = "us") {
  form1 = sprintf("%s ~ 1 + %s +", outcome_var, time_var)
  form2 = sprintf('I((%s == "%s") & (%s == "%s"))', trt_var, trt_val, time_var, time_vals) |>
    paste(collapse = " + ")
  form3 = sprintf("+ %s(%s | %s)", cov_struct, time_var, id_var)
  
  form = as.formula(paste(form1, form2, form3))
  
  return(form)
}


#' Summarise an MMRM object
#' 
#' @description
#' Extracts the point estimates, standard errors, confidence intervals, and the (unadjusted) 
#' p-values for a specific set of parameters/coefficients of interest.
#' 
#' @param m (`mmrm`)\cr
#'   An MMRM model.
#' @param ci_level (`numeric(1)`)\cr
#'   The confidence level (passed to `level` argument of `stats::confint()`).
#' @param h0 (`character(1)`)\cr
#'   A string to indicate for which hypothesis to calculate the p-value.
#'   `"="` for testing H0: b = 0, `"<="` for testing H0: b <= 0, or `">="` for testing H0: b >= 0.
#' @param coefs (`numeric()`)\cr
#'   Integer(ish) vector to specify the coefficients for which to obtain summaries.
#'   
#' @returns (`matrix(nrow = length(coefs), ncol = 5)`)\cr
#'   A matrix with the summary statistics of each coefficient.
#'   
#' @export
summarise_mmrm = function(m, ci_level = 0.95, h0 = "=", coefs) {
  chk$assert_class(m, "mmrm")
  chk$assert_number(ci_level, lower = 0, upper = 1)
  chk$assert_choice(h0, c("=", "<=", ">="))
  chk$assert_integerish(coefs, lower = 1, upper = length(m$beta_est), unique = TRUE)
  
  coef_stats = summary(m)[["coefficients"]][coefs, , drop = FALSE]
  est_se = coef_stats[, 1:2, drop = FALSE]
  pval = compute_pval(coef_stats[, "t value"], coef_stats[, "df"], h0 = h0)
  ci = confint(m, parm = coefs, level = ci_level)
  
  out = cbind(est_se, ci, pval)
  colnames(out) = c("est", "se", "ci_lower", "ci_upper", "pval")
  
  return(out)
}

#' Helper function to compute p-value(s) for an MMRM
compute_pval = function(t_stat, df, h0 = "=") {
  pval = switch(
    h0,
    # H0: b = 0
    "=" = 2 * pt(abs(t_stat), df = df, lower.tail = FALSE),
    # H0: b <= 0
    "<=" = pt(t_stat, df = df, lower.tail = FALSE),
    # H0: b >= 0
    ">=" = pt(t_stat, df = df, lower.tail = TRUE)
  )
  
  return(pval)
}
