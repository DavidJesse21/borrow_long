box::use(
  chk = checkmate
)


#' Construct priors for Stan programs
#' 
#' 
#' @param name (`character(1)`)\cr
#'   Name of the coefficient or group of coefficients for which the prior
#'   should be used.
#' @param mus (`numeric()`)\cr
#'   Location parameter(s) of the distribution.
#' @param sigmas (`numeric()`)\cr
#'   Scale parameter(s) of the distribution.
#' @param nus (`numeric()`)\cr
#'   Shape parameter (degrees of freedom) for student-t distribution.
#' @param digits (`numeric(1)`)\cr
#'   Number of decimal places used for parameters of the prior.
#'   
#' @return (`character(1)`)\
#'   A named string (character vector of length 1).
#'   The string itself is a prior distribution statement as used in Stan.
#'   The name refers to the parameter or vector of parameters for which the 
#'   prior should be applied.
#'   
#' @name make_prior
NULL


#' @rdname make_prior
#' @export
make_prior_normal = function(name, mus, sigmas, digits = 2) {
  chk$assert_string(name)
  chk$assert_numeric(mus, min.len = 1, finite = TRUE)
  chk$assert_numeric(sigmas, min.len = 1, lower = 0, finite = TRUE)
  if (length(mus) > 1 && length(sigmas) > 1) {
    chk$assert_true(length(mus) == length(sigmas))
  }
  chk$assert_int(digits, lower = 1)
  
  mus = format_prior_params(mus, digits)
  sigmas = format_prior_params(sigmas, digits)
  prior = sprintf("normal(%s, %s)", mus, sigmas)
  names(prior) = name
  
  return(prior)
}


#' @rdname make_prior
#' @export
make_prior_student_t = function(name, nus, mus, sigmas, digits = 2) {
  chk$assert_string(name)
  chk$assert_numeric(nus, min.len = 1, lower = 1, finite = TRUE)
  chk$assert_numeric(mus, min.len = 1, finite = TRUE)
  chk$assert_numeric(sigmas, min.len = 1, lower = 0, finite = TRUE)
  
  len_params = vapply(list(nus, mus, sigmas), length, integer(1))
  chk$assert_true(length(unique(len_params)) <= 2)
  
  nus = format_prior_params(nus, digits)
  mus = format_prior_params(mus, digits)
  sigmas = format_prior_params(sigmas, digits)
  prior = sprintf("student_t(%s, %s, %s)", nus, mus, sigmas)
  names(prior) = name
  
  return(prior)
}


# Internal helper function for `make_prior_()` functions
format_prior_params = function(x, digits = 2) {
  x = round(x, digits)
  
  if (length(x) == 1L) {
    out = as.character(x)
  } else {
    out = sprintf("[%s]'", paste0(x, collapse = ", "))
  }
  
  return(out)
}


#' Construct a list of priors
#' 
#' @description
#' This function simply collects a number of prior distributions and organizes them in a named list.
#' This structure is useful because it is used for the cLDA models.
#' 
#' @param ... (`character(1)`)\cr
#'   A named string (character vector of length 1).
#'   Should be of the same format as objects returned by the `make_prior_()` functions.
#'   
#' @returns (`list()`)\cr
#'   A named list of prior distributions with the names being the parameter or vector 
#'   of parameters for which the respective prior should be applied.
#'
#' @export
make_prior_list = function(...) {
  li_args = list(...)
  
  for (x in li_args) {
    chk$assert_string(x)
    chk$assert_string(names(x))
  }
  
  prior_list = as.list(do.call(c, li_args))
  # Make sure there parameter names are unique
  chk$assert_character(names(prior_list), unique = TRUE)
  
  return(prior_list)
}


#' Construct a list of default priors for a splines cLDA model
#' 
#' @param mean_baseline (`numeric(1)`)\cr
#'   Assumed mean value at baseline/time 0.
#' @param mean_final (`numeric(1)`)\cr
#'   Assumed mean value at final visit.
#' @param sigma_final (`numeric(1)`)\cr
#'   Assumed standard deviation of the outcome at the final visit.
#' @param num_inner_knots (`numeric(1)`)\cr
#'   Number of inner knots.
#'   
#' @returns (`list()`)\cr
#'   A named list with default priors as returned by `make_prior_list()`.
#'   
#' @export
make_default_priors = function(mean_baseline,
                               mean_final,
                               sigma_final,
                               num_inner_knots = 2) {
  make_prior_list(
    make_prior_normal("b_intercept", mean_baseline, sigma_final / sqrt(2)),
    make_prior_normal(
      "b_ref",
      seq(0, mean_final - mean_baseline, length.out = num_inner_knots + 2)[-1],
      sigma_final
    ),
    make_prior_normal(
      "b_trt", 0,
      sigma_final / sqrt(seq(2, 1, length.out = num_inner_knots + 2)[-1])
    ),
    make_prior_normal("sd_err", 0, sigma_final),
    make_prior_normal("sd_u", 0, sigma_final),
    c(L_u = "lkj_corr_cholesky(1)")
  )
}
