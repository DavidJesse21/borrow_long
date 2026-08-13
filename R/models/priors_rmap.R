box::use(
  chk = checkmate,
  stats[rnorm, sd],
  MASS[fitdistr],
  data.table[...]
)


#' Derive half-normal distribution priors for heterogeneity parameters 
#' (between-trial standard deviations) in a meta-analytic setting
#' 
#' @param sds_within (`numeric()`)\cr
#'   Assumed or estimated within-trial standard deviations for the endpoint of interest.
#' @param ratios_between_within (`numeric()`)\cr
#'   Assumed/anticipated ratio of the between-trial standard deviations and the 
#'   within-trial standard deviations.
#'   Must either match the length of `sds_within` or a single value can be used 
#'   for all elements thereof.
#' @param param_names (`character(length(sds_within))`)\cr
#'   A vector of parameter names used for the elements of `sds_within`.
#'   
#' @returns (`list()`)\cr
#'   A list with 4 elements:
#'   * `dist`: Name of the distribution as string (always "Half-Normal")
#'   * `scale`: Scale parameters of prior distributions
#'   * `mean`: Expectations of prior distributions
#'   * `stan`: Priors as a string that could be used for a Stan program (tilde notation)
#'   
#' @references
#' Neuenschwander, B., Capkun-Niggli, G., Branson, M., & Spiegelhalter, D. J. (2010).
#' Summarizing historical information on controls in clinical trials. Clinical Trials, 7(1), 5–18.
#' https://doi.org/10.1177/1740774509356002
#' 
#' https://opensource.nibr.com/bamdd/src/02a_meta_analysis.html
#'  
#' @export
derive_heterogeneity_priors = function(sds_within,
                                       ratios_between_within,
                                       param_names,
                                       digits = NULL) {
  chk$assert_numeric(sds_within, lower = 0, finite = TRUE, min.len = 1)
  chk$assert_numeric(ratios_between_within, lower = 0, finite = TRUE, min.len = 1)
  chk$assert_character(param_names, len = length(sds_within))
  chk$assert_int(digits, lower = 0, null.ok = TRUE)
  
  # We can either use a single ratio used for all variables or we must supply 
  # as many values for the ratio as there are sd parameters.
  num_params = length(sds_within)
  chk$assert_true(length(ratios_between_within) %in% c(1, num_params))
  
  # Do the computation/derivation
  sds_between = sds_within * ratios_between_within
  scales_hn = sqrt(pi / 2) * sds_between
  
  # Digit formatting
  if (!is.null(digits)) {
    sds_between = round(sds_between, digits)
    scales_hn = round(scales_hn, digits)
  }
  
  # Name objects
  names(sds_between) = param_names
  names(scales_hn) = param_names
  
  # Prior distribution statements as in Stan
  priors_stan = sprintf("normal(0, %s)", scales_hn)
  names(priors_stan) = param_names
  
  # Output object
  priors = list(
    dist = "Half-Normal",
    scale = scales_hn,
    mean = sds_between,
    stan = priors_stan
  )
  class(priors) = "priors_between"
  
  return(priors)
}


#' Produce (posterior) draws of a meta-analytic predictive prior
#' 
#' @description
#' This function combines posterior draws of some parameters of interest with draws of 
#' a second random variable reflecting random between-trial variation.
#' Together, these produce a "meta-analytic predictive distribution" of the parameters 
#' of interest.
#' 
#' @param draws (`matrix()`)\cr
#'   A `draws_matrix` object for the parameters of interest.
#' @param priors_between (`list()`)\cr
#'   A `priors_between` object as returned by `derive_heterogeneity_priors()`.
#'   
#' @returns (`matrix()`)\cr
#'   A `draws_matrix` object with additional class `draws_map`.
#' 
#' @export
make_map_draws = function(draws, priors_between) {
  chk$assert_class(draws, "draws_matrix")
  chk$assert_class(priors_between, "priors_between")
  chk$assert_true(all.equal(colnames(draws), names(priors_between$scale)))
  
  for (j in colnames(draws)) {
    u = rnorm_sd_mix(nrow(draws), scale_hn = priors_between$scale[[j]])
    draws[, j] = draws[, j] + u
  }
  
  class(draws) = c("draws_map", class(draws))
  
  return(draws)
}


#' Sample from a normal scale-mixture distribution
#' 
#' @param n (`numeric(1)`)\cr
#'   Number of samples to draws.
#' @param mean (`numeric(1)`)\cr
#'   Mean of the distribution.
#' @param scale_hn (`numeric(1)`)\cr
#'   Scale parameter of half-normal distribution from which standard deviations 
#'   get sampled.
#'   
#' @returns (`numeric(n)`)\cr
#'   Random samples from a normal scale-mixture distribution.
#'   
#' @export
rnorm_sd_mix = function(n, scale_hn, mean = 0) {
  chk$assert_count(n, positive = TRUE)
  chk$assert_number(mean, finite = TRUE)
  chk$assert_number(scale_hn, lower = 0, finite = TRUE)
  
  sds = rhalfnorm(n, scale_hn)
  x = rnorm(n, mean, sds)
  
  return(x)
}


#' Sample from a half-normal distribution (with location set to 0)
rhalfnorm = function(n, scale) {
  abs(rnorm(n, mean = 0, sd = scale))
}


#' Fit a student-t distribution to draws/samples of a MAP prior
#' 
#' @param draws_map (`matrix()`)\cr
#'   A `draws_matrix` object.
#'   Should be obtained by calling `make_map_draws()`.
#'   
#' @returns (`data.table()`)\cr
#'   A data.table with one row for each parameter and the columns representing the 
#'   estimated parameters of the student-t distribution.
#'   
#' @export
fit_map_student_t = function(draws_map) {
  chk$assert_class(draws_map, "draws_map")
  
  dt_map = lapply(colnames(draws_map), function(j) {
    x = draws_map[, j, drop = TRUE]
    fit = fitdistr(
      x, "t",
      start = list(m = mean(x), s = sd(x), df = 7),
      lower = c(-Inf, 0.001, 2)
    )
    dt_fit = as.list(fit$estimate)
    setDT(dt_fit)
    dt_fit[, variable := j]
    return(dt_fit)
  })
  
  dt_map = rbindlist(dt_map)
  setcolorder(dt_map, neworder = "variable")
  setnames(dt_map, old = c("m", "s", "df"), new = c("mu", "sigma_inf", "nu_inf"))
  
  class(dt_map) = c("map_student_t", class(dt_map))
  
  return(dt_map[])
}


#' Robustify a MAP prior approximated by a student-t distribution
#' 
#' @param x (`map_student_t`)\cr
#'   A MAP prior as returned by `fit_map_student_t()`.
#' @param w_inf (`numeric()`)\cr
#'   Weights for the informative components.
#' @param sigma_rob (`numeric()`)\cr
#'   Scale parameters of the robust components.
#' @param nu_rob (`numeric()`)\cr
#'   Shape parameters / degrees of freedom for the robust components.
#'   
#' @returns (`data.table()`)\cr
#'   An object similar to the one returned by `fit_map_student_t()` but with additional columns
#'   `sigma_rob` and `nu_rob` for the parameters for the robust components.
#' 
#' @details
#' The intention is to obtain a robust mixture prior with an informative component that 
#' is represented by a student-t distribution and a "robust" component that is also 
#' represented by a student-t distribution.
#' However, it is possible to obtain other variations as well.
#' By setting `sigma_rob = 0` one can obtain the non-robustified MAP prior.
#' By setting `nu_rob = Inf` one can use a normal distribution for the robust component 
#' instead of a student-t distribution.
#'   
#' @export
robustify_student_t = function(x, w_inf, sigma_rob, nu_rob) {
  chk$assert_class(x, "map_student_t")
  chk$assert_numeric(w_inf, lower = 0, upper = 1, min.len = 1, max.len = nrow(x))
  chk$assert_numeric(sigma_rob, lower = 0, min.len = 1, max.len = nrow(x))
  chk$assert_numeric(nu_rob, lower = 1, min.len = 1, max.len = nrow(x))
  valid_lengths = c(1, nrow(x))
  chk$assert_true(length(w_inf) %in% valid_lengths)
  chk$assert_true(length(sigma_rob) %in% valid_lengths)
  chk$assert_true(length(nu_rob) %in% valid_lengths)
  
  dt_rmap = copy(x)
  dt_rmap[, `:=`(w_inf = w_inf, sigma_rob = sigma_rob, nu_rob = nu_rob)]
  setcolorder(
    dt_rmap,
    neworder = c("variable", "w_inf", "mu", "sigma_inf", "nu_inf", "sigma_rob", "nu_rob")
  )
  class(dt_rmap)[1] = "robmix_student_t"
  
  # Make it possible to also use non-robustified MAP prior
  if (any(dt_rmap$sigma_rob == 0)) {
    dt_rmap[sigma_rob == 0, w_inf := 1]
  }
  
  return(dt_rmap[])
}


#' Convert a `mixfit_list` to an array
#' 
#' @note
#' This function is actually used for mixture priors created with the `RBesT` package.
#' It is placed here only for dependency reasons.
#' 
#' @param x (`list()`)\cr
#'   A list of (prior) mixture distributions.
#' @param stan (`logical(1)`)\cr
#'   Whether to rearrange the dimensions such that it is compatible with 
#'   arrays in Stan.
#'   
#' @returns (`array()`)\cr
#'   A 3-dimensional array (number of parameters x number of components x 3).
#'   
#' @export
li_mixfit_to_array = function(x, stan = TRUE) {
  chk$assert_class(x, "robmix_mixfit")
  chk$assert_flag(stan)
  lens = vapply(x, length, integer(1))
  len_check = length(unique(lens))
  chk$assert_true(len_check == 1L)
  
  x = simplify2array(x)
  if (stan) {
    x = aperm(x, c(3, 2, 1))
  }
  
  return(x)
}
