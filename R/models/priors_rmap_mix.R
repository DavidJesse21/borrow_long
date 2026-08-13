box::use(
  chk = checkmate,
  RBesT[mixfit, robustify]
)


#' Apply `RBesT::mixfit()` to multiple samples at once
#' 
#' @param draws (`matrix()`)\cr
#'   A `draws_matrix` object.
#' @param num_components (`numeric()`)\cr
#'   Vector of number of mixture components to be used for each variable in `draws`.
#'   Can also be a single number to be used for all variables.
#' 
#' @returns (`list()`)\cr
#'   A list of `mixNorm` objects as returned by `RBesT::mixfit()`.
#'   
#' @export
mixfit_multiple = function(draws, num_components) {
  chk$assert_class(draws, "draws_matrix")
  chk$assert_integerish(num_components, lower = 1, min.len = 1)
  chk$assert_true(length(num_components) %in% c(1, ncol(draws)))
  
  if (length(num_components) == 1) {
    num_components = rep(num_components, ncol(draws))
  }
  
  fits = lapply(
    seq_along(num_components),
    function(j) {
      mixfit(draws[, j], type = "norm", Nc = num_components[[j]])
    }
  )
  names(fits) = colnames(draws)
  class(fits) = "robmix_mixfit"
  
  return(fits)
}


#' Robustify multiple MAP priors
#' 
#' @param li_mixfit (`robmix_mixfit`)\cr
#'   A list of objects returned by `RBesT::mixfit()`.
#' @param w_inf (`numeric()`)\cr
#'   Vector of weights for the informative component(s) of the mixture prior.
#'   Must be either of length `length(li_mixfit)` or can be a single value to be 
#'   used for all elements of the list.
#' @param n (`numeric(1)`)\cr
#'   Vector of number of observations the robust component corresponds to.
#'   Must be either of length `length(li_mixfit)` or can be a single value to be 
#'   used for all elements of the list.
#' @param sds_within (`numeric()`)\cr
#'   Vector of within trial standard deviations for all variables of interest.
#'   Must be either of length `length(li_mixfit)` or can be a single value to be 
#'   used for all elements of the list.
#' @param rob_student (`logical(1)`)\cr
#'   Whether to use a student-t distribution with 3 degrees of freedom for the robust 
#'   components instead of a normal distribution.
#' 
#' @returns (`list()`)\cr
#'   A list of robust mixture priors.
#' 
#' @export
robustify_multiple = function(li_mixfit, w_inf, n, sds_within, rob_student = FALSE) {
  chk$assert_class(li_mixfit, "robmix_mixfit")
  chk$assert_flag(rob_student)
  
  num_params = length(li_mixfit)
  
  chk$assert_numeric(w_inf, lower = 0, upper = 1, min.len = 1, max.len = num_params)
  chk$assert_integerish(n, lower = 1, min.len = 1, max.len = num_params)
  chk$assert_numeric(sds_within, lower = 0, finite = TRUE, min.len = 1, max.len = num_params)
  
  len_checks = vapply(
    list(w_inf, n, sds_within),
    \(x) length(x) %in% c(1, num_params),
    logical(1)
  )
  chk$assert_true(all(len_checks))
  
  # Recycle objects if of length 1
  if (length(w_inf) == 1L) {
    w_inf = rep(w_inf, num_params)
  }
  if (length(n) == 1L) {
    n = rep(n, num_params)
  }
  if (length(sds_within) == 1L) {
    sds_within = rep(sds_within, num_params)
  }
  
  # Obtain means of mixture distributions
  means = vapply(
    li_mixfit,
    \(x) sum(x["w", ] * x["m", ]),
    numeric(1)
  )
  
  # RBesT uses weight for robust component
  w_rob = 1 - w_inf
  
  # Apply robustify() function
  li_robmix = lapply(
    seq_along(li_mixfit),
    function(i) {
      robustify(
        priormix = li_mixfit[[i]],
        weight = w_rob[[i]],
        mean = means[[i]],
        n = n[[i]],
        sigma = sds_within[[i]]
      )
    }
  )
  names(li_robmix) = names(li_mixfit)
  class(li_robmix) = "robmix_mixfit"
  attr(li_robmix, "rob_student") = rob_student
  
  return(li_robmix)
}
