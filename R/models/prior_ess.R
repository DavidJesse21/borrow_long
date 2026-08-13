box::use(
  chk = checkmate,
  extraDistr[dstudent_t = dlst, qstudent_t = qlst],
  matrixStats[logSumExp],
  stats[binomial, integrate],
  data.table[...]
)


# User functions ----

#' Effective sample size of a robust mixture prior
#' 
#' @description
#' This function implements the ELIR method by Neuenschwander et al. (2020) to 
#' compute the prior effective sample size of a prior distribution.
#' The approach is implemented for two very specific cases:
#' (1) A student-t prior with Gaussian observation model
#' (2) A two-component student-t mixture prior with Gaussian observation model
#' 
#' @param prior (`data.table`)\cr
#'   Either a `map_student_t` prior object or a `robmix_student_t` prior object.
#' @param sigma_obs (`numeric(nrow(prior))`)\cr
#'   A vector of (assumed) reference standard deviations for the Gaussian observation model.
#' 
#' @returns (`data.table()`)\cr
#'   A data.table with `nrow(prior)` rows and two columns.
#'   The first column indicates the variable/parameter of interest and the second 
#'   column contains the corresponding prior effective sample size according to the 
#'   ELIR method.
#' 
#' @author
#' Original code by Sebastian Weber \email{sebastian.weber@@novartis.com}.
#' Adapted for this project by David Jesse
#' 
#' @references
#' Neuenschwander, B., Weber, S., Schmidli, H., & O’Hagan, A. (2020).
#' Predictively consistent prior effective sample sizes.
#' Biometrics, 76(2), 578–587. https://doi.org/10.1111/biom.13252
#' 
#' Original implementation: \url{https://opensource.nibr.com/RBesT/reference/ess.html}
#' 
#' @note
#' This function includes code modified from the `RBesT` package (v1.10-0) licensed 
#' under 	GPL (≥ 3). Copyright (c) 2026 Novartis Pharma AG.
#' 
#' @export
ess_elir = function(prior, sigma_obs) {
  UseMethod("ess_elir")
}


#' @export
ess_elir.default = function(prior, sigma_obs) {
  stop("ess_elir() not applicable.")
}


#' @describeIn elir_ess ELIR ESS for student-t MAP prior.
#' @export
ess_elir.map_student_t = function(prior, sigma_obs) {
  # Check inputs
  chk$assert_class(prior, "map_student_t")
  chk$assert_numeric(sigma_obs, lower = 0, len = nrow(prior))
  
  # Calculate ELIR ESS for all parameters of interest
  ess = numeric(nrow(prior))
  for (i in seq_along(ess)) {
    ess[[i]] = elir_student_t_normal(
      prior$mu[[i]],
      prior$sigma[[i]],
      prior$nu[[i]],
      sigma_obs[[i]]
    )
  }
  
  # Output
  out = prior[, .(variable, ess = ess)]
  return(out)
}


#' @describeIn elir_ess ELIR ESS for two-component student-t mixture prior.
ess_elir.robmix_student_t = function(prior, sigma_obs = prior$sigma_rob) {
  # Check inputs
  chk$assert_class(prior, "robmix_student_t")
  chk$assert_numeric(sigma_obs, lower = 0, len = nrow(prior))
  
  # Prepare inputs
  w = cbind(prior$w_inf, 1 - prior$w_inf)
  mu = cbind(prior$mu, prior$mu)
  sigma = cbind(prior$sigma_inf, prior$sigma_rob)
  nu = cbind(prior$nu_inf, prior$nu_rob)
  
  # Calculate ELIR ESS for all parameters of interest
  ess = numeric(nrow(prior))
  for (i in seq_along(ess)) {
    ess[[i]] = elir_mix2_student_t_normal(
      w[i, ], mu[i, ], sigma[i, ], nu[i, ], sigma_obs[[i]]
    )
  }
  
  # Output
  out = prior[, .(variable, ess = ess)]
  return(out)
}


# Internal functions ----

#' Function to calculate ELIR ESS using numerical integration for student-t 
#' prior with Gaussian observation model.
elir_student_t_normal = function(mu, sigma, nu, sigma_obs) {
  # Check inputs
  chk$assert_number(mu)
  chk$assert_number(sigma, lower = 0)
  chk$assert_number(nu, lower = 0)
  chk$assert_number(sigma_obs, lower = 0)
  
  # Create required functions for numerical integration
  info_fun = \(x) -1 * hessl_student_t(x, mu, sigma, nu)
  qfun = \(x) qstudent_t(x, df = nu, mu = mu, sigma = sigma)
  
  # Create the function to integrate over
  integrand = function(x) {
    u = qfun(inv_logit(x))
    jac = logit_jac(x)
    info_fun(u) * jac
  }
  
  # Compute integral
  res = integrate(integrand, lower = -Inf, upper = Inf, subdivisions = 1000)
  
  # Check if integration has worked
  if (res$message != "OK") stop("Integration has failed:\n", res$message)
  
  # Evaluate ELIR ESS
  elir_ess = sigma_obs^2 * res$value
  
  return(elir_ess)
}


#' Function to calculate ELIR ESS using numerical integration for two-component 
#' mixture student-t prior with Gaussian observation model.
elir_mix2_student_t_normal = function(w, mu, sigma, nu, sigma_obs) {
  # Check inputs
  chk$assert_numeric(w, lower = 0, upper = 1, len = 2)
  chk$assert_numeric(mu, len = 2)
  chk$assert_numeric(sigma, lower = 0, len = 2)
  chk$assert_numeric(nu, lower = 0, len = 2)
  chk$assert_number(sigma_obs, lower = 0)
  
  # Create required functions for numerical integration
  info_fun = Vectorize(\(x) mix2_student_t_info(x, w, mu, sigma, nu))
  qfun1 = \(x) qstudent_t(x, df = nu[1], mu = mu[1], sigma = sigma[1])
  qfun2 = \(x) qstudent_t(x, df = nu[2], mu = mu[2], sigma = sigma[2])
  
  # Create the two functions/components to integrate over
  integrand1 = function(x) {
    u = qfun1(inv_logit(x))
    jac = logit_jac(x)
    info_fun(u) * jac
  }
  integrand2 = function(x) {
    u = qfun2(inv_logit(x))
    jac = logit_jac(x)
    info_fun(u) * jac
  }
  
  # Compute integrals
  res1 = integrate(integrand1, lower = -Inf, upper = Inf)
  res2 = integrate(integrand2, lower = -Inf, upper = Inf)
  
  # Check if integration has worked
  if (res1$message != "OK") stop("Integration has failed:\n", res1$message)
  if (res2$message != "OK") stop("Integration has failed:\n", res2$message)
  
  # Evaluate ELIR ESS
  elir_ess = sigma_obs^2 * (w[1] * res1$value + w[2] * res2$value)
  
  return(elir_ess)
}


#' Calculate information of a two-component mixture of student-t distributions
#' See appendix A.1 of Neuenschwander et al. (2020) for the formula.
mix2_student_t_info = function(x, w, mu, sigma, nu) {
  # log mixture weights
  lw = log(w)
  
  # Log densities of individual components
  ldens_comp = dstudent_t(x, df = nu, mu = mu, sigma = sigma, log = TRUE)
  
  # log{ sum_(k=1)^K w_k p_k(x) }
  ldens_mix = logSumExp(lw + ldens_comp)
  
  # log{ w_k p_k(x) / sum_(k=1)^K w_k p_k(x) }
  lwdens_comp = lw + ldens_comp - ldens_mix
  
  # (d log(p(x)) / d x) (individual components)
  dgl = gradl_student_t(x, mu, sigma, nu)
  # last (unweighted) term in formula (individual components)
  dhl = (hessl_student_t(x, mu, sigma, nu) + dgl^2)
  
  # attempt numerically more stable log calculations if possible,
  # i.e. if all signs are the same
  if (all(!is.na(dgl)) && (all(dgl < 0) || all(dgl > 0))) {
    gsum = exp(2 * logSumExp(lwdens_comp + log(abs(dgl))))
  } else {
    gsum = (sum(exp(lwdens_comp) * dgl))^2
  }
  if (all(!is.na(dhl)) && (all(dhl < 0) || all(dhl > 0))) {
    hsum = sign(dhl[1]) * exp(logSumExp(lwdens_comp + log(abs(dhl))))
  } else {
    hsum = (sum(exp(lwdens_comp) * dhl))
  }
  
  return(gsum - hsum)
}


#' Gradient of student-t log density
gradl_student_t = function(x, mu, sigma, nu) {
  t1 = (nu + 1) * (x - mu)
  t2 = nu * sigma^2 + (x - mu)^2
  -1 * (t1 / t2)
}

#' Hessian of student-t log density
hessl_student_t = function(x, mu, sigma, nu) {
  t1 = nu + 1
  t2 = (x - mu)^2 - nu * sigma^2
  t3 = ((x - mu)^2 + nu * sigma^2)^2
  t1 * (t2 / t3)
}

#' Stable inverse logit / expit function
inv_logit = binomial()$linkinv

#' Stable function for the Jacobian of the logit function
logit_jac = function(x) {
  abs_x = abs(x)
  log_jac = - abs_x - 2 * log1p(exp(- abs_x))
  exp(log_jac)
}
