options(box.path = "R")

box::use(
  mmrm[mmrm, mmrm_control],
  withr[with_preserve_seed],
  parallelly[availableCores],
  stats[sd, setNames, quantile],
  posterior[rhat],
  data.table[...]
)

box::use(
  models/priors_rmap[derive_heterogeneity_priors, make_map_draws,
                     fit_map_student_t, robustify_student_t],
  models/clda_post_funs[summarise_draws_vcov_visits],
  models/helpers[make_mmrm_clda_form, summarise_mmrm, get_all_knots],
  simfuns/utils[try_catch_log, retry_corrupt_csv]
)


#' Longitudinal borrowing algorithms
#' 
#' @param .data (`data.table()`)\cr
#'   A simulated data set.
#' @param constants (`list()`)\cr
#'   A list of further objects required for running/evaluating the different algorithms.
#'   These objects include:
#'   * `ci_level`: Confidence level for two-sided confidence/credible intervals
#'   * `num_chains`, `iter_warmup`, `iter_sampling`: Specifications for MCMC sampling
#' @param clda_mod (`CldaSplineModel`)\cr
#'   A `CldaSplineModel` object for which the Stan model is compiled.
#' @param clda_robmix_mod (`CldaSplineRobmixModel`)\cr
#'   A `CldaSplineRobmixModel` object for which the Stan model is compiled.
#' @param stan_output_dir (`character(1)`)\cr
#'   A directory in which the Stan sampling output files should be saved.
#' @param li_ratios_between_within (`numeric()`)\cr
#'   Vector of between-to-within SD ratios used to derive the heterogeneity priors.
#'   One ratio per heterogeneity variant.
#' @param robmix_weights (`numeric()`)\cr
#'   Fixed weight vector for the informative component of the robust mixture prior.
#' @param verbose (`logical(1)`)\cr
#'   Whether to print informational messages about the model being run.
#' @param algo_ids (`integer()`)\cr
#'   Identifiers for the different algorithms that should be run.
#' 
#' @returns (`matrix(numeric(), ncol = 6)`)\cr
#'   A matrix with usually one row and 6 columns `"est"`, `"se"`, 
#'   `"ci_lower"`, `"ci_upper"`, `"pval"`, and `"rhat"`.
#'   
#' @name algos


#' @rdname algos
#' @export
wrapper_mmrm = function(.data, constants) {
  form_mmrm = make_mmrm_clda_form(
    outcome_var = "y",
    time_var = "time",
    time_vals = 1:6 * 8,
    trt_var = "armcd",
    trt_val = "trt",
    id_var = "usubjid",
    cov_struct = "us"
  )
  
  dt_mmrm = copy(.data)
  dt_mmrm[, `:=`(time = factor(time_sched), usubjid = factor(usubjid))]
  
  m = mmrm(form_mmrm, data = dt_mmrm, control = mmrm_control(method = "Kenward-Roger"))
  
  out = summarise_mmrm(m, ci_level = constants$ci_level, h0 = ">=", coefs = length(m$beta_est))
  rownames(out) = NULL
  out = cbind(out, rhat = NA_real_)
  
  return(out)
}


#' @rdname algos
#' @export
wrapper_mmrm_current = function(.data, constants, verbose = TRUE) {
  if (verbose) message("Model: MMRM (current data)")
  wrapper_mmrm(.data[study == 0L], constants)
}


#' @rdname algos
#' @export
wrapper_mmrm_pooled = function(.data, constants, verbose = TRUE) {
  if (verbose) message("Model: MMRM (pooled data)")
  wrapper_mmrm(.data, constants)
}


#' @rdname algos
#' @export
wrapper_clda_splines = function(.data,
                                constants,
                                clda_mod,
                                stan_output_dir,
                                verbose = TRUE) {
  if (verbose) message("Model: Splines cLDA (current data)")
  
  clda_mod$set_data(
    data = .data[study == 0L],
    vars = list(outcome = "y", time = "time", trt = "armcd", id = "usubjid")
  )
  
  mcmc = retry_corrupt_csv(function() {
    clda_mod$mcmc_sample(
      chains = constants$num_chains,
      parallel_chains = min(constants$num_chains, availableCores()),
      iter_warmup = constants$iter_warmup,
      iter_sampling = constants$iter_sampling,
      refresh = 0,
      show_exceptions = FALSE,
      seed = 123,
      output_dir = stan_output_dir
    )
  }, max_attempts = 3L)
  
  alpha = 1 - constants$ci_level
  ci_probs = c(alpha/2, 1 - alpha/2)
  
  out = mcmc$summary(
    variables = sprintf("b_trt[%d]", ncol(clda_mod$spline)),
    est = mean,
    se = sd,
    \(x) setNames(quantile(x, probs = ci_probs), c("ci_lower", "ci_upper")),
    pval = \(x) 1 - mean(x < 0),
    rhat = rhat
  )
  out = as.matrix(out[, -1])
  
  return(out)
}


#' @rdname algos
#' @export
wrapper_clda_splines_robmix = function(.data,
                                       constants,
                                       clda_mod,
                                       clda_robmix_mod,
                                       li_ratios_between_within,
                                       robmix_weights,
                                       stan_output_dir,
                                       verbose = TRUE) {
  if (verbose) {
    message("Model: Splines cLDA rMAP with ", length(li_ratios_between_within), " heterogeneity prior variants\n")
  }

  # Fit/Sample model to obtain draws for MAP prior
  if (verbose) message("- Splines cLDA model (historical control data)")

  clda_mod$set_data(
    data = .data[study == 1L],
    vars = list(outcome = "y", time = "time", trt = NULL, id = "usubjid")
  )
  
  mcmc_hist = retry_corrupt_csv(function() {
    clda_mod$mcmc_sample(
      chains = constants$num_chains,
      parallel_chains = min(constants$num_chains, availableCores()),
      iter_warmup = constants$iter_warmup,
      iter_sampling = constants$iter_sampling,
      refresh = 0,
      show_exceptions = FALSE,
      seed = 123,
      output_dir = stan_output_dir
    )
  }, max_attempts = 3L)

  # Obtain posterior draws and within-trial SDs (shared across all heterogeneity variants)
  draws_beta_hist = mcmc_hist$draws(variables = c("b_intercept", "b"), format = "matrix")
  sds_within = summarise_draws_vcov_visits(
    mcmc_hist, clda_mod,
    tseq = get_all_knots(clda_mod$spline)
  )
  sds_within = sqrt(diag(sds_within))

  # rMAP priors (multiple heterogeneity prior variants, fixed weights)
  li_priors_rmap = lapply(li_ratios_between_within, function(ratio) {
    priors_sds_between = derive_heterogeneity_priors(
      sds_within = sds_within,
      ratios_between_within = ratio,
      param_names = colnames(draws_beta_hist)
    )
    draws_map = with_preserve_seed({
      make_map_draws(draws_beta_hist, priors_sds_between)
    })
    priors_map = fit_map_student_t(draws_map)
    robustify_student_t(
      priors_map,
      w_inf = robmix_weights,
      sigma_rob = sds_within,
      nu_rob = 7
    )
  })
  
  # Fit/Sample rMAP models
  if (verbose) message("- Splines cLDA rMAP models")
  
  clda_robmix_mod$set_data(
    data = .data[study == 0L],
    vars = list(outcome = "y", time = "time", trt = "armcd", id = "usubjid")
  )
  
  li_mcmc = lapply(li_priors_rmap, function(priors_rmap) {
    clda_robmix_mod$set_priors_robmix(priors_rmap)
    retry_corrupt_csv(function() {
      clda_robmix_mod$mcmc_sample(
        chains = constants$num_chains,
        parallel_chains = min(constants$num_chains, availableCores()),
        iter_warmup = constants$iter_warmup,
        iter_sampling = constants$iter_sampling,
        refresh = 0,
        show_exceptions = FALSE,
        seed = 123,
        output_dir = stan_output_dir
      )
    })
  })
  
  # Obtain posterior summarise/results
  alpha = 1 - constants$ci_level
  ci_probs = c(alpha/2, 1 - alpha/2)
  
  out = t(vapply(
    li_mcmc,
    function(mcmc) {
      x = mcmc$summary(
        variables = sprintf("b_trt[%d]", ncol(clda_mod$spline)),
        est = mean,
        se = sd,
        \(x) setNames(quantile(x, probs = ci_probs), c("ci_lower", "ci_upper")),
        pval = \(x) 1 - mean(x < 0),
        rhat = rhat
      )
      x = unlist(x[, -1])
      return(x)
    },
    numeric(6)
  ))
  
  return(out)
}


#' List helper object for accessing different algorithms/functions
li_algos = list(
  mmrm_current = wrapper_mmrm_current,
  mmrm_pooled = wrapper_mmrm_pooled,
  clda_splines = wrapper_clda_splines,
  clda_splines_robmix = wrapper_clda_splines_robmix
)

#' data.table helper object for organizing algorithms/functions
dt_algos = data.table(
  algo.id = 1:4,
  algo.name = c("mmrm_current", "mmrm_pooled", "clda_splines", "clda_splines_robmix")
)


#' @rdname algos
#' @export
wrapper_all_algos = function(.data,
                             constants,
                             clda_mod = NULL,
                             clda_robmix_mod = NULL,
                             li_ratios_between_within = NULL,
                             robmix_weights = NULL,
                             stan_output_dir = NULL,
                             algo_ids = 1:4,
                             verbose = TRUE) {
  # Get all selected algorithms/functions
  algo_ids = sort(algo_ids)
  algo_names = dt_algos[algo.id %in% algo_ids, algo.name]
  algos = li_algos[algo_names]

  # (Safely) apply each algorithm to the generated data set
  res = lapply(algo_names, function(algo_name) {
    algo = algos[[algo_name]]

    fun_args = switch(
      algo_name,
      "mmrm_current" = list(.data, constants, verbose),
      "mmrm_pooled" = list(.data, constants, verbose),
      "clda_splines" = list(.data, constants, clda_mod, stan_output_dir, verbose),
      "clda_splines_robmix" = list(
        .data, constants, clda_mod, clda_robmix_mod,
        li_ratios_between_within, robmix_weights, stan_output_dir, verbose
      )
    )

    try_catch_log(
      do.call(algo, fun_args),
      err_val = matrix(
        NA_real_, ncol = 6,
        nrow = if (algo_name == "clda_splines_robmix") length(li_ratios_between_within) else 1
      )
    )
  })
  
  # Combine, organize, and return results
  res = as.data.table(do.call(rbind, res))
  
  algo_ids2 = factor(algo_ids[algo_ids != 4])
  if (4 %in% algo_ids) {
    algo_ids2 = c(
      algo_ids2,
      factor(paste0(4, ".", seq_along(li_ratios_between_within)))
    )
  }
  res[, algo.id := algo_ids2]
  
  return(res)
}
