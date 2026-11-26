options(box.path = "R")

box::use(
  chk = checkmate,
  lgr[get_logger],
  parallelly[availableCores],
  fs,
  data.table[...],
  tictoc[tic, toc],
  withr[with_seed, local_options],
  uuid[UUIDgenerate]
)

box::use(
  models/clda_splines[CldaSplineModel],
  models/clda_splines_robmix[CldaSplineRobmixModel],
  simfuns/sim_data[sim_data_long_borrow, add_time_jitter],
  simfuns/algos[wrapper_all_algos]
)



#' Run simulations for one scenario
#' 
#' @param scenario (`data.table()`)\cr
#'   A one-row data.table containing the parameter values for simulating the data.
#' @param num_sims (`numeric(1)`)\cr
#'   The number of simulation repetitions.
#' @param constants (`list()`)\cr
#'   A named list of constant values (e.g. significance level or algorithm specifications) 
#'   passed to `wrapper_all_algos()`.
#' @param priors (`list()`)\cr
#'   Priors for `CldaSplineModel` and `CldaSplineRobmixModel`.
#' @param num_inner_knots (`numeric(1)`)\cr
#'   Number of inner knots for `CldaSplineModel` and `CldaSplineRobmixModel`.
#' @param li_ratios_between_within (`numeric()`)\cr
#'   Vector of between-to-within SD ratios used to derive the heterogeneity priors.
#'   One ratio per heterogeneity variant.
#' @param robmix_weights (`numeric()`)\cr
#'   Fixed weight vector for the informative component of the robust mixture prior.
#' @param num_cores (`numeric(1)`)\cr
#'   Number of cores. These will be used to parallelize only the MCMC sampling by Stan 
#'   but no other aspects of the simulations.
#' @param stan_output_dir (`character(1)`)\cr
#'   Path to existing directory in which Stan should save its output files from the 
#'   MCMC sampling.
#'   The directory will be deleted once the function has terminated.
#' @param algo_ids (`integer()`)\cr
#'   Can be used to specify a subset of algorithms that should be evaluated in the simulation.
#' @param rep_ids (`integer()`)\cr
#'   Can be used to specify a subset of the `num_sims` generated data sets on which the
#'   algorithms should be evaluated.
#' @param verbose (`logical(1)`)\cr
#'   Whether to print output (status messages etc.) to the console.
#'   
#' @returns (`data.table()`)\cr
#'   A data.table containing the simulation results for the different algorithms and 
#'   simulation repetitions.
#'   
#' @export
run_sim = function(scenario,
                   num_sims = 1000L,
                   constants,
                   priors = NULL,
                   num_inner_knots = 2,
                   li_ratios_between_within = NULL,
                   robmix_weights = NULL,
                   num_cores = 4,
                   stan_output_dir = NULL,
                   algo_ids = NULL,
                   rep_ids = NULL,
                   verbose = TRUE) {
  # Start time recording
  start = tic(quiet = TRUE)
  
  # Set number of cores used within this function
  local_options(list(mc.cores = num_cores))
  
  # Check inputs
  chk$assert_data_table(scenario, nrows = 1, ncols = 8)
  chk$assert_set_equal(
    colnames(scenario),
    c("scenario.id", "n_trt", "n_ctrl", "n_hist", "mean_fun", "ate_final", "prob_missing", "mean_diff_hist")
  )
  chk$assert_count(num_sims, positive = TRUE)
  chk$assert_count(num_cores, positive = TRUE)
  chk$assert_list(constants, names = "unique")
  chk$assert_list(priors, names = "unique")
  chk$assert_numeric(li_ratios_between_within, lower = 0)
  chk$assert_numeric(robmix_weights, lower = 0, upper = 1)
  chk$assert_subset(algo_ids, 1:4)
  chk$assert_subset(rep_ids, seq_len(num_sims))
  chk$assert_flag(verbose)
  if (!is.null(stan_output_dir)) chk$assert_directory_exists(stan_output_dir)
  
  # Create logger for the simulation
  lg = get_logger(sprintf("sim.scenario.%03d", scenario$scenario.id))
  lg$set_threshold(if (verbose) 400 else 0)
  
  # Create/modify identifiers for different algorithms
  if (is.null(algo_ids)) {
    algo_ids = 1:4
  }
  algo_ids2 = format_algo_ids(algo_ids, length(li_ratios_between_within))
  
  # Start logging
  lg$info(paste0(
    "Initiating simulations",
    "\n- Scenario ID: ", scenario$scenario.id,
    "\n- Algorithms: ", length(algo_ids2), " (", paste0(algo_ids2, collapse = ", "), ")",
    "\n- Repetitions: ",
    if (is.null(rep_ids)) num_sims else length(rep_ids),
    sprintf(" (out of %d)", num_sims),
    "\n- Cores requested: ", num_cores,
    "\n- Cores available: ", availableCores(),
    "\n- Cores used: ", min(num_cores, availableCores())
  ))
  
  # Create Stan sub-directory
  if (any(3:4 %in% algo_ids)) {
    # Unique name/ID for directory for this simulation
    uid = UUIDgenerate(output = "string")
    stan_output_subdir = fs$path(stan_output_dir, sprintf("%03d_%s", scenario$scenario.id, uid))
    
    lg$info(paste0(
      "Creating directory for Stan output",
      "\n- ", stan_output_subdir
    ))
    fs$dir_create(stan_output_subdir)
    
    # Also delete it after simulation is finished
    on.exit(fs$dir_delete(stan_output_subdir), add = TRUE)
  } else {
    stan_output_subdir = NULL
  }
  
  # Simulate data sets
  lg$info(
    "Generating %d data sets of which %d are retained",
    num_sims,
    if (is.null(rep_ids)) num_sims else length(rep_ids)
  )
  
  li_data = with_seed(scenario$scenario.id, {
    if (scenario$mean_fun == "quad") {
      y_ctrl = c(24.2, 22)
    } else {
      y_ctrl = 22
    }
    
    lapply(seq_len(num_sims), function(i) {
      sim_data_long_borrow(
        scenario,
        tseq = 0:6 * 8,
        y0 = 30,
        y_ctrl = y_ctrl,
        sds = seq(6.3, 9, length.out = 7),
        base_cors = seq(0.875, 0.95, length.out = 6),
        fun_tjitter = NULL
      )
    })
  })
  
  if (!is.null(rep_ids)) {
    li_data = li_data[rep_ids]
  } else {
    rep_ids = seq_len(num_sims)
  }
  
  # Create and compile Stan models
  if (any(3:4 %in% algo_ids)) {
    lg$info("Creating splines cLDA model object")
    clda_mod = CldaSplineModel$new(
      data = li_data[[1]],
      vars = list(outcome = "y", time = "time", trt = "armcd", id = "usubjid"),
      visits = li_data[[1]][, sort(unique(time_sched))],
      priors = priors,
      num_inner_knots = num_inner_knots
    )
    clda_mod$compile_stan_model()
  } else {
    clda_mod = NULL
  }
  
  if (4 %in% algo_ids) {
    lg$info("Creating splines cLDA rMAP model object")
    
    robmix_dummy = data.table(
      variable = c("b_intercept", sprintf("b[%d]", seq_len(num_inner_knots + 1))),
      w_inf = 0.5,
      mu = 0,
      sigma_inf = 1,
      nu_inf = 3,
      sigma_rob = 2,
      nu_rob = 7
    )
    class(robmix_dummy) = c("robmix_student_t", class(robmix_dummy))
    
    clda_robmix_mod = CldaSplineRobmixModel$new(
      data = li_data[[1]],
      vars = list(outcome = "y", time = "time", trt = "armcd", id = "usubjid"),
      visits = li_data[[1]][, sort(unique(time_sched))],
      priors = priors[3:6],
      priors_robmix = robmix_dummy,
      num_inner_knots = num_inner_knots
    )
    clda_robmix_mod$compile_stan_model()
  } else {
    clda_robmix_mod = NULL
  }
  
  # Run simulations
  num_sims2 = length(rep_ids)
  lg$info("Starting %d simulation runs", num_sims2)
  
  res_all_reps = with_seed(scenario$scenario.id, {
    lapply(seq_along(rep_ids), function(i) {
      lg$info("Data set ID %d (%d / %d)", rep_ids[[i]], i, num_sims2)
      
      res_one_rep = wrapper_all_algos(
        .data = li_data[[i]],
        constants = constants,
        clda_mod = clda_mod,
        clda_robmix_mod = clda_robmix_mod,
        li_ratios_between_within = li_ratios_between_within,
        robmix_weights = robmix_weights,
        stan_output_dir = stan_output_subdir,
        algo_ids = algo_ids,
        verbose = verbose
      )
      res_one_rep[, rep.id := rep_ids[[i]]]
      
      return(res_one_rep)
    })
  })
  
  # Combine and organize the results
  res_all_reps = rbindlist(res_all_reps)
  res_all_reps[, scenario.id := scenario$scenario.id]
  setcolorder(
    res_all_reps,
    c("scenario.id", "rep.id", "algo.id", "est", "se", "pval", "ci_lower", "ci_upper", "rhat")
  )
  
  # End time recording
  end = toc(quiet = TRUE)
  
  # Done
  dt_na = res_all_reps[, .(prob_na = sum(is.na(est)) / .N), by = algo.id]
  lg$info(paste0(
    "Finished simulations for scenario ID ", scenario$scenario.id, "\n",
    "Total execution time: ", format_seconds(end$toc - end$tic), " (hh:mm:ss)\n",
    "Number of missing values/failed repetitions by algorithm:\n",
    sprintf("- %-3s: %.1f%%", dt_na$algo.id, 100 * dt_na$prob_na) |>
      paste0(collapse = "\n")
  ))
  
  return(res_all_reps[])
}


# Helper functions for formatting text/messages
format_algo_ids = function(ids, num_weights = 1) {
  if (4 %notin% ids) {
    return(as.character(ids))
  } else {
    ids2 = as.character(ids[ids != 4])
    ids3 = paste0(4, ".", seq_len(num_weights))
    return(c(ids2, ids3))
  }
}

format_seconds = function(seconds) {
  seconds = round(seconds)
  hours = floor(seconds / 3600)
  minutes = floor((seconds %% 3600) / 60)
  seconds = ceiling(seconds %% 60)
  fmt = sprintf("%02d:%02d:%02d", hours, minutes, seconds)
  return(fmt)
}
