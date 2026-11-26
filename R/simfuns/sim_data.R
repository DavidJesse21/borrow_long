box::use(
  data.table[...],
  chk = checkmate,
  mvtnorm[rmvnorm],
  stats[rbinom],
  extraDistr[rdweibull]
)

box::use(
  ./scenarios[make_sim_args]
)


#' Simulate longitudinal data
#' 
#' @description 
#' `sim_data_long_one_arm()` simulates longitudinal data for a single 
#' group/treatment arm.
#' `sim_data_long()` extends this functionality to multiple groups.
#' The mean trajectories and number of subjects can differ between groups, 
#' but, for simplicity, the covariance structure and probability of missingness 
#' are assumed to be equal for all groups.
#' 
#' @param tseq (`numeric(1)`)\cr
#'   An ordered vector of unique time points for which to simulate data.
#' @param fun_tjitter (`function`)\cr
#'   A function that adds (random) offsets to the scheduled visit times (`tseq`) 
#'   for each subject.
#' @param fun_mean (`function`)\cr
#'   A function for deriving the expected value for each time point.
#' @param vcov (`matrix()`)\cr
#'   A variance-covariance matrix for the associations of the outcomes between
#'   different time points / visits.
#' @param num_subjects (`numeric(1)`)\cr
#'   The number of subjects for which to simulate longitudinal outcomes.
#' @param prob_missing (`numeric(1)`)\cr
#'   Probability of an observation missing completely at random.
#' @param li_fun_mean (`list()`)\cr
#'   A list of `fun_mean` functions.
#' @param li_num_subjects (`list()`)\cr
#'   A list of `num_subjects` numbers.
#' @param labels (`character()`)\cr
#'   A set of unique labels for different (treatment) groups. 
#' 
#' @return (`data.table()`)\cr
#'   A data.table with columns `usubjid`, `time`, and `y`.
#'   In case of `sim_data_long()` additional column `armcd`.
#' 
#' @note
#' While the mean for each subject/visit is based on the exact observed (and not scheduled) 
#' visit, the variance-covariance matrix is defined for the discrete scheduled visits.
#' 
#' @name sim_long
NULL


#' @rdname sim_long
#' @export
sim_data_long_one_arm = function(tseq,
                                 fun_mean,
                                 vcov,
                                 num_subjects,
                                 prob_missing,
                                 fun_tjitter = NULL) {
  # Sanity checks
  chk$assert_numeric(tseq, lower = 0, unique = TRUE, sorted = TRUE)
  chk$assert_function(fun_mean, nargs = 1)
  chk$assert_matrix(vcov, mode = "numeric", nrows = length(tseq), ncols = length(tseq))
  chk$assert_int(num_subjects, lower = 1)
  chk$assert_number(prob_missing, lower = 0, upper = 1)
  chk$assert_function(fun_tjitter, nargs = 1, null.ok = TRUE)
  
  # Obtain mean vector for specified time points/visits
  
  # Obtain vector of scheduled and actual visit times
  time_sched = rep(tseq, num_subjects)
  if (is.null(fun_tjitter)) {
    time_obs = time_sched
  } else {
    time_obs = fun_tjitter(time_sched)
  }
  
  # Generate longitudinal responses
  mu = fun_mean(time_obs)
  mu = matrix(mu, ncol = length(tseq), byrow = TRUE)
  err = rmvnorm(num_subjects, mean = rep(0, length(tseq)), sigma = vcov)
  y = mu + err
  colnames(y) = tseq
  
  # Add missing values
  if (prob_missing > 0) {
    idx_miss = t(vapply(
      1:num_subjects,
      \(i) as.logical(rbinom(length(tseq), 1, prob_missing)),
      logical(length(tseq))
    ))
    y[idx_miss] = NA_real_
  }
  
  # Organize data as data.table
  dt = as.data.table(y)
  dt[, usubjid := 1:num_subjects]
  dt = melt(
    dt, id.vars = "usubjid", value.name = "y",
    variable.name = "time_sched", variable.factor = FALSE
  )
  setorder(dt, usubjid)
  dt[, `:=`(
    time_sched = as.numeric(time_sched),
    time = time_obs
  )]
  setcolorder(dt, c("usubjid", "time_sched", "time", "y"))
  
  return(dt[])
}


#' @rdname sim_long
#' @export
sim_data_long = function(tseq,
                         li_fun_mean,
                         vcov,
                         li_num_subjects,
                         prob_missing,
                         fun_tjitter = NULL,
                         labels = c("trt", "ctrl", "hist")) {
  # Sanity checks
  chk$assert_list(li_fun_mean, types = "function")
  chk$assert_list(li_num_subjects, types = "integerish")
  chk$assert_character(labels, unique = TRUE)
  # Remaining arguments get checked by `sim_data_long_one_arm()`
  
  # Check that the number of arguments match
  len_check = vapply(
    list(li_fun_mean, li_num_subjects, labels),
    length,
    numeric(1)
  )
  len_check = length(unique(len_check))
  chk$assert_true(len_check == 1L)
  
  # If check is successful, store the number of groups in a variable
  num_groups = length(li_fun_mean)
  
  # Organize/collect all arguments in a list
  li_all_args = list(
    tseq = rep(list(tseq), num_groups),
    fun_mean = li_fun_mean,
    vcov = rep(list(vcov), num_groups),
    num_subjects = li_num_subjects,
    prob_missing = rep(list(prob_missing), num_groups),
    fun_tjitter = rep(list(fun_tjitter), num_groups)
  )
  
  # Reorganize list of function arguments
  li_all_args = lapply(
    1:num_groups,
    \(i) lapply(li_all_args, \(x) x[[i]])
  )
  
  # Generate all data sets
  dt = lapply(
    seq_along(labels),
    function(i) {
      .dt = do.call(sim_data_long_one_arm, li_all_args[[i]])
      .dt[, armcd := labels[[i]]]
      return(.dt)
    }
  )
  
  # Fix subject ids
  num_subjects_cum = cumsum(as.integer(li_num_subjects))
  for (i in 2:num_groups) {
    dt[[i]][, usubjid := usubjid + num_subjects_cum[[i - 1L]]]
  }
  
  # Combine data sets
  dt = rbindlist(dt)
  
  return(dt)
}


#' Simulate longitudinal data for borrowing analyses
#' 
#' @description
#' Simulates longitudinal data of concurrent treatment and control groups 
#' and a historical control group.
#' Please refer to the documentation of `make_sim_args()` for details 
#' on the function arguments.
#' (Sharing documentation across modules seems not to work...)
#' 
#' @return (`data.table()`)\cr
#'   A data.table as returned by `sim_data_long()` but with modified column 
#'   `armcd` and additional column `study` to discriminate between concurrent 
#'   and historical control subjects.
#' 
#' @export
sim_data_long_borrow = function(scenario,
                                tseq,
                                y0, y_ctrl,
                                sds, base_cors,
                                fun_tjitter = NULL,
                                labels = c("trt", "ctrl", "hist")) {
  # No need to check inputs, already done in functions used below
  
  # Create list of function arguments for `sim_data_long()`
  sim_args = make_sim_args(scenario, tseq, y0, y_ctrl, sds, base_cors, fun_tjitter)
  
  # Simulate data
  dt = do.call(sim_data_long, sim_args)
  
  # Add study indicator column
  dt[, study := fifelse(armcd != labels[3], 0L, 1L)]
  
  # Historical controls don't need own label anymore
  dt[armcd == labels[3], armcd := labels[2]]
  
  # Treatment group as factor with control group as reference
  dt[, armcd := factor(armcd, levels = labels[2:1])]
  
  return(dt[])
}


#' Add jitter/offset to scheduled visits
#' 
#' @description
#' Often, visits do not occur at the exact planned time points but with some delay 
#' or, more generally speaking, offset.
#' This function randomly adds such "jitter" to the scheduled visit times.
#' The probability distribution used for adding this jitter is motivated by the FocuSSced trial data.
#' 
#' @param x (`numeric()`)\cr
#'   Vector of scheduled visit times for all subjects.
#'   
#' @returns (`numeric()`)\cr
#'   Vector of actual visit times.
#'   
#' @export
add_time_jitter = function(x) {
  # Number of draws
  n = length(x)
  
  # Sample jitter/visit delays
  # Distribution has been estimated from empirical data
  jitter = rdweibull(n, 0.5617100, 0.7113663)
  jitter_sign = sample(c(-1L, 1L), size = n, replace = TRUE, prob = c(0.5, 0.5))
  
  # Signed delay on week scale
  jitter = jitter_sign * jitter / 7
  
  # Add jitter to scheduled visit times
  # If visit is baseline, don't add jitter
  x = fifelse(x == 0, x, x + jitter)
  
  return(x)
}
