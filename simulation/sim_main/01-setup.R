options(box.path = "R")

box::use(
  data.table[...],
  fs,
  bt = batchtools
)

box::use(
  simfuns/scenarios[make_scenarios],
  simfuns/run_sim[run_sim],
  models/priors[make_default_priors]
)


# Create directory for simulation study
sim_dir = fs$path_home("scratch", "sim_borrow_long", "sim_main")
fs$dir_create(sim_dir)

# Create simulation registry
reg = bt$makeRegistry(
  file.dir = fs$path(sim_dir, "registry"),
  work.dir = fs$path_wd(),
  seed = 1
)

# Create directory for Stan models and output
stan_output_dir = fs$path(sim_dir, "stan_output")
fs$dir_create(stan_output_dir)

# Create table of simulation scenarios
scenarios = make_scenarios(
  n_trt = 60, n_ctrl = 30, n_hist = c(30, 60, 120),
  mean_funs = c("lin", "linlog", "quad"),
  ate_final = c(0, -4),
  prob_missing = 0.1,
  mean_diff_hist = seq(-3, 3, by = 1)
)

# Specify further relevant parameters and function arguments
constants = list(
  ci_level = 0.95,
  num_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000
)

priors = make_default_priors(
  mean_baseline = 30,
  mean_final = 22,
  sigma_final = 9,
  num_inner_knots = 2
)

li_ratios_between_within = c(1/4, 1/8)
robmix_weights = c(0.8, 0.6, 0.4, 0.2)

fixed_args = list(
  num_sims = 1000,
  constants = constants,
  priors = priors,
  num_inner_knots = 2,
  li_ratios_between_within = li_ratios_between_within,
  robmix_weights = robmix_weights,
  num_cores = 4,
  stan_output_dir = stan_output_dir
)

# Specify the jobs to be submitted later
bt$batchMap(
  run_sim,
  args = CJ(
    scenario = split(scenarios, by = "scenario.id"),
    rep_ids = list(1:500, 501:1000),
    sorted = FALSE
  ),
  more.args = fixed_args,
  reg = reg
)

# Clean the environment
rm(list = ls())
box::purge_cache()
