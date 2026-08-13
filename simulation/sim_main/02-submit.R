options(box.path = "R")

box::use(
  data.table[...],
  fs,
  bt = batchtools
)


# Load registry
reg = bt$loadRegistry(
  fs$path_home("scratch", "sim_borrow_long", "sim_main", "registry"),
  writeable = TRUE
)

# Specify Slurm scheduler backend
reg$cluster.functions = bt$makeClusterFunctionsSlurm(
  template = fs$path("simulation", "slurm", ext = "tmpl"),
  array.jobs = TRUE
)

# Specify jobs to submit and chunk them for using job arrays
to_submit = bt$getJobTable(reg = reg)[, .(job.id)]
to_submit[, chunk := 1L]

# Specify Slurm resources and parameters
slurm_resources = list(
  qos = "1d",
  # Time in seconds
  walltime = 60 * 60 * 20,
  # Memory in MB
  memory = 4000,
  ncpus = 4,
  chunks.as.arrayjobs = TRUE,
  # How many of my jobs can run in parallel max
  throttle = 40
)

# Submit the jobs
bt$submitJobs(
  ids = to_submit,
  resources = slurm_resources,
  reg = reg
)

# Clean the environment
rm(list = ls())
box::purge_cache()
