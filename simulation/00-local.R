# Identify packages that are required for the simulation study

box::use(
  fs,
  data.table[rbindlist]
)

paths = list(
  fs$path("R", "models"),
  fs$path("R", "simfuns"),
  fs$path("simulation")
)

deps = rbindlist(lapply(paths, renv::dependencies))
deps = deps[!endsWith(Source, "priors_rmap_mix.R")]
deps = deps[!endsWith(Source, "prior_ess.R ")]
deps = unique(deps$Package)

saveRDS(deps, fs$path("simulation", "packages.rds"))
