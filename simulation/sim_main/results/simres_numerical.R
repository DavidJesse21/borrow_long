# Setup ----

options(box.path = "R")

box::use(
  data.table[...],
  fs
)

box::use(
  simfuns/scenarios[make_scenarios],
  simfuns/metrics[...]
)

scenarios = make_scenarios(
  n_trt = 60, n_ctrl = 30, n_hist = c(30, 60, 120),
  mean_funs = c("lin", "linlog", "quad"),
  ate_final = c(0, -4),
  prob_missing = 0.1,
  mean_diff_hist = seq(-3, 3, by = 1)
)

dt = readRDS(fs$path("simulation", "sim_main", "results", "simres_main_2026-11-23", ext = "rds"))

# Compute T1E and power (rejection rates under H0 and H1 respectively)
dt_t1e = dt[scenario.id %in% scenarios[ate_final == 0, scenario.id],
            .(rejection = calc_rejection_rate(pval, level = 0.025),
              num_reps = .N - sum(is.na(est))),
            by = .(scenario.id, algo.id)] |>
  merge(scenarios[ate_final == 0, .(scenario.id, n_hist, mean_fun, mean_diff_hist)], by = "scenario.id") |>
  _[, rejection_se := sqrt((rejection * (1 - rejection)) / num_reps)]

dt_power = dt[scenario.id %in% scenarios[ate_final == -4, scenario.id],
              .(rejection = calc_rejection_rate(pval, level = 0.025),
                num_reps = .N - sum(is.na(est))),
              by = .(scenario.id, algo.id)] |>
  merge(scenarios[ate_final == -4, .(scenario.id, n_hist, mean_fun, mean_diff_hist)], by = "scenario.id") |>
  _[, rejection_se := sqrt((rejection * (1 - rejection)) / num_reps)]


# Type 1 error ----

# T1E for MMRM (current) and Splines (current), by outcome model
# Since no historical data are involved, pooling is admissible
dt_t1e[algo.id %chin% c("1", "3"),
       100 * mean(rejection),
       by = .(algo.id, mean_fun)]

# T1E for rMAP models in exchangeability scenarios
dt_t1e[algo.id %chin% c("4.1", "4.2") & n_hist > 30 & mean_diff_hist == 0,
       .(algo.id, mean_fun, n_hist, rejection = 100 * rejection)] |>
  _[order(mean_fun, n_hist, algo.id)]

# T1E inflation when pooling (MMRM)
dt_t1e[algo.id == "2" & n_hist > 30 & mean_diff_hist > 0,
       .(algo.id, mean_fun, mean_diff_hist, n_hist, rejection = 100 * rejection)] |>
  _[order(algo.id, mean_fun, mean_diff_hist, n_hist)]

# T1E inflation for borrowing methods
dt_t1e[algo.id %chin% c("2", "4.1", "4.2") & n_hist > 30 & mean_diff_hist > 0,
       .(algo.id, mean_fun, mean_diff_hist, n_hist,
         rejection = round(100 * rejection, 1))] |>
  _[order(mean_diff_hist, n_hist, algo.id, mean_fun)]

# T1E inflation for borrowing methods
dt_t1e[algo.id %chin% c("2", "4.1", "4.2") & n_hist > 30 & mean_diff_hist > 0,
       .(algo.id, mean_fun, mean_diff_hist, n_hist,
         rejection = round(100 * rejection, 1))] |>
  _[order(mean_diff_hist, n_hist, algo.id, mean_fun)]

# T1E deflation for borrowing methods
dt_t1e[algo.id %chin% c("2", "4.1", "4.2") & n_hist > 30 & mean_diff_hist < 0,
       .(algo.id, mean_fun, mean_diff_hist, n_hist,
         rejection = round(100 * rejection, 1))] |>
  _[order(mean_diff_hist, n_hist, algo.id, mean_fun)]


# Power ----

# Power with longitudinal modelling (current data)
dt_power[algo.id %chin% c("1", "3"),
         round(100 * mean(rejection), 1),
         by = .(algo.id, mean_fun)]

# Power with borrowing methods (perfect exchangeability)
dt_power[algo.id %chin% c("2", "4.1", "4.2") & n_hist > 30 & mean_diff_hist == 0,
         .(algo.id, mean_fun, mean_diff_hist, n_hist,
           rejection = round(100 * rejection, 1))] |>
  _[order(mean_diff_hist, n_hist, algo.id, mean_fun)]

dt_power[algo.id %chin% c("4.1", "4.2") & n_hist > 30 & mean_diff_hist == 0,
         .(algo.id, mean_fun, mean_diff_hist, n_hist,
           rejection = round(100 * rejection, 1))] |>
  _[, range(rejection), by = n_hist]

dt_power[algo.id %chin% c("4.1", "4.2") & n_hist == 120 & mean_diff_hist == 0,
         .(algo.id, mean_fun, mean_diff_hist, n_hist,
           rejection = round(100 * rejection, 1))]

dt_power[algo.id %chin% c("2", "4.1", "4.2") & n_hist == 120 & mean_diff_hist == -2,
         .(algo.id, mean_fun, mean_diff_hist, n_hist,
           rejection = round(100 * rejection, 1))] |>
  _[order(mean_fun, algo.id)]


## rMAP methods under positive historical drift ----

# T1E for rMAP methods (4.1, 4.2) when historical controls have a higher mean
# than the current trial (mean_diff_hist > 0); excluding n_hist = 30
dt_t1e_rmap = dt_t1e[algo.id %chin% c("4.1", "4.2") & n_hist > 30 & mean_diff_hist > 0,
                     .(mean_fun, n_hist, mean_diff_hist, algo.id,
                       rejection = round(100 * rejection, 1))]

# Mean T1E by method, historical sample size, and drift magnitude
dt_t1e_rmap[, mean(rejection), by = .(algo.id, n_hist, mean_diff_hist)][order(mean_diff_hist)]

# Range of T1E across outcome models at maximum drift
dt_t1e_rmap[mean_diff_hist == 3, range(rejection)]

# Difference in T1E between rMAP variants (4.2 minus 4.1) per scenario
dt_t1e_diff = merge(
  dt_t1e_rmap[algo.id == "4.1", .(mean_fun, n_hist, mean_diff_hist, rej_41 = rejection)],
  dt_t1e_rmap[algo.id == "4.2", .(mean_fun, n_hist, mean_diff_hist, rej_42 = rejection)],
  by = c("mean_fun", "n_hist", "mean_diff_hist")
)[, t1e_diff := rej_42 - rej_41]

# Overall mean and range of the T1E difference between variants
dt_t1e_diff[, mean(t1e_diff)]
dt_t1e_diff[, range(t1e_diff)]

# Mean T1E difference by drift magnitude and historical sample size
dt_t1e_diff[, mean(t1e_diff), by = .(mean_diff_hist, n_hist)]


## rMAP methods under negative historical drift ----

# Minimum T1E when historical controls have a lower mean than the current trial
# (mean_diff_hist < 0)
dt_t1e[mean_diff_hist < 0 & algo.id %chin% c("4.1", "4.2"),
       min(100 * rejection),
       by = .(mean_diff_hist, algo.id)]


# Power ----

## Non-borrowing methods ----

# Mean power for MMRM (current) and Splines (current), overall and by outcome model
dt_power[algo.id %chin% c("1", "3"),
         mean(rejection),
         by = algo.id]
dt_power[algo.id %chin% c("1", "3"),
         mean(rejection),
         by = .(algo.id, mean_fun)]


## Borrowing methods at zero drift ----

# Power for borrowing methods when historical and current data are compatible
# (mean_diff_hist = 0); n_hist > 30
dt_power[mean_diff_hist == 0 & n_hist > 30 & algo.id %chin% c("2", "3", "4.1", "4.2"),
         .(mean_fun, n_hist, algo.id, power = round(100 * rejection, 1))]


## Spline methods under negative historical drift ----

# Power for spline methods when historical controls have a lower mean than the current trial

# Moderate negative drift (mean_diff_hist = -1)
dt_power[mean_diff_hist == -1 & n_hist > 30 & algo.id %chin% c("3", "4.1", "4.2"),
         .(mean_fun, n_hist, algo.id, power = round(100 * rejection, 1))]

# Strong negative drift (mean_diff_hist = -3)
dt_power[mean_diff_hist == -3 & n_hist > 30 & algo.id %chin% c("3", "4.1", "4.2"),
         .(mean_fun, n_hist, algo.id, power = round(100 * rejection, 1))]


# Bias ----

dt_bias = merge(dt, scenarios[, .(scenario.id, mean_fun, n_hist, mean_diff_hist, ate_final)], by = "scenario.id") |>
  _[, .(bias = calc_bias(est, ate_final)),
    by = .(scenario.id, mean_fun, n_hist, mean_diff_hist, ate_final, algo.id)]


## Non-borrowing methods (Splines) ----

dt_bias[algo.id == "3",
        .(min_bias = round(min(bias), 2),
          max_bias = round(max(bias), 2),
          mean_bias = round(mean(bias), 2)),
        by = .(ate_final)]

dt_bias[algo.id == "3",
        .(min_bias = round(min(bias), 2),
          max_bias = round(max(bias), 2),
          mean_bias = round(mean(bias), 2)),
        by = .(ate_final, mean_fun)]


## Borrowing methods ----

dt_bias[algo.id %chin% c("2", "4.1", "4.2"),
        .(max_bias = round(max(abs(bias)), 2),
          mean_bias = round(mean(bias), 2)),
        by = .(algo.id, ate_final, mean_diff_hist)] |>
  View()


# "Missing" data ----

dt[is.na(est), .N, by = .(algo.id, scenario.id)] |>
  _[, .()]

# On average, 6 "missing" values.
# The vast majority of these "missing" values is due to issues with running multiple
# Stan models in parallel on the HPC -> "corrupt CSV file"
# Not related to statistical method/computation itself!
dt[, .(num_na = sum(is.na(est))), by = .(scenario.id, algo.id)] |>
  _[, .(mean_na = mean(num_na),
        max_na = max(num_na)),
    by = algo.id]


