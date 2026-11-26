# Setup ----

options(box.path = "R")

box::use(
  data.table[...],
  fs,
  ggplot2[...],
  scales[label_percent],
  plyr[mapvalues]
)

box::use(
  simfuns/scenarios[make_scenarios],
  simfuns/metrics[...],
  misc/plotting[pal_oi]
)

scenarios = make_scenarios(
  n_trt = 60, n_ctrl = 30, n_hist = c(30, 60, 120),
  mean_funs = c("lin", "linlog", "quad"),
  ate_final = c(0, -4),
  prob_missing = 0.1,
  mean_diff_hist = seq(-3, 3, by = 1)
)
scenarios[, mean_fun := factor(mean_fun, levels = c("lin", "quad", "linlog"))]

dt = readRDS(fs$path("simulation", "sim_main", "results", "simres_main_2026-11-23", ext = "rds"))

# Quickly check for any missing values
dt[is.na(est), .N, by = .(algo.id, scenario.id)]

# Global default theme
theme_set(
  theme_bw(base_size = 13) +
    theme(
      legend.position = "top",
      axis.title.x = element_text(margin = margin(t = 8, unit = "pt")),
      axis.title.y = element_text(margin = margin(r = 8, unit = "pt"))
    )
)


# Rejection rates ----

## Type 1 error ----

# Calculate t1e and corresponding Monte Carlo standard errors
dt_t1e = dt[scenario.id %in% scenarios[ate_final == 0, scenario.id],
            .(rejection = calc_rejection_rate(pval, level = 0.025),
              num_reps = .N - sum(is.na(est))),
            by = .(scenario.id, algo.id)] |>
  merge(scenarios[ate_final == 0, .(scenario.id, n_hist, mean_fun, mean_diff_hist)], by = "scenario.id") |>
  _[, rejection_se := sqrt((rejection * (1 - rejection)) / num_reps)]

# For plotting, add "out of bounds" labels
dt_t1e[, oob_label := fifelse(
  rejection > 0.12,
  sprintf("%.1f%%", 100* rejection),
  NA_character_
)]

# Prepare data for main plot
dt_t1e_p_main = dt_t1e[n_hist != 30]
dt_t1e_p_main[!is.na(oob_label), `:=`(rejection = NA_real_, rejection_se = NA_real_)]

# Plot
p_t1e_main = ggplot(dt_t1e_p_main, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    position = position_dodge(width = 0.6, preserve = "single"),
    size = 0.4, linewidth = 0.8
  ) +
  geom_text(
    aes(y = 0.12, label = oob_label),
    vjust = 1.5, hjust = 0.8, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      n_hist = as_labeller(
        \(x) paste0("N[hist] == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0.025,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "Type 1 error (in %)",
    #limits = c(0, 0.12),
    breaks = seq(0, 0.125, by = 0.025),
    labels = label_percent(suffix = NULL)
  ) +
  coord_cartesian(ylim = c(0, 0.12)) + 
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  )

# Print plot
print(p_t1e_main)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_t1e_main", ext = "pdf"),
  plot = p_t1e_main,
  width = 13, height = 10
)


## Power ----

# Calculate power and corresponding Monte Carlo standard errors
dt_power = dt[scenario.id %in% scenarios[ate_final == -4, scenario.id],
              .(rejection = calc_rejection_rate(pval, level = 0.025),
                num_reps = .N - sum(is.na(est))),
              by = .(scenario.id, algo.id)] |>
  merge(scenarios[ate_final == -4, .(scenario.id, n_hist, mean_fun, mean_diff_hist)], by = "scenario.id") |>
  _[, rejection_se := sqrt((rejection * (1 - rejection)) / num_reps)]

# For plotting, add "out of bounds" labels
dt_power[, oob_label := fifelse(
  between(rejection, 0.35, 0.9),
  NA_character_,
  sprintf("%.1f%%", 100 * rejection)
)]

# Prepare data for main plot
dt_power_p_main = dt_power[n_hist != 30]
dt_power_p_main[, rejection2 := rejection]
dt_power_p_main[!is.na(oob_label), `:=`(rejection = NA_real_, rejection_se = NA_real_)]

# Plot
p_power_main = ggplot(dt_power_p_main, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    position = position_dodge(width = 0.6, preserve = "single"),
    size = 0.4, linewidth = 0.8
  ) +
  geom_text(
    aes(y = fifelse(rejection2 > 0.5, 0.9, 0.4), label = oob_label),
    vjust = 1.5, hjust = 0.8, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      n_hist = as_labeller(
        \(x) paste0("N[hist] == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "Power (in %)",
    breaks = seq(0.4, 0.9, by = 0.1),
    #limits = c(0.35, 0.9),
    labels = label_percent(suffix = NULL)
  ) +
  coord_cartesian(ylim = c(0.35, 0.9)) + 
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  )

# Print plot
print(p_power_main)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_power_main", ext = "pdf"),
  plot = p_power_main,
  width = 13, height = 10
)


## Type 1 error extended ----

# Prepare data for main plot
dt_t1e_p_main = dt_t1e[n_hist != 30]
dt_t1e_p_main[!is.na(oob_label), `:=`(rejection = NA_real_, rejection_se = NA_real_)]

# Prepare data for extended plot
dt_t1e_p_nhist = dt_t1e[algo.id %chin% c("2", "4.1", "4.2")]
dt_t1e_p_nhist[!is.na(oob_label), `:=`(rejection = NA_real_, rejection_se = NA_real_)]

# Focus here is on how n_hist affects borrowing methods
p_t1e_nhist = ggplot(dt_t1e_p_nhist, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    position = position_dodge(width = 0.5, preserve = "single"),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = 0.12, label = oob_label),
    vjust = 1.5, hjust = 1.2, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      n_hist = as_labeller(
        \(x) paste0("N[hist] == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0.025,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "Type 1 error (in %)",
    #limits = c(0, 0.12),
    breaks = seq(0, 0.125, by = 0.025),
    labels = label_percent(suffix = NULL)
  ) +
  coord_cartesian(ylim = c(0, 0.12)) + 
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(2, 5, 6)),
    labels = c("MMRM (pooled)", "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  )

# Print plot
print(p_t1e_nhist)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_t1e_nhist", ext = "pdf"),
  plot = p_t1e_nhist,
  width = 16, height = 8
)


## Power extended ----

# Prepare data for extended plot
dt_power_p_nhist = dt_power[algo.id %chin% c("2", "4.1", "4.2")]
dt_power_p_nhist[, rejection2 := rejection]
dt_power_p_nhist[!is.na(oob_label), `:=`(rejection = NA_real_, rejection_se = NA_real_)]

# Focus here is on how n_hist affects borrowing methods
p_power_nhist = ggplot(dt_power_p_nhist, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    position = position_dodge(width = 0.5, preserve = "single"),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = fifelse(rejection2 > 0.5, 0.9, 0.4), label = oob_label),
    vjust = 1.5, hjust = 0.9, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      n_hist = as_labeller(
        \(x) paste0("N[hist] == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "Power (in %)",
    breaks = seq(0.4, 0.9, by = 0.1),
    #limits = c(0.35, 0.9),
    labels = label_percent(suffix = NULL)
  ) +
  coord_cartesian(ylim = c(0.35, 0.9)) + 
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(2, 5, 6)),
    labels = c("MMRM (pooled)", "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  )

# Print plot
print(p_power_nhist)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_power_nhist", ext = "pdf"),
  plot = p_power_nhist,
  width = 16, height = 8
)


# Point estimates ----

## Bias ----

# Calculate bias
dt_bias = merge(dt, scenarios[, .(scenario.id, mean_fun, n_hist, mean_diff_hist, ate_final)], by = "scenario.id") |>
  _[, .(bias = calc_bias(est, ate_final)),
    by = .(scenario.id, mean_fun, n_hist, mean_diff_hist, ate_final, algo.id)]
dt_bias[, ate_final := factor(ate_final, levels = c("0", "-4"))]

# Plot
p_bias = ggplot(dt_bias, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_point(
    aes(y = bias),
    position = position_jitterdodge(jitter.width = 0.25),
    alpha = 0.9, size = 3.5
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(ate_final),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      ate_final = as_labeller(
        \(x) paste0("Delta == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "Bias",
    limits = c(-2.5, 2.5),
    breaks = seq(-2, 2, by = 1)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1)))

# Print plot
print(p_bias)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_bias", ext = "pdf"),
  plot = p_bias,
  width = 13, height = 10
)


## MSE ----

# Calculate MSE
dt_mse = merge(dt, scenarios[, .(scenario.id, mean_fun, n_hist, mean_diff_hist, ate_final)], by = "scenario.id") |>
  _[, .(mse = calc_mse(est, ate_final)),
    by = .(scenario.id, mean_fun, n_hist, mean_diff_hist, algo.id)]

# Plot
p_mse = ggplot(dt_mse, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_point(
    aes(y = mse),
    position = position_jitterdodge(jitter.width = 0.25),
    alpha = 0.9, size = 3.5
  ) +
  facet_wrap(
    ~mean_fun,
    ncol = 1,
    labeller = labeller(
      mean_fun = c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")
    )
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(name = "Mean squared error") +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1)))

# Print plot
print(p_mse)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_mse", ext = "pdf"),
  plot = p_mse,
  width = 10, height = 12
)


# Credible intervals ----

# Calculate CI operating characteristics
dt_ci = merge(dt, scenarios[, .(scenario.id, ate_final)]) |>
  _[, .(ci_coverage = calc_ci_coverage(ci_lower, ci_upper, ate_final),
        ci_mean_width = calc_ci_mean_width(ci_lower, ci_upper),
        se_ci_mean_width = sd(ci_upper - ci_lower, na.rm = TRUE)),
    by = .(scenario.id, algo.id)] |>
  merge(scenarios)
dt_ci[, ate_final := factor(ate_final, levels = c("0", "-4"))]

# For plotting, add "out of bounds" labels
dt_ci[, oob_label := fifelse(
  ci_coverage < 0.84,
  sprintf("%.1f%%", 100 * ci_coverage),
  NA_character_
)]


## Coverage ----

# For organizing overlapping "out of bounds" labels
dt_ci[, oob_pos := NA_real_]
dt_ci[!is.na(oob_label),
      oob_pos := mapvalues(frank(ci_coverage), from = 1:3, to = c(0.825, 0.8375, 0.85)),
      by = .(algo.id, ate_final,  mean_diff_hist, mean_fun)]

# Plot for CI coverage
p_ci_coverage = ggplot(dt_ci, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_point(
    aes(y = ci_coverage),
    data = dt_ci[ci_coverage >= 0.84],
    position = position_jitterdodge(jitter.width = 0.25),
    alpha = 0.9, size = 3.5
  ) +
  geom_text(
    aes(y = oob_pos, label = oob_label),
    vjust = -0.5, hjust = 0.8, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(ate_final),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      ate_final = as_labeller(
        \(x) paste0("Delta == ", x),
        default = label_parsed
      )
    )
  ) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed",
    alpha = 0.5
  ) +
  # Axes and legend
  scale_x_continuous(
    name = "Mean difference at final visit",
    breaks = seq(-3, 3, by = 1)
  ) +
  scale_y_continuous(
    name = "CI coverage (in %)",
    limits = c(0.825, 0.975),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1)))

# Print plot
print(p_ci_coverage)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_ci_coverage", ext = "pdf"),
  plot = p_ci_coverage,
  width = 13, height = 10
)

## Mean CI width ----

# Plot for mean CI widths
# Considering only perfect scenarios
p_ci_width = ggplot(dt_ci[mean_diff_hist == 0], aes(x = factor(n_hist), y = ci_mean_width, color = algo.id)) +
  geom_pointrange(
    aes(
      y = ci_mean_width,
      ymin = ci_mean_width - 1.96 * se_ci_mean_width,
      ymax = ci_mean_width + 1.96 * se_ci_mean_width
    ),
    position = position_dodge(width = 0.5, preserve = "single"),
    size = 0.7, linewidth = 0.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(ate_final),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log", quad = "Quadratic")),
      ate_final = as_labeller(
        \(x) paste0("Delta == ", x),
        default = label_parsed
      )
    )
  ) +
  # Axes and legend
  scale_x_discrete(
    name = "Historical control sample size"
  ) +
  scale_y_continuous(
    name = "Average CI width"
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)")
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1)))

# Print plot
print(p_ci_width)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_ci_width", ext = "pdf"),
  plot = p_ci_width,
  width = 10, height = 8
)


# R-hat ----

dt_rhat = dt[!(algo.id %chin% c("1", "2")) & !is.na(rhat)] |>
  merge(scenarios[, .(scenario.id, ate_final)])
dt_rhat = dt_rhat[, .(m = mean(rhat),
                      q025 = quantile(rhat, probs = 0.025),
                      q975 = quantile(rhat, probs = 0.975)),
                  by = .(scenario.id, ate_final, algo.id)]
dt_rhat[, ate_final := factor(ate_final, levels = c("0", "-4"))]

p_rhat = ggplot(dt_rhat, aes(y = algo.id, color = algo.id)) +
  geom_pointrange(
    aes(x = m, xmin = q025, xmax = q975),
    position = position_jitter(height = 0.3),
    alpha = 0.3
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(3, 5, 6))
  ) +
  scale_x_continuous(
    name = "R-hat convergence diagnostic"
  ) +
  scale_y_discrete(
    name = NULL,
    limits = rev(c("3", "4.1", "4.2")),
    labels = rev(c("Splines (current)", "Splines rMAP (q = 1/4)", "Splines rMAP (q = 1/8)"))
  ) +
  theme(legend.position = "none")

print(p_rhat)

ggsave(
  fs$path("simulation", "sim_main", "results", "plot_rhat", ext = "pdf"),
  plot = p_rhat,
  width = 10, height = 6
)
