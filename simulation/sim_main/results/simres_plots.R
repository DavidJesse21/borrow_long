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

dt = readRDS(fs$path("simulation", "sim_main", "results", "simres_main_2026-08-07", ext = "rds"))

theme_set(
  theme_bw() +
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
  rejection > 0.1,
  sprintf("%.1f%%", 100* rejection),
  NA_character_
)]

# Plot
p_t1e_main = ggplot(dt_t1e[n_hist != 30], aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_t1e[n_hist != 30 & is.na(oob_label)],
    position = position_dodge(width = 0.6),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = 0.1125, label = oob_label),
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
    limits = c(0, 0.1125),
    breaks = seq(0, 0.125, by = 0.025),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (1)", "Splines rMAP (2)")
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
  between(rejection, 0.365, 0.88),
  NA_character_,
  sprintf("%.1f%%", 100 * rejection)
)]

# Plot
p_power_main = ggplot(dt_power[n_hist != 30], aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_power[n_hist != 30 & is.na(oob_label)],
    position = position_dodge(width = 0.6),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = fifelse(rejection > 0.5, 0.9, 0.4), label = oob_label),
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
    limits = c(0.35, 0.9),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (1)", "Splines rMAP (2)")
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

# Focus here is on how n_hist affects borrowing methods
p_t1e_nhist = ggplot(dt_t1e[algo.id %chin% c("2", "4.1", "4.2")], aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_t1e[algo.id %chin% c("2", "4.1", "4.2") & is.na(oob_label)],
    position = position_dodge(width = 0.5),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = 0.1125, label = oob_label),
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
    limits = c(0, 0.1125),
    breaks = seq(0, 0.125, by = 0.025),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(2, 5, 6)),
    labels = c("MMRM (pooled)", "Splines rMAP (1)", "Splines rMAP (2)")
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

# Focus here is on how n_hist affects borrowing methods
p_power_nhist = ggplot(dt_power[algo.id %chin% c("2", "4.1", "4.2")], aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_power[algo.id %chin% c("2", "4.1", "4.2") & is.na(oob_label)],
    position = position_dodge(width = 0.5),
    size = 0.5, linewidth = 0.8
  ) +
  geom_text(
    aes(y = fifelse(rejection > 0.5, 0.9, 0.4), label = oob_label),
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
    limits = c(0.35, 0.9),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(2, 5, 6)),
    labels = c("MMRM (pooled)", "Splines rMAP (1)", "Splines rMAP (2)")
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
    limits = c(-1.5, 1.5),
    breaks = seq(-1.5, 1.5, by = 0.5)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (1)", "Splines rMAP (2)")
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
  scale_y_continuous(name = "Mean squared error", limits = c(1.25, 4.25)) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (1)", "Splines rMAP (2)")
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
  ci_coverage < 0.87,
  sprintf("%.1f%%", 100 * ci_coverage),
  NA_character_
)]


## Coverage ----

# For organizing overlapping "out of bounds" labels
dt_ci[, oob_pos := NA_real_]
dt_ci[!is.na(oob_label),
      oob_pos := mapvalues(frank(ci_coverage),from = 1:3, to = c(0.85, 0.8625, 0.875)),
      by = .(algo.id, ate_final,  mean_diff_hist, mean_fun)]

# Plot for CI coverage
p_ci_coverage = ggplot(dt_ci, aes(x = mean_diff_hist, color = algo.id)) +
  # Main plot elements
  geom_point(
    aes(y = ci_coverage),
    data = dt_ci[ci_coverage >= 0.87],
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
    limits = c(0.85, 1),
    labels = label_percent(suffix = NULL)
  ) +
  scale_color_discrete(
    name = NULL,
    palette = pal_oi(c(1:3, 5:6)),
    labels = c("MMRM (current)", "MMRM (pooled)", "Splines (current)",
               "Splines rMAP (1)", "Splines rMAP (2)")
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
    position = position_dodge(width = 0.5),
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
               "Splines rMAP (1)", "Splines rMAP (2)")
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
