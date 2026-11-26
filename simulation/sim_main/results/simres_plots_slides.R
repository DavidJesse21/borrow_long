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
  rejection > 0.1,
  sprintf("%.1f%%", 100* rejection),
  NA_character_
)]

# Plot
p_t1e_slides = ggplot(
  dt_t1e[n_hist != 30 & mean_fun != "quad"],
  aes(x = mean_diff_hist, color = algo.id)
) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_t1e[n_hist != 30 & mean_fun != "quad" & is.na(oob_label)],
    position = position_dodge(width = 0.6),
    size = 0.4, linewidth = 0.8
  ) +
  geom_text(
    aes(y = 0.1125, label = oob_label),
    vjust = 1.5, hjust = 0.8, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log")),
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
print(p_t1e_slides)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_t1e_slides", ext = "pdf"),
  plot = p_t1e_slides,
  width = 12, height = 6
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
p_power_slides = ggplot(
  dt_power[n_hist != 30 & mean_fun != "quad"],
  aes(x = mean_diff_hist, color = algo.id)
) +
  # Main plot elements
  geom_pointrange(
    aes(y = rejection, ymin = rejection - 1.96 * rejection_se, ymax = rejection + 1.96 * rejection_se),
    data = dt_power[n_hist != 30 & mean_fun != "quad" & is.na(oob_label)],
    position = position_dodge(width = 0.6),
    size = 0.4, linewidth = 0.8
  ) +
  geom_text(
    aes(y = fifelse(rejection > 0.5, 0.9, 0.4), label = oob_label),
    vjust = 1.5, hjust = 0.8, show.legend = FALSE, size = 3.8
  ) +
  facet_grid(
    rows = vars(mean_fun),
    cols = vars(n_hist),
    labeller = labeller(
      mean_fun = as_labeller(c(lin = "Linear", linlog = "Linear-Log")),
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
print(p_power_slides)

# Save plot as pdf
ggsave(
  fs$path("simulation", "sim_main", "results", "plot_power_slides", ext = "pdf"),
  plot = p_power_slides,
  width = 12, height = 6
)
