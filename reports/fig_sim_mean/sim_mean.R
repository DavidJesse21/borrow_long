options(box.path = "R")

box::use(
  data.table[...],
  ggplot2[...],
  fs
)

box::use(
  simfuns/scenarios[make_scenarios, make_sim_args],
  simfuns/sim_data[sim_data_long],
  misc/plotting[pal_oi]
)


# Make scenario table
scenarios = make_scenarios(
  n_trt = 60, n_ctrl = 30, n_hist = 30,
  mean_funs = c("lin", "linlog", "quad"),
  ate_final = 0,
  prob_missing = 0,
  mean_diff_hist = seq(-4, 3, by = 1)
)

# Create data for plotting
dt_funs = lapply(
  1:nrow(scenarios),
  function(i) {
    fun_name = scenarios[i, mean_fun]
    mean_diff = scenarios[i, mean_diff_hist]
    
    sim_args = make_sim_args(
      scenarios[i],
      tseq = 0:6 * 8,
      fun_tjitter = \(x) x,
      y0 = 30,
      y_ctrl = if (fun_name == "quad") c(24.2, 22) else 22,
      sds = seq(6.3, 9, length.out = 7),
      base_cors = seq(0.875, 0.95, length.out = 6)
    )
    
    fun = sim_args$li_fun_mean[[3]]
    
    time = 0:48
    
    dt = data.table(
      time = 0:48,
      fun = fun_name,
      mean_diff = mean_diff,
      y = fun(time)
    )
    
    return(dt)
  }
) |>
  rbindlist()

# For plotting
dt_funs[, fun := factor(
  fun,
  levels = c("lin", "quad", "linlog"),
  labels = c("Linear", "Quadratic", "Linear-log")
)]

# Plot
ggplot(dt_funs, aes(x = time, y = y, group = factor(mean_diff))) +
  geom_line(
    aes(alpha = 1 / (abs(mean_diff) + 1)),
    color = pal_oi("blue"), linewidth = 0.8
  ) +
  facet_wrap(~ fun, ncol = 3) +
  scale_alpha(
    name = "Absolute difference at week 48",
    range = c(0.2, 1),
    breaks = dt_funs[, rev(1 / (unique(abs(mean_diff)) + 1))],
    labels = dt_funs[, rev(unique(abs(mean_diff)))]
  ) +
  scale_y_continuous(
    name = "Value",
    breaks = seq(16, 30, by = 2),
    limits = c(17, 30)
  ) +
  scale_x_continuous(
    name = "Time (weeks)",
    breaks = seq(0, 48, by = 8)
  ) +
  theme_bw(base_size = 14) +
  theme(
    # Padding of axis titles
    axis.title.x = element_text(margin = margin(t = 8, unit = "pt")),
    axis.title.y = element_text(margin = margin(r = 8, unit = "pt")),
    # Legend
    legend.position = "inside",
    legend.position.inside = c(0, 0),
    legend.justification = c(0, 0),
    legend.title.position = "top",
    legend.title = element_text(hjust = 0),
    legend.background = element_rect(fill = alpha("white", 0.2), colour = NA),
    legend.direction = "horizontal",
    legend.box = "horizontal"
  )

ggsave(
  fs$path("reports", "fig_sim_mean", "sim_mean", ext = "pdf"),
  width = 12, height = 4
)
