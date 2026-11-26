options(box.path = "R")

box::use(
  data.table[...],
  ggplot2[...],
  splines[ns],
  splines2[nsk],
  fs
)

box::use(
  misc/plotting[pal_oi]
)

make_splines_dt = function(x, spline_fun, name_x) {
  dt = as.data.table(spline_fun(x))
  set(dt, j = name_x, value = x)
  dt = melt(dt, id.vars = name_x, variable.name = "bfun")
  return(dt)
}

x = seq(0, 50, by = 0.5)

dt_ns = make_splines_dt(x, \(x) ns(x, knots = c(16, 32), Boundary.knots = c(0, 48)), "time")
dt_ns[, basis := "ns"]
dt_nsk = make_splines_dt(x, \(x) nsk(x, knots = c(16, 32), Boundary.knots = c(0, 48)), "time")
dt_nsk[, basis := "nsk"]
dt = rbindlist(list(dt_ns, dt_nsk))
dt[, basis := factor(
  basis,
  levels = c("ns", "nsk"),
  labels = c("Standard basis", "Value-at-knot basis")
)]

axis_title_margins = theme(
  axis.title.x = element_text(margin = margin(t = 8, unit = "pt")),
  axis.title.y = element_text(margin = margin(r = 8, unit = "pt"))
)

ggplot(dt, aes(x = time, y = value, color = bfun)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ basis, labeller = label_value) +
  geom_vline(
    xintercept = c(16, 32),
    linetype = "dashed", color = "grey40"
  ) +
  geom_vline(
    xintercept = 48,
    linetype = "dashed", color = "grey40", linewidth = 0.9
  ) +
  geom_hline(
    yintercept = c(0, 1),
    linetype = "dashed", color = "grey40"
  ) +
  scale_x_continuous(
    name = "Time (weeks)",
    breaks = seq(0, 48, by = 8),
    expand = c(0, 0)
  ) +
  scale_color_discrete(
    name = "Basis function",
    palette = pal_oi(1:3)
  ) +
  scale_y_continuous(
    name = "Value",
    breaks = seq(-0.5, 1.25, by = 0.25),
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0, 1),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.2), colour = NA)
  ) +
  axis_title_margins

ggsave(
  fs$path("reports", "fig_splines", "splines", ext = "pdf"),
  width = 12, height = 4
)
