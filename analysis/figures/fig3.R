source("analysis/figures/theme_rev.R")
DATA_DIR <- file.path(REPO,"results","plot-inputs")

# sweep_grid.csv: this repo's regenerated sweep (scripts/run_sweep.py --traj t3 -> results/sweep_grid.csv)
sweep <- read_csv(file.path("results", "sweep_grid.csv"),
  show_col_types = FALSE
)
eff <- read_csv(file.path(DATA_DIR, "fig2_effdim_pooled.csv"), show_col_types = FALSE)
eta <- read_csv(file.path(DATA_DIR, "fig2_eta2.csv"), show_col_types = FALSE)

# compressibility floored at 0 for display (negative R2det = incompressible)
sweep <- sweep %>% mutate(comp = pmax(r2_law, 0))

# (a) compressibility falls with nominal dimensionality (by epistasis order k)
sa <- sweep %>%
  group_by(d, k) %>%
  summarise(r2 = median(comp, na.rm = TRUE), .groups = "drop")
pa <- ggplot(sa, aes(d, r2, colour = factor(k), group = k)) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1) +
  scale_x_log10() +
  ylim(0, 1) +
  scale_colour_brewer(palette = "YlOrRd", name = expression("epistasis " * italic(k))) +
  labs(
    x = expression("design dimensionality " * italic(d)), y = expression("compressibility (" * R[det]^2 * ", floored)"),
    title = "Compressibility falls with dimensionality", tag = "a"
  ) +
  theme_pub() +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))

# (b) compressibility predicts selection success (audited cluster-robust rho)
sb <- sweep %>% mutate(sel = 1 - law_top1_regret)
pb <- ggplot(sb, aes(comp, sel)) +
  geom_point(colour = COL_EFF, alpha = 0.4, size = 0.8) +
  geom_smooth(method = "lm", colour = COL_HL, fill = "grey70", linewidth = 0.5) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  annotate("text",
    x = 0.96, y = 0.06, hjust = 1, size = 2.3,
    label = "Spearman ρ = 0.704 (raw R²)\ncluster permutation p = 5.0e-6"
  ) +
  labs(
    x = expression("compressibility (" * R[det]^2 * ", floored)"), y = "selection success (1 − top-1 regret)",
    title = "Equation accuracy and selection", tag = "b"
  ) +
  theme_pub()

# (c) DECOUPLING: compressibility vs effective d SET by decoys, faceted by generator family
# Original archived summaries.
fam_lab <- c(additive_linear = "additive", additive = "additive",
             michaelis_menten = "Michaelis-Menten", random_gp = "random GP")
pc <- ggplot(eff, aes(factor(d_eff), r2_law)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, fill = "grey92") +
  stat_summary(fun = median, geom = "line", aes(group = 1), colour = COL_EFF, linewidth = 0.6) +
  facet_wrap(~family, nrow = 1, labeller = as_labeller(fam_lab)) +
  labs(
    x = "effective dimensionality (set by inert decoys)", y = expression(R[det]^2),
    title = expression(bold("Accuracy by effective ") * bolditalic(d)), tag = "c"
  ) +
  theme_pub() +
  theme(strip.text = element_text(size = 6, face = "bold"))

# (d) compressibility is flat in nominal d: eta^2(effective) vs eta^2(nominal)
ed <- eta %>%
  tidyr::pivot_longer(c(eta2_eff, eta2_nom), names_to = "axis", values_to = "eta2") %>%
  mutate(axis = recode(axis, eta2_eff = "effective d", eta2_nom = "nominal d"))
pd2 <- ggplot(ed, aes(family, eta2, fill = axis)) +
  stat_summary(fun = median, geom = "col", position = position_dodge(0.7), width = 0.6) +
  geom_point(aes(group = axis), position = position_dodge(0.7), size = 0.6, colour = "grey30") +
  scale_fill_manual(values = c("effective d" = COL_EFF, "nominal d" = COL_NOM), name = NULL,
    breaks = c("effective d", "nominal d"),
    labels = expression("effective " * italic(d), "nominal " * italic(d))) +
  scale_x_discrete(labels = fam_lab) +
  labs(
    x = NULL, y = expression("variance explained (" * eta^2 * ")"),
    title = expression(bold("Nominal ") * bolditalic(d) * bold(" and effective d")), tag = "d"
  ) +
  theme_pub() +
  theme(
    legend.position = c(0.98, 1.1), legend.justification = c(1, 1),
    axis.text.x = element_text(size = 6.8)
  )

fig <- (pa | pb) / (pc | pd2) + plot_layout(heights = c(1, 1))
save_fig(fig, "figure3", width_mm = 140, height_mm = 140)
