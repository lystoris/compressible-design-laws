# Figure 7. The diagnostic is estimator-independent and works prospectively.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

# ---------------------------------------------------------------- (A) recovery
a <- read_csv(file.path(DATA_DIR, "fig7a_recovery.csv"), show_col_types = FALSE) %>%
  mutate(family = factor(LAB_FAM[family], levels = unname(LAB_FAM)),
         estimator = factor(estimator, levels = c("rf", "perm", "varpart", "sobol")))
amed <- a %>% group_by(family, d_eff_set, estimator) %>%
  summarise(med = median(estimate), .groups = "drop")

pA <- ggplot(a, aes(d_eff_set, estimate, colour = estimator)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.22, dodge.width = 0.55,
                                             seed = 1), size = 0.35, alpha = 0.55) +
  geom_line(data = amed, aes(y = med), linewidth = 0.4) +
  geom_point(data = amed, aes(y = med), size = 0.85) +
  facet_wrap(~family, nrow = 1) +
  scale_colour_manual(values = PAL_EST[levels(a$estimator)],
                      labels = LAB_EST[levels(a$estimator)], name = NULL) +
  scale_x_continuous(breaks = c(2, 3, 5, 9)) +
  labs(x = expression("Effective dimensionality set by construction, "*italic(d)[eff]),
       y = expression("Estimated "*italic(d)[eff])) +
  theme_pub() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))

# ---------------------------------------------------------------- (B) agreement
b <- read_csv(file.path(DATA_DIR, "fig7b_agreement.csv"), show_col_types = FALSE) %>%
  mutate(alt = factor(alt, levels = c("perm", "varpart", "sobol")))
blab <- b %>% distinct(alt, rho) %>%
  mutate(lab = sprintf("rho == %.3f", rho),
         panel = sprintf("%s", LAB_EST[as.character(alt)]))
b$panel <- LAB_EST[as.character(b$alt)]
b$panel <- factor(b$panel, levels = LAB_EST[c("perm", "varpart", "sobol")])
blab$panel <- factor(blab$panel, levels = LAB_EST[c("perm", "varpart", "sobol")])

pB <- ggplot(b, aes(eff_d_published, alt_value)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_point(aes(fill = sobol_surrogate_r2_holdout), shape = 21, size = 1.15,
             stroke = 0.15, colour = "grey25") +
  geom_text(data = blab, aes(x = 1.1, y = 120, label = lab), parse = TRUE,
            hjust = 0, vjust = 1, size = 2.3, inherit.aes = FALSE) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_viridis_c(option = "viridis", limits = c(0, 1), oob = scales::squish,
                       name = expression("Sobol surrogate held-out "*italic(R)^2*"  ")) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100), labels = c("1", "3", "10", "30", "100")) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100), labels = c("1", "3", "10", "30", "100")) +
  annotation_logticks(sides = "bl", short = unit(0.4, "mm"), mid = unit(0.4, "mm"),
                      long = unit(0.9, "mm"), linewidth = 0.2, colour = "grey45") +
  labs(x = expression("Published random-forest "*italic(d)[eff]*" (log scale)"),
       y = expression("Alternative "*italic(d)[eff])) +
  theme_pub() +
  theme(legend.position = "top", legend.key.width = unit(11, "mm"),
        legend.key.height = unit(2, "mm"), legend.box.spacing = unit(1, "mm"),
        legend.title = element_text(size = 6, vjust = 1),
        legend.margin = margin(0, 0, 0, 0))

# ---------------------------------------------------------------- (C) prospective
cdat <- read_csv(file.path(DATA_DIR, "fig7c_prospective.csv"), show_col_types = FALSE)
cl <- bind_rows(
  cdat %>% transmute(n_pilot, estimand = "Single pilot",
                     est = single, lo = single_lo, hi = single_hi),
  cdat %>% transmute(n_pilot, estimand = "Replicate-averaged",
                     est = repavg, lo = repavg_lo, hi = repavg_hi)
) %>% mutate(estimand = factor(estimand, levels = c("Single pilot", "Replicate-averaged")))

# The retrospective baseline is computed on each condition's own landscape set, so it
# steps when one landscape leaves the 200-design condition.  Drawn as the set changes.
base <- cdat %>% transmute(n_pilot, retro_matched, n_land) %>% arrange(n_pilot)
seg <- tibble(x = c(42, 145), xend = c(145, 235),
              y = c(base$retro_matched[1], base$retro_matched[4]))

pC <- ggplot(cl, aes(n_pilot, est, colour = estimand, shape = estimand)) +
  annotate("rect", xmin = 42, xmax = 145, ymin = -Inf, ymax = Inf,
           fill = "grey90", alpha = 0.7) +
  geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = y),
               inherit.aes = FALSE, linetype = "22", colour = COL_HL, linewidth = 0.4) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.025, linewidth = 0.35,
                position = position_dodge(width = 0.045)) +
  geom_line(linewidth = 0.4, position = position_dodge(width = 0.045)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.045), fill = "white") +
  annotate("text", x = 83, y = -0.235, label = "ranks reliably, compresses the scale",
           size = 2.1, colour = "grey30") +
  annotate("text", x = 43, y = -0.985, hjust = 0, size = 2.0, colour = COL_HL,
           lineheight = 1.05,
           label = paste0("Dashed: retrospective full-data value on the same landscapes\n",
                          sprintf("(\u2212%.3f on %d; \u2212%.3f on the %d that reach a 200-design pilot)",
                                  abs(base$retro_matched[1]), base$n_land[1],
                                  abs(base$retro_matched[4]), base$n_land[4]))) +
  scale_x_log10(breaks = c(50, 80, 100, 200), labels = c("50", "80", "100", "200")) +
  scale_colour_manual(values = c("Single pilot" = COL_EFF,
                                 "Replicate-averaged" = COL_NOM), name = NULL) +
  scale_shape_manual(values = c("Single pilot" = 16, "Replicate-averaged" = 21),
                     name = NULL) +
  coord_cartesian(xlim = c(42, 235), ylim = c(-1.02, -0.20)) +
  labs(x = "Pilot size (designs)",
       y = expression(atop("Partial Spearman "*rho*", held-out",
                           "compressibility vs pilot "*italic(d)[eff]))) +
  theme_pub() +
  theme(legend.position = "top", legend.box.spacing = unit(1, "mm"),
        legend.margin = margin(0, 0, 0, 0))

fig <- (pA / pB / pC) +
  plot_layout(heights = c(1, 1, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10, face = "bold"))

save_fig(fig, "figure7", 174, 180)
