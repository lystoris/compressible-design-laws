# Figure 2, regenerated from the audited 78-landscape pipeline (R3 1.1, SI S5).
# The submitted version mixed rounds: panel A came from a round-03 anchor table while
# panel B already used the audited population.  Both now come from the same round.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

NICE <- c("beta-carotene" = "\u03b2-carotene", "isoprenol" = "isoprenol",
          "limonene" = "limonene", "tryptophan" = "tryptophan")
FLOOR <- -0.45          # display floor; tryptophan's ratio is far below it and is labelled

a <- read_csv(file.path(DATA_DIR, "fig2a_anchors.csv"), show_col_types = FALSE) %>%
  mutate(nice = NICE[id])
al <- bind_rows(
  a %>% transmute(nice, metric = "absolute R2det", value = r2_law, true = r2_law),
  a %>% transmute(nice, metric = "ratio to black box", value = pmax(lam, FLOOR), true = lam)
) %>% mutate(
  metric = factor(metric, levels = c("absolute R2det", "ratio to black box")),
  nice = factor(nice, levels = a$nice[order(a$r2_law)]),
  clipped = true < FLOOR)

pa <- ggplot(al, aes(nice, value, fill = metric)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
  geom_col(position = position_dodge(0.7), width = 0.62) +
  geom_hline(yintercept = COMPRESS_LINE, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_text(data = subset(al, clipped), aes(y = FLOOR + 0.03, label = sprintf("%.2f", true)),
            position = position_dodge(0.7), vjust = 0, size = 1.9, colour = "grey20") +
  annotate("text", x = 0.62, y = COMPRESS_LINE + 0.035, hjust = 0, size = 1.9,
           colour = "grey45", label = "full compression") +
  scale_fill_manual(values = c(`absolute R2det` = COL_EFF, `ratio to black box` = COL_NOM),
                    name = NULL,
                    labels = c(expression("absolute "*italic(R)[det]^2), "ratio to black box")) +
  coord_cartesian(ylim = c(FLOOR, 1.05)) +
  labs(x = NULL, y = "compressibility metric", tag = "a",
       title = "A ratio metric hides incompressibility") +
  theme_pub() +
  theme(legend.position = c(0.02, 0.99), legend.justification = c(0, 1),
        legend.background = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1))

b <- read_csv(file.path(DATA_DIR, "fig2b_population.csv"), show_col_types = FALSE)
pb <- ggplot(b, aes(r2_bb, r2_law, colour = domain)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey75", linetype = "22", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.25) +
  geom_point(alpha = 0.8, size = 1.1) +
  scale_colour_manual(values = PAL_DOMAIN, name = "domain") +
  annotate("text", x = 0.04, y = 0.93, hjust = 0, size = 1.9, colour = "grey35",
           lineheight = 1.05,
           label = "ratio = law / black box\nmisleads when the black box is weak") +
  labs(x = expression("black-box ceiling ("*italic(R)[det]^2*")"),
       y = expression("law compressibility ("*italic(R)[det]^2*")"),
       tag = "b", title = sprintf("Use the absolute metric (n = %d)", nrow(b))) +
  theme_pub() +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.background = element_blank())

save_fig(pa | pb, "figure2", 174, 70)
