# Figure 5, panel A regenerated on the audited 78-landscape panel (R3 1.1; D-4, D-20).
# Panels B and C are single landscapes (beta-carotene out-of-fold, Poelwijk probe) and are
# unaffected by the de-duplication; they are redrawn from the same read-only inputs.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

RO <- file.path(REPO, "figures", "data")

low <- read_csv(file.path(DATA_DIR, "fig5a_loweffd.csv"), show_col_types = FALSE)
stopifnot(nrow(low) >= 18, sum(low$r2_law >= COMPRESS_LINE) == 1)
n_full <- sum(low$r2_law >= COMPRESS_LINE)

pa <- ggplot(low, aes(r2_law)) +
  geom_histogram(binwidth = 0.1, fill = COL_EFF, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = COMPRESS_LINE, linetype = "dashed", colour = "grey40") +
  annotate("text", x = -0.3, y = Inf, vjust = 1.4, hjust = 0, size = 2.1,
           label = sprintf("only %d of %d low-\neff-d landscapes\nreaches 0.7",
                           n_full, nrow(low))) +
  labs(x = expression("compressibility (" * italic(R)[det]^2 * ")"),
       y = expression("landscapes (effective " * italic(d) * " \u2264 6)"),
       title = expression(bold("Low effective ") * bolditalic(d) *
                          bold(" \u2260 guaranteed law")), tag = "a") +
  theme_pub()

oof <- read_csv(file.path(RO, "betacarotene_oof.csv"), show_col_types = FALSE) %>%
  mutate(split = ifelse(grepl("extrap", split), "extrapolation", "interpolation"))
r2det <- 1 - sum((oof$observed - oof$predicted)^2) /
             sum((oof$observed - mean(oof$observed))^2)
pb <- ggplot(oof, aes(observed, predicted, colour = split)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70", linetype = "dashed") +
  geom_point(size = 1.3, alpha = 0.85) +
  scale_colour_manual(values = c(interpolation = COL_EFF, extrapolation = COL_NOM),
                      name = NULL) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = 2.3,
           label = "\u03b2-carotene: titre ~ C + C/B + A\u00b7C") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 3.1, size = 2.3,
           parse = TRUE, label = sprintf("italic(R)[det]^2 == %.2f", r2det)) +
  labs(x = "observed titre", y = "predicted (out-of-fold)",
       title = "A clean compressor", tag = "b") +
  theme_pub() +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))

probe <- read_csv(file.path(RO, "fig4_poelwijk_probe.csv"), show_col_types = FALSE) %>%
  mutate(transform = factor(transform, levels = transform))
x_labs <- c("raw" = "raw", "log" = "log", "rank-normal" = "rank",
            "interpretable (binary, linear+interaction)" = "interpretable")
pc <- ggplot(probe, aes(transform, r2_law)) +
  geom_col(fill = COL_EFF, width = 0.6) +
  geom_hline(aes(yintercept = max(r2_bb)), linetype = "dashed", colour = COL_BB) +
  annotate("text", x = 0.6, y = max(probe$r2_bb) + 0.03, hjust = 0, size = 2,
           label = sprintf("black-box ceiling %.2f", max(probe$r2_bb)), colour = "grey40") +
  geom_text(aes(label = sprintf("%.2f", r2_law)), vjust = -0.4, size = 2) +
  scale_x_discrete(labels = x_labs) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = expression("Poelwijk law " * italic(R)[det]^2),
       title = "A partial compressor", tag = "c") +
  theme_pub()

save_fig((pa | pb | pc) + plot_layout(widths = c(1, 1, 1)), "figure5", 170, 60)
