# Table-of-contents graphic: 80 x 40 mm, the paper's central claim in one panel.
# Effective dimensionality against compressibility over the audited 78 landscapes,
# with the full-compression line and the one landscape that clears it labelled.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(readr)})

d <- read_csv(file.path(DATA_DIR, "fig4_population.csv"), show_col_types = FALSE) |>
  mutate(domain = factor(domain, levels = c("metabolic", "protein", "simulator")))
stopifnot(nrow(d) == 78)
# every landscape must be inside the drawn range: a TOC panel must not clip data
stopifnot(all(d$eff_d >= 0.9 & d$eff_d <= 130), all(d$r2_law >= -0.28 & d$r2_law <= 1.02))

lab <- d |> filter(r2_law >= COMPRESS_LINE)
stopifnot(nrow(lab) == 1)

p <- ggplot(d, aes(eff_d, r2_law)) +
  annotate("rect", xmin = 0.9, xmax = 130, ymin = COMPRESS_LINE, ymax = 1.02,
           fill = "#2C7FB5", alpha = 0.07) +
  geom_hline(yintercept = COMPRESS_LINE, linetype = "22", linewidth = 0.3,
             colour = COL_HL) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = COL_EFF,
              linewidth = 0.45, alpha = 0.9) +
  geom_point(aes(fill = domain), shape = 21, size = 1.5, stroke = 0.2,
             colour = "white", alpha = 0.95) +
  geom_text(data = lab, aes(label = id), hjust = -0.18, vjust = 0.4,
            size = 2.1, colour = COL_HL) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100), limits = c(0.9, 130)) +
  scale_fill_manual(values = PAL_DOMAIN, guide = "none") +
  annotate("text", x = 125, y = 0.985, hjust = 1, vjust = 1, size = 2.1,
           colour = COL_EFF, fontface = "bold", label = "compresses") +
  annotate("text", x = 120, y = -0.22, hjust = 1, vjust = 0, size = 2.1,
           colour = "#555555", label = "\u03c1 = \u22120.74") +
  labs(x = expression("effective dimensionality, " * italic(d)["eff"]),
       y = expression("compressibility (" * italic(R)["det"]^2 * ")")) +
  coord_cartesian(ylim = c(-0.28, 1.02), expand = FALSE) +
  theme_pub(base = 7) +
  theme(plot.margin = margin(2, 3, 1, 1))

save_fig(p, "toc-graphic", 80, 40)
cat("TOC graphic written: 80 x 40 mm\n")
