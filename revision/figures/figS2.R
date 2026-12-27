# Figure S2. The curated panel of twelve datasets under the confound ladder.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

NICE <- c("beta-carotene" = "\u03b2-carotene", "tryptophan" = "tryptophan",
          "limonene" = "limonene", "isoprenol" = "isoprenol", "jervis-RBS" = "jervis RBS",
          "vanlent-pCA" = "van Lent pCA", "vanlent-simulator" = "simulator",
          "poelwijk" = "poelwijk RFP", "gb1" = "GB1", "avgfp" = "avGFP",
          "aav" = "AAV capsid", "pca-paperA" = "pCA (Moreno-Paz)")

# ------------------------------------------------------------------ (A) scatter
a <- read_csv(file.path(DATA_DIR, "figS2a_curated.csv"), show_col_types = FALSE) %>%
  mutate(nice = NICE[legacy], traj = LAB_TRAJ[traj])
ann <- a %>% group_by(traj) %>%
  summarise(rho = cor(r2, eff_d, method = "spearman"),
            p = cor.test(r2, eff_d, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(lab = sprintf("rho == %.3f ~ ',' ~ italic(p) == %.3f", rho, p))

pA <- ggplot(a, aes(eff_d, r2)) +
  geom_hline(yintercept = COMPRESS_LINE, linetype = "22", colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
  geom_smooth(method = "lm", se = FALSE, colour = COL_EFF, linewidth = 0.4,
              formula = y ~ x) +
  geom_point(size = 1.3, colour = COL_HL) +
  geom_text_repel(aes(label = nice), size = 1.9, colour = "grey25", seed = 7,
                  min.segment.length = 0.15, segment.size = 0.2, max.overlaps = 30,
                  force = 7, force_pull = 0.4, box.padding = 0.32, point.padding = 0.12,
                  max.time = 2, max.iter = 30000) +
  geom_text(data = ann, aes(x = 60, y = -0.40, label = lab), parse = TRUE,
            hjust = 1, size = 2.2, inherit.aes = FALSE) +
  annotate("text", x = 55, y = COMPRESS_LINE + 0.035, label = "full compression",
           hjust = 1, size = 1.9, colour = "grey45") +
  facet_wrap(~traj, nrow = 1) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50)) +
  labs(x = expression("Effective dimensionality "*italic(d)[eff]*" (log scale)"),
       y = expression("Compressibility (held-out "*italic(R)[det]^2*")")) +
  theme_pub()

# ------------------------------------------------------------------ (B) ladder
SPEC <- c(A0_raw_effd = "No control", A0b_effd_given_nomd = "+ nominal d",
          A3_effd_given_r2bb = "+ black-box ceiling", A4_effd_given_all4 = "All four controls")
b <- read_csv(file.path(DATA_DIR, "figS2b_ladder.csv"), show_col_types = FALSE) %>%
  mutate(spec = factor(SPEC[Specification], levels = rev(unname(SPEC))),
         traj = LAB_TRAJ[paste0("t", sub("^t", "", Trajectory))])
if (all(is.na(b$traj))) b$traj <- LAB_TRAJ[as.character(b$Trajectory)]

pB <- ggplot(b, aes(rho, spec, colour = traj, shape = traj)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = `95% CI lower`, xmax = `95% CI upper`), height = 0.22,
                 linewidth = 0.35, position = position_dodge(width = 0.62)) +
  geom_point(size = 1.4, position = position_dodge(width = 0.62)) +
  scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  coord_cartesian(xlim = c(-1.05, 1.05)) +
  labs(x = expression("Spearman "*rho*" (or partial "*rho*"), with 95% bootstrap interval"),
       y = NULL) +
  theme_pub() + theme(legend.position = "top", legend.box.spacing = unit(1, "mm"))

# ------------------------------------------------------------------ (C) leave-one-out
cc <- read_csv(file.path(DATA_DIR, "figS2c_loo.csv"), show_col_types = FALSE) %>%
  mutate(nice = NICE[dropped], traj = LAB_TRAJ[traj])
ord <- cc %>% group_by(nice) %>% summarise(m = mean(rho)) %>% arrange(m) %>% pull(nice)
cc$nice <- factor(cc$nice, levels = ord)
full <- cc %>% distinct(traj, full_rho)

pC <- ggplot(cc, aes(rho, nice, colour = traj, shape = traj)) +
  geom_vline(data = full, aes(xintercept = full_rho, colour = traj),
             linetype = "22", linewidth = 0.3, show.legend = FALSE) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(x = expression("Raw Spearman "*rho*" with the named landscape removed"),
       y = "Landscape removed") +
  theme_pub() + theme(legend.position = "top", legend.box.spacing = unit(1, "mm"),
                      panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.2))

fig <- (pA / pB / pC) + plot_layout(heights = c(1.05, 0.72, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10, face = "bold"))
save_fig(fig, "figureS2", 174, 185)
