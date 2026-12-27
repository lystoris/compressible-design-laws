# Figure S4. Held-out predictions for representative recovered laws.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

NICE <- c("beta-carotene" = "\u03b2-carotene", "pca-paperA" = "pCA (Moreno-Paz 2024)",
          "RL20_AQUAE_Tsuboyama_2023_1GYZ" = "RL20 (Tsuboyama 2023)",
          "vanlent-simulator" = "simulator (van Lent 2023)",
          "poelwijk" = "RFP (Poelwijk 2019)", "isoprenol" = "isoprenol",
          "limonene" = "limonene", "tryptophan" = "tryptophan (GFP reporter)",
          "SPG1_STRSG_Olson_2014" = "SPG1 (Olson 2014)", "gb1" = "GB1 (Wu 2016)",
          "PHOT_CHLRE_Chen_2023" = "PHOT (Chen 2023)",
          "DLG4_HUMAN_Faure_2021" = "DLG4 (Faure 2021)",
          "D7PM05_CLYGR_Somermeyer_2022" = "D7PM05 (Somermeyer 2022)",
          "avgfp" = "avGFP (Sarkisyan 2016)")

hp   <- read_csv(file.path(DATA_DIR, "figS4_heldout.csv"), show_col_types = FALSE)
laws <- read_csv(file.path(DATA_DIR, "figS4_laws.csv"), show_col_types = FALSE)

meta <- laws %>%
  transmute(id = Landscape, eff_d = `Effective d`,
            r2 = `Held-out R2det (this run)`, law = Law) %>%
  mutate(nice = NICE[id],
         wrapped = vapply(law, function(z) paste(strwrap(z, width = 31), collapse = "\n"),
                          character(1)),
         strip = sprintf(
           'atop(bold("%s"), italic(d)["eff"]=="%.2f"*","~~italic(R)["det"]^2=="%.3f")',
           nice, eff_d, r2))
stopifnot(!any(is.na(meta$nice)))

meta <- meta %>% arrange(eff_d)
hp <- hp %>% inner_join(meta, by = "id") %>%
  mutate(strip = factor(strip, levels = meta$strip))
lab <- meta %>% mutate(strip = factor(strip, levels = meta$strip))

# Per-panel limits so the identity line is meaningful on each scale.
rng <- hp %>% group_by(strip) %>%
  summarise(lo = min(c(observed, predicted)), hi = max(c(observed, predicted)),
            .groups = "drop")
lab <- lab %>% left_join(rng, by = "strip")

p <- ggplot(hp, aes(observed, predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_point(aes(colour = factor(fold)), size = 0.3, alpha = 0.45, stroke = 0) +
  geom_text(data = lab, aes(x = lo, y = hi, label = wrapped), hjust = 0, vjust = 1,
            size = 1.5, family = "mono", colour = "grey20", lineheight = 1.0,
            inherit.aes = FALSE) +
  facet_wrap(~strip, ncol = 3, scales = "free", labeller = label_parsed) +
  scale_colour_viridis_d(option = "mako", end = 0.8, name = "CV fold") +
  guides(colour = guide_legend(override.aes = list(size = 1.4, alpha = 1))) +
  labs(x = "Observed phenotype (held-out design)",
       y = "Predicted by the recovered law") +
  theme_pub(6.5) +
  theme(legend.position = "top", strip.text = element_text(size = 5.8, lineheight = 1.0),
        axis.text = element_text(size = 5), panel.spacing = unit(2.2, "mm"))

save_fig(p, "figureS4", 174, 205)
