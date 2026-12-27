# Figure S3. How rare compression is depends on the complexity budget.
source(file.path(dirname(normalizePath(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
  commandArgs(trailingOnly = FALSE))][1]))), "theme_rev.R"))

LIB <- c(inter = "Interaction", inter_nl = "Interaction + nonlinear", linear = "Linear only")
SEL <- c(greedy = "Greedy", lasso = "LASSO")

d <- read_csv(file.path(DATA_DIR, "figS3_budget_rarity.csv"), show_col_types = FALSE) %>%
  mutate(Library = factor(LIB[library], levels = unname(LIB)),
         Selector = factor(SEL[selector], levels = unname(SEL)),
         cfg = paste(Selector, Library, sep = " / "))

d$bf <- factor(d$budget, levels = c(4, 6, 8, 10, 14, 20))
dodge <- position_dodge(width = 0.45)

p <- ggplot(d, aes(bf, n_full, colour = Library, linetype = Selector,
                   shape = Selector, group = cfg)) +
  geom_vline(xintercept = 4, linetype = "22", colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.45, position = dodge) +
  geom_point(size = 1.6, fill = "white", position = dodge) +
  annotate("text", x = 4, y = 5.5, hjust = 1.08, vjust = 1, size = 2.2,
           colour = "grey30", lineheight = 1.05,
           label = "published budget\n(10 nodes, greedy,\ninteraction library)") +
  scale_colour_manual(values = c("Interaction" = "#0072B2",
                                 "Interaction + nonlinear" = "#009E73",
                                 "Linear only" = "#D55E00"), name = "Term library") +
  scale_linetype_manual(values = c(Greedy = "solid", LASSO = "22"), name = "Selection rule") +
  scale_shape_manual(values = c(Greedy = 16, LASSO = 21), name = "Selection rule") +
  scale_y_continuous(breaks = 0:5, limits = c(0, 5.6), expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "Node budget L (maximum expression size; categorical axis)",
       y = expression(atop("Landscapes reaching full compression",
                           "(held-out "*italic(R)[det]^2 >= 0.7*"), of 78"))) +
  theme_pub() +
  theme(legend.position = "right", legend.spacing.y = unit(1, "mm"))

save_fig(p, "figureS3", 130, 72)
