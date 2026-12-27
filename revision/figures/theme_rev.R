# Shared theme / palette / IO for the revision figures.
# Adapted from compressible-design-laws/figures/R/theme_pub.R, which is read-only input:
# the original is not modified and this copy lives inside the revision folder.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
  library(ggrepel); library(scales); library(jsonlite); library(tidyr)
})

# Paths resolve from this file's location, so the scripts run from any checkout.
# Rscript exposes the running file via --file=; when theme_rev.R is sourced from a
# figure script, that is the figure script, and both live in revision/figures/.
.cdl_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
REV      <- dirname(.cdl_script_dir())          # revision/
REPO     <- dirname(REV)                        # repository root
DATA_DIR <- file.path(REV, "figure-data")
OUT_DIR  <- file.path(REV, "figures", "out")

# Carried over from theme_pub.R so the new figures match Figures 1-6.
PAL_DOMAIN <- c(metabolic = "#1B9E77", protein = "#D95F02",
                simulator = "#7570B3", synthetic = "#7570B3")
COL_EFF <- "#2C7FB5"; COL_NOM <- "#B0670B"; COL_BB <- "#9A9A9A"; COL_HL <- "#222222"
COMPRESS_LINE <- 0.7

# Okabe-Ito, for the estimator contrast that is new in this revision.
PAL_EST <- c(published = "#222222", rf = "#222222", perm = "#0072B2",
             varpart = "#009E73", sobol = "#D55E00")
LAB_EST <- c(rf = "Random forest", perm = "Grouped permutation",
             varpart = "Variance partition", sobol = "Sobol index")
LAB_FAM <- c(additive = "Additive", michaelis_menten = "Michaelis-Menten",
             random_gp = "Gaussian process", random_gp_adv = "Adversarial GP")
LAB_TRAJ <- c(t1 = "Trajectory 1", t2 = "Trajectory 2", t3 = "Trajectory 3")

theme_pub <- function(base = 7) {
  theme_classic(base_size = base) +
    theme(
      axis.text    = element_text(colour = "black", size = base - 0.5),
      axis.title   = element_text(size = base),
      plot.title   = element_text(size = base + 1, face = "bold"),
      plot.subtitle = element_text(size = base - 0.5, colour = "grey30"),
      plot.tag     = element_text(size = base + 3, face = "bold"),
      legend.key.size = unit(3, "mm"), legend.text = element_text(size = base - 1),
      legend.title = element_text(size = base - 0.5),
      strip.background = element_blank(),
      strip.text   = element_text(size = base, face = "bold"),
      plot.margin  = margin(3, 3, 3, 3)
    )
}

# Cell / RSC column widths (mm): single 85, 1.5-col 114, double 174
save_fig <- function(plot, name, width_mm, height_mm) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot, width = width_mm,
         height = height_mm, units = "mm", dpi = 600, device = "png",
         bg = "white", limitsize = FALSE)
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot, width = width_mm,
         height = height_mm, units = "mm", device = cairo_pdf,
         bg = "white", limitsize = FALSE)
  cat(sprintf("saved %s (%.0f x %.0f mm)\n", name, width_mm, height_mm))
}

fmt_p <- function(p) ifelse(p < 1e-3, format(p, scientific = TRUE, digits = 2),
                            sprintf("%.3f", p))
