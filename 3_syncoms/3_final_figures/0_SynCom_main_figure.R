# Cleaning up
options(warn = -1)
rm(list = ls())

# Setting working directory (works both in RStudio and with Rscript)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Loading packages
pkg <- c("ggplot2", "patchwork", "ggh4x", "ggtext", "ggpubr", "grid", "cowplot")
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Running combined scripts and loading plots -----------------------------------
source("Combined_boxplots.R")
source("Combined_bubble_plots.R")
source("Combined_pcoa_plot.R")
p_fw <- readRDS("1_rds_files/Plot_shootfw_boxplot.rds")
p_pcoa <- readRDS("1_rds_files/Plot_PCoA_matched.rds")
p_da <- readRDS("1_rds_files/bubble_plot.rds")

# Panels A and B: shoot fresh weight and PCoA ----------------------------------
gt_lgd <- get_legend(p_pcoa)

pAB <- plot_grid(
  p_fw + theme(legend.position = "none"),
  p_pcoa + theme(legend.position = "none"),
  labels = c("A", "B"),
  label_size = 8,
  label_fontface = "bold",
  rel_widths = c(0.35, 0.65)
)

pAB <- plot_grid(pAB, gt_lgd, rel_heights = c(0.9, 0.1), ncol = 1)

final_figure <- plot_grid(
  pAB,
  p_da,
  rel_heights = c(0.4, 0.6),
  ncol = 1,
  labels = c("", "C"),
  label_size = 8,
  label_fontface = "bold"
)

ggsave(
  "Figure_6_SynCom.pdf",
  final_figure,
  width = 11,
  height = 11,
  units = "cm"
)
