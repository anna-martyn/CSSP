# Compact (9 x 6 cm) version of Figure 2 ---------------------------------------
# Same content as 0_LotusHordeum_Askov_WT_figure.R, without the blank panel A.
# Panels are rearranged and relabelled (old B-E -> A-D) to fit 9 cm wide x 6 cm
# tall. No font sizes are changed (6 pt text, 8 pt panel labels); only
# margins, spacings, legend layout and line breaks are adjusted.
#
# Layout:
#   left column : A (shoot fresh weight) + B (nodule counts)
#                 C (CPCoA Lotus | CPCoA Hordeum)
#   right column: D (order heatmap)
#   bottom strip: CPCoA legend | relative abundance colour bar

# Cleaning up
options(warn = -1)
rm(list = ls())

# Setting working directory to source file location
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Loading packages
pkg <- c("ggplot2", "ggh4x", "cowplot")
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Loading plots from rds files
p_fw   <- readRDS("../1_shoot_fw/1_rds_files/LotusHordeum_Askov_WT_shootfw_boxplots.rds")
p_nod  <- readRDS("../2_nodule_cts/1_rds_files/Lotus_Askov_WT_nodule_cts.rds")
p_lj   <- readRDS("../4_cpcoa/1_rds_files/Lotus_Askov_WT_cpcoa.rds")
p_hv   <- readRDS("../4_cpcoa/1_rds_files/Hordeum_Askov_WT_cpcoa.rds")
p_heat <- readRDS("../5_stacked_bp_heatmap/1_rds_files/LotusHordeum_Askov_WT_orders_heatmap.rds")

# Tight spacing shared by all panels (no font sizes touched) -------------------
tight <- theme(
  plot.margin = margin(1, 1, 1, 1),
  axis.ticks.length = unit(0.5, "mm"),
  axis.title.y = element_text(margin = margin(r = 0.5), lineheight = 0.9),
  strip.text = element_text(margin = margin(0.6, 0.6, 0.6, 0.6, "mm")),
  panel.spacing = unit(0.8, "mm")
)

# A: shoot fresh weight. Lotus and Hordeum stacked (strips on the right)
# instead of side by side, which saves width
p_fw <- p_fw +
  facet_wrap(~Plant_species, ncol = 1, scales = "free_y", strip.position = "right") +
  ylab("Weight (g)") +  # short enough to leave room for the label
  tight +
  theme(panel.spacing = unit(1.3, "mm"))  # keeps the y tick labels apart

# B: pink nodule counts
p_nod <- p_nod + labs(y = "Pink nodules") + tight +
  theme(plot.margin = margin(2.5, 1, 1, 1, "mm"))  # room for the panel label

# C: CPCoA plots. Subtitle and y-axis title each split over two lines so they
# fit the narrow/short panels; title indented so it clears the panel label
split_labels <- function(p) {
  p$labels$subtitle <- sub(";\\s*", ";\n", p$labels$subtitle)
  p$labels$y <- sub(" \\(", "\n(", p$labels$y)
  p
}
cpcoa_theme <- tight + theme(
  # right-aligned so the overhang goes under the y-axis, not into the next panel
  axis.title.x = element_text(hjust = 1, margin = margin(t = 0.5)),
  plot.title.position = "plot",
  plot.title = element_text(margin = margin(b = 0.5, l = 3, unit = "mm")),
  plot.subtitle = element_text(margin = margin(b = 1), lineheight = 0.9),
  plot.background = element_blank()
)
# Fewer x-axis breaks so tick labels do not collide in the narrow panels
cpcoa_x <- scale_x_continuous(breaks = function(l) pretty(l, n = 2))
p_lj <- split_labels(p_lj) + cpcoa_x + cpcoa_theme
p_hv <- split_labels(p_hv) + cpcoa_x + cpcoa_theme

# CPCoA legend: Compartment and Soil each on one row, titles to the left
cpcoa_legend <- get_plot_component(
  p_lj +
    guides(
      shape = guide_legend(title.position = "left", nrow = 1, order = 1),
      colour = guide_legend(title.position = "left", nrow = 1, order = 2)
    ) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.justification = "left",
      legend.margin = margin(0),
      legend.box.margin = margin(0),
      legend.spacing.y = unit(0.2, "mm"),
      legend.key.size = unit(2, "mm"),
      legend.key.spacing.x = unit(1.5, "mm"),
      legend.text = element_text(margin = margin(l = 0.5, unit = "mm")),
      legend.title = element_text(margin = margin(r = 1.5, unit = "mm"))
    ),
  "guide-box-bottom"
)

# Modify the cpcoa script so that the titles (with percentages dynamically 
# printed) are added there, then delete here
p_lj <- p_lj +
  theme(legend.position = "none") +
  ggtitle(
    "Lotus",
    subtitle = "57.6% var; p<0.001"
  )
p_hv <- p_hv +
  theme(legend.position = "none") +
  ggtitle(
    "Hordeum",
    subtitle = "43.8% var; p=0.003"
  )

# D: heatmap; its colour bar (title on top) goes into the bottom strip
heat_legend <- get_plot_component(
  p_heat +
    guides(
      fill = guide_colourbar(
        title.position = "top",
        title.hjust = 0.5,
        theme = theme(
          legend.key.width = unit(32, "mm"),
          legend.key.height = unit(1.5, "mm")
        )
      )
    ) +
    theme(
      legend.margin = margin(0),
      legend.box.margin = margin(0),
      legend.title = element_text(margin = margin(b = 0.3))
    ),
  "guide-box-bottom"
)
p_heat <- p_heat +
  theme(
    legend.position = "none",
    plot.margin = margin(1, 1, 1, 1),
    plot.background = element_blank(),
    axis.ticks.length = unit(0.5, "mm"),
    strip.text = element_text(margin = margin(0.5, 0.3, 0.5, 0.3, "mm")),
    panel.spacing.x = unit(0.4, "mm"),
    axis.text.x = element_text(margin = margin(t = 0.3)),
    axis.text.y.right = element_text(margin = margin(l = 0.5))
  )

# Assembling -------------------------------------------------------------------
lab <- list(
  label_size = 8,
  label_fontface = "bold",
  label_x = 0,
  label_y = 1,
  hjust = -0.1,
  vjust = 1.1
)

row_ab <- do.call(plot_grid, c(list(
  p_fw, p_nod,
  nrow = 1,
  align = "h", axis = "tb",
  rel_widths = c(1.35, 1),
  labels = c("A", "B")
), lab))

row_c <- do.call(plot_grid, c(list(
  p_lj, p_hv,
  nrow = 1,
  align = "h", axis = "tb",
  labels = c("C", "")
), lab))

left_col <- plot_grid(
  row_ab, row_c,
  ncol = 1,
  rel_heights = c(0.545, 0.455)
)

right_col <- do.call(plot_grid, c(list(p_heat, labels = "D"), lab))

top <- plot_grid(
  left_col, right_col,
  nrow = 1,
  rel_widths = c(0.47, 0.53)
)

legends <- plot_grid(
  cpcoa_legend, heat_legend,
  nrow = 1,
  rel_widths = c(0.52, 0.48)
)

final_plot <- plot_grid(
  top, legends,
  ncol = 1,
  rel_heights = c(0.875, 0.125)
)

# Saving figure
ggsave(
  filename = "Figure2_Askov_WT_9x6.pdf",
  plot = final_plot,
  width = 9,
  height = 6,
  units = "cm"
)
