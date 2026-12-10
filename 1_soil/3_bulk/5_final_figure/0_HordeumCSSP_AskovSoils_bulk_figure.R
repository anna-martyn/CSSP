# Cleaning up
options(warn = -1)
rm(list = ls())

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Loading packages
pkg <- c("ggplot2", "cowplot", "grid")
for(pk in pkg){
  library(pk, character.only = T)
}

# Placeholder for workflow to be added in image editor
p1 <- placeholder <- ggplot() +
  geom_blank() +
  theme_void() +
  annotate("text", x = 0.5, y = 0.5, label = "", size = 6, hjust = 0.5)

# Reading plots from RDS files
p2 <- readRDS("../1_alpha_diversity/1_rds_files/HordeumCSSP_AskovSoils_bulk_shannon_rfd.rds")
p3 <- readRDS("../2_pcoa/1_rds_files/Hordeum_bulk_PCoA.rds")
p4 <- readRDS(
  "../3_barplots_orders/1_rds_files/Hordeum_bulk_order_top20_RA_mean_stackedbp.rds"
)
p5 <- readRDS(
  "../3_barplots_orders/1_rds_files/Hordeum_barplot_bulk_top20_RA_sign.rds"
)
p6 <- readRDS("../4_venn_piecharts/1_rds_files/Hordeum_bulk_Venn_ASVs.rds")
p7_nolegend <- readRDS(
  "../4_venn_piecharts/1_rds_files/HordeumCSSP_bulk_ASV_overlap_piecharts_nolegend.rds"
)

# Modifying plots
p4_aligned <- p4 + 
  labs(title = " ") + 
  theme(plot.title = element_text(size = 6, color = NA))
p4_nolegend <- p4_aligned + 
  theme(legend.position = "none")

p5_aligned <- p5 + 
  labs(title = " ") + 
  theme(plot.title = element_text(size = 6, color = NA))

p6_aligned <- ggdraw(p6) + 
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))

# Common legend with all orders shown in panels D and F
colors <- read.table(
  file = "../../../0_files/Bacterial_order_colors.csv",
  header = TRUE,
  sep = ",",
  comment.char = ""
)

get_orders <- function(p) {
  out <- character(0)
  if (inherits(p, "patchwork")) {
    for (q in p$patches$plots) out <- c(out, get_orders(q))
  }
  if (inherits(p, "ggplot") && !is.null(p$data$Order)) {
    out <- c(out, as.character(p$data$Order))
  }
  unique(out)
}

all_orders <- unique(c(get_orders(p4), get_orders(p7_nolegend)))
all_orders <- factor(
  colors$Order[colors$Order %in% all_orders],
  levels = colors$Order
)

legend_p7 <- ggplot(
  data.frame(Order = all_orders),
  aes(x = 1, y = 1, fill = Order)
) +
  geom_col() +
  scale_fill_manual(values = colors$Color, breaks = colors$Order) +
  labs(fill = "Bacterial order") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.25, 'cm'),
    legend.key.spacing.y = unit(0, 'cm')
  ) +
  guides(
    fill = guide_legend(ncol = 5, title.position = "top", title.hjust = 0.5)
  )
legend_p7 <- ggpubr::get_legend(legend_p7)

# legend_p7 <- get_legend(
#   p4_aligned + theme(
#     legend.position = "right",
#     legend.title = element_text(size = 6),
#     legend.text = element_text(size = 6),
#     legend.key.size = unit(0.25, 'cm')
#   )
# )

# Assembling the rows for final figure
row1 <- plot_grid(
  p1, p2, p3,
  nrow = 1,
  rel_widths = c(0.5, 0.175, 0.325),
  labels = c("A","B","C"),
  label_size = 8,
  label_fontface = "bold",
  label_x = 0, label_y = 1,
  axis = "b"
)

row2 <- plot_grid(
  p4_nolegend, p5_aligned,
  nrow = 1,
  rel_widths = c(0.2, 0.8),
  labels = c("D","E"),
  label_size = 8,
  label_fontface = "bold",
  label_x = 0, label_y = 1,
  axis = "b"
)

row3 <- plot_grid(
  p6_aligned, p7_nolegend,
  nrow = 1,
  rel_widths = c(0.5, 0.5),
  labels = c("F","",""),
  label_size = 8,
  label_fontface = "bold",
  label_x = 0, label_y = 1
)

# Combine all rows
combined <- plot_grid(
  row1,
  row2,
  row3,
  legend_p7,
  ncol = 1,
  rel_heights = c(0.2, 0.34, 0.29, 0.17)
)

# Saving final figure and add a box around the piecharts
pdf("Figure1_Askov_bulk.pdf", width = 14/2.54, height = 16/2.54)
  combined
  grid.draw(linesGrob(x = unit(c(0.35, 0.51), "npc"), y = unit(c(0.38, 0.45), "npc")))
  grid.draw(linesGrob(x = unit(c(0.35, 0.51), "npc"), y = unit(c(0.24, 0.17), "npc")))
  grid.draw(linesGrob(x = unit(c(0.51, 0.98), "npc"), y = unit(c(0.17, 0.17), "npc")))
  grid.draw(linesGrob(x = unit(c(0.51, 0.98), "npc"), y = unit(c(0.45, 0.45), "npc")))
  grid.draw(linesGrob(x = unit(c(0.98, 0.98), "npc"), y = unit(c(0.17, 0.45), "npc")))
  grid.draw(linesGrob(x = unit(c(0.51, 0.51), "npc"), y = unit(c(0.17, 0.45), "npc")))
dev.off()
