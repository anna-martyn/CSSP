# Setup ------------------------------------------------------------------------
# Cleaning up
options(warn = -1)
rm(list = ls())

# Loading packages
pkg <- c(
  "ggplot2",
  "data.table",
  "ggh4x",
  "patchwork",
  "ggnewscale",
  "scales",
  "cowplot"
)
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Load data

da_all_Lj <- fread("../1_Lotus/8_DA_maaslin2/3_tables/da_all_Lj.csv", drop = 1, header = TRUE)
asv_RA_wt_Lj <- fread("../1_Lotus/8_DA_maaslin2/3_tables/asv_RA_wt_Lj.csv", drop = 1, header = TRUE)
tax_bar_Lj <- fread("../1_Lotus/8_DA_maaslin2/3_tables/tax_bar_Lj.csv", drop = 1, header = TRUE)

setnames(tax_bar_Lj, "order", "Order")
setnames(asv_RA_wt_Lj, "order", "Order")

da_all_Hv <- fread("../2_Hordeum/7_DA_maaslin2/3_tables/da_all_Hv.csv", drop = 1, header = TRUE)
asv_RA_wt_Hv <- fread("../2_Hordeum/7_DA_maaslin2/3_tables/asv_RA_wt_Hv.csv", drop = 1, header = TRUE)
tax_bar_Hv <- fread("../2_Hordeum/7_DA_maaslin2/3_tables/tax_bar_Hv.csv", drop = 1, header = TRUE)

# factors
order_levels <- sort(union(tax_bar_Lj$Order, tax_bar_Hv$Order))
genotype_levels <- c("nsp2", "nsp1", "ccamk", "symrk")
compartment_levels <- c("Rhizosphere", "Root")

da_all_Lj[, ":="(
  Genotype = factor(Genotype, levels = genotype_levels),
  Compartment = factor(Compartment, levels = compartment_levels),
  column = factor(column, levels = genotype_levels),
  panel = factor(panel, levels = compartment_levels),
  DA = factor(DA, levels = c(-1, 0, 1))
)]
da_all_Hv[, ":="(
  Genotype = factor(Genotype, levels = genotype_levels),
  Compartment = factor(Compartment, levels = compartment_levels),
  column = factor(column, levels = genotype_levels),
  panel = factor(panel, levels = compartment_levels),
  DA = factor(DA, levels = c(-1, 0, 1))
)]

asv_RA_wt_Lj[, ":="(
  Compartment = factor(Compartment, levels = compartment_levels),
  Order = factor(Order, levels = order_levels),
  panel = factor(panel, levels = compartment_levels)
)]
asv_RA_wt_Hv[, ":="(
  Compartment = factor(Compartment, levels = compartment_levels),
  Order = factor(Order, levels = order_levels),
  panel = factor(panel, levels = compartment_levels)
)]
asv_RA_wt_Hv[,column:="RA WT"]

tax_bar_Lj[, Order := factor(Order, levels = order_levels)]
tax_bar_Hv[, Order := factor(Order, levels = order_levels)]

tax_bar_Lj[, Host := " "]
tax_bar_Hv[, Host := " "]

da_all_Lj[,ASVid := gsub("LjRoot", "LJR", ASVid)]
da_all_Lj[,ASVid := gsub("LjNodule", "LJN", ASVid)]

asv_RA_wt_Lj[,ASVid := gsub("LjRoot", "LJR", ASVid)]
asv_RA_wt_Lj[,ASVid := gsub("LjNodule", "LJN", ASVid)]
asv_RA_wt_Lj[,column:="RA WT"]

tax_bar_Lj[,ASVid := gsub("LjRoot", "LJR", ASVid)]
tax_bar_Lj[,ASVid := gsub("LjNodule", "LJN", ASVid)]

# order ASVs by Order
da_all_Lj <- merge(da_all_Lj, tax_bar_Lj[,1:2], "ASVid", all.x = TRUE)
da_all_Lj <- da_all_Lj[order(Order)]
da_all_Lj[,ASVid := factor(ASVid, levels = unique(ASVid))]

da_all_Hv <- merge(da_all_Hv, tax_bar_Hv[,1:2], "ASVid", all.x = TRUE)
da_all_Hv <- da_all_Hv[order(Order)]
da_all_Hv[,ASVid := factor(ASVid, levels = unique(ASVid))]

# Figure

y_labels <- c(
  "Order" = "",
  "WT" = "WT",
  "symrk" = expression(italic("symrk")),
  "ccamk" = expression(italic("ccamk")),
  "nsp1" = expression(italic("nsp1")),
  "nsp2" = expression(italic("nsp2"))
)
panel_labels <- as_labeller(
  c(
    " " = "",
    "Order" = "",
    "Order" = "",
    "Rhizosphere" = "Rhizo-\nsphere",
    "Root" = "Root",
    "Lotus" = "Lotus",
    "Hordeum" = "Hordeum"
  )
)

# Shared with the Lotus script, so both hosts use the same scale
ra_limits <- c(0, 0.3)
ra_breaks <- c(0, 0.02, 0.1, 0.3)
da_colors <- c("-1" = "darkblue", "0" = "white", "1" = "red")
da_labels <- c("-1" = "Depleted", "0" = "Non-significant", "1" = "Enriched")

order_color <- fread("../../0_files/Bacterial_order_colors.csv")
order_color <- order_color[Order %in% order_levels]

# The DA layer comes first: with free y scales, rows are ordered per panel in
# the order the layers introduce them, so WT (added next) ends up on top.
make_bubble_plot <- function(da_all, asv_RA_wt, tax_bar){
  p_da_w <- ggplot(mapping = aes(x = ASVid, y = column)) +
    geom_point(data = da_all, aes(fill = DA), shape = 21, size = 1.5) +
    scale_fill_manual(
      name = "Relative abundance\nmutant vs. WT",
      values = da_colors,
      labels = da_labels,
      drop = FALSE
    ) +
    new_scale_fill() +
    geom_tile(
      data = asv_RA_wt,
      aes(fill = mean_RA),
      colour = "grey60",
      linewidth = 0.1,
      width = 0.9,
      height = 0.9
    ) +
    scale_fill_gradient(
      name = "Mean RA in WT",
      low = "white",
      high = "black",
      limits = ra_limits,
      breaks = ra_breaks,
      labels = as.character,
      transform = "sqrt",
      oob = squish
    ) +
    new_scale_fill() +
    geom_tile(
      data = tax_bar,
      aes(fill = Order),
      show.legend = c(fill = TRUE, colours = NA)
    ) +
    scale_fill_manual(
      name = "Bacterial order",
      values = order_color$Color,
      labels = order_color$Order,
      drop = FALSE
    ) +
    facet_nested(
      Host + panel ~ .,
      scales = "free_y",
      space = "free_y",
      switch = "y",
      labeller = panel_labels,
      nest_line = FALSE,
      # strips: host, then the compartments; the taxonomy row's strip is empty
      strip = strip_nested(
        background_y = elem_list_rect(
          fill = c("white", "grey85", "white", "grey85", "grey85"),
          colour = NA
        )
      )
    ) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_discrete(labels = y_labels, expand = expansion(add = 0.5)) +
    theme_bw() +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 6,
        color = "black"
      ),
      axis.text.y = element_text(size = 6, color = "black"),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      strip.text = element_text(
        size = 6,
        color = "black",
        face = "bold",
        margin = margin(1, 1, 1, 1)
      ),
      strip.background = element_rect(fill = "grey85", colour = NA),
      strip.switch.pad.grid = unit(0, "pt"),
      legend.text = element_text(
        size = 6,
        color = "black",
        margin = margin(l = 0.6, r = 0.2, unit = "mm")
      ),
      legend.title = element_text(size = 6, color = "black"),
      legend.key.size = unit(0.22, "cm"),
      legend.key = element_blank(),
      legend.key.spacing.y = unit(0.1, "mm"),
      panel.grid = element_blank(),
      panel.spacing = unit(0.1, "cm"),
      plot.margin = margin(0, 0, 3, 1),
      legend.margin = margin(0, 0, -5, 0),
      legend.box.spacing = unit(0, "pt"),
      legend.frame = element_rect(colour = "grey60", linewidth = 0.5)
    )
}

bubble_plot_Hv <- make_bubble_plot(
  da_all = da_all_Hv,
  asv_RA_wt = asv_RA_wt_Hv,
  tax_bar = tax_bar_Hv
)

bubble_plot_Lj <- make_bubble_plot(
  da_all = da_all_Lj,
  asv_RA_wt = asv_RA_wt_Lj,
  tax_bar = tax_bar_Lj
)

common_legend <- get_legend(bubble_plot_Hv)

bubble_plot_no_legend <- plot_grid(
  bubble_plot_Lj + theme(legend.position = "none"),
  bubble_plot_Hv + theme(legend.position = "none"),
  rel_heights = c(0.53, 0.47),
  nrow = 2
)

bubble_plot <- plot_grid(
  bubble_plot_no_legend,
  common_legend,
  nrow = 1,
  rel_widths = c(0.78, 0.22)
)

# Saving plot
ggsave(
  filename = "2_temp_figures/bubble_plot.pdf",
  plot = bubble_plot,
  width = 11,
  height = 7,
  units = "cm"
)
saveRDS(bubble_plot, "1_rds_files/bubble_plot.rds")
