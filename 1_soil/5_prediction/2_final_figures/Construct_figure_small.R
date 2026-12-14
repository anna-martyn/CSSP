# Loading packages and setting colours -----------------------------------------
pkg <- c(
  "data.table",
  "ggplot2",
  "ggh4x",
  "gridExtra",
  "cowplot",
  "ggtext",
  "htmlTable",
  "Gmisc",
  "grid"
)
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Defining colours for genotypes and orders
colors_genotype <- c(
  "WT" = "#A9C289",
  "symrk" = "#FEDA8B",
  "ccamk" = "#FDB366",
  "nsp1" = "#C0E4EF",
  "nsp2" = "#6EA6CD"
)

colors_order <- fread("../../../0_files/Bacterial_order_colors.csv")

# Loading results from prediction analysis
res <- fread("../1_predictions/1_tables/Prediction_results.csv")
tax_summary <- fread("../1_predictions/1_tables/Pred_taxonomic_composition.csv")
ratio_amount <- fread("../1_predictions/1_tables/Pred_accuracy_summary.csv")

# Prediction results plot ------------------------------------------------------
# Setting factor levels
res[, ":="(
  Host = factor(Host, levels = c("Lotus", "Hordeum")),
  Compartment = factor(Compartment, levels = c("Rhizosphere", "Root")),
  Obs = factor(Obs, levels = c("NPK", "PK", "UF")),
  Pred = factor(Pred, levels = c("UF", "PK", "NPK")),
  Genotype = factor(
    Genotype,
    levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
  )
)]
res[, Prediction := Obs == Pred]
genotype_labels_legend <- c(
  "WT" = "WT",
  "symrk" = "*symrk*",
  "ccamk" = "*ccamk*",
  "nsp1" = "*nsp1*",
  "nsp2" = "*nsp2*"
)

bubble_plot <- ggplot(data = res) +
  geom_count(aes(x = Obs, y = Pred), color = "lightgrey") +
  scale_size_continuous(range = c(1, 8)) +
  geom_jitter(
    data = res[Prediction == TRUE],
    mapping = aes(x = Obs, y = Pred, fill = Genotype),
    position = position_jitter(width = 0.35, height = 0.35, seed = 1),
    shape = 21,
    stroke = 0.25,
    size = 1
  ) +
  geom_jitter(
    data = res[Prediction == FALSE],
    mapping = aes(x = Obs, y = Pred, fill = Genotype),
    position = position_jitter(width = 0.15, height = 0.15, seed = 1),
    shape = 21,
    stroke = 0.25,
    size = 1
  ) +
  scale_shape_manual(values = c(21, 21)) +
  theme_bw() +
  labs(x = "Observed", y = "Predicted") +
  # guides(size = "none", fill = guide_legend(override.aes = list(size = 2), nrow = 1, title.position = "top")) +
  guides(size = "none") +
  # facet_grid(Host ~ Compartment) +
  facet_grid(~ Host + Compartment) +
  scale_fill_manual(values = colors_genotype, labels = genotype_labels_legend) +
  theme(
    legend.position = "right",
    legend.margin = margin(t = -8),
    legend.box.margin = margin(0, 0, 0, -8),
    strip.background = element_rect(colour = NA),
    axis.title.y = element_text(size = 6, family = "Helvetica"),
    axis.title.x = element_text(size = 6, family = "Helvetica"),
    axis.text.y = element_text(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    axis.text.x = element_text(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    legend.text = element_markdown(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    legend.title = element_text(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    strip.text = element_text(size = 6, family = "Helvetica", face = "bold"),
    legend.key.size = unit(0.25, "mm"),
    legend.key.spacing.y = unit(0.1, 'cm')
  ) +
  NULL

# Bar plot showing taxonomic composition ---------------------------------------
# Setting factor levels
tax_summary[, ":="(
  Order = droplevels(factor(Order, levels = colors_order$Order)),
  Plant = factor(Plant, levels = c("Lotus", "Hordeum")),
  Compartment = factor(Compartment, levels = c("Rhizosphere", "Root")),
  Soil = factor(Soil, levels = c("NPK", "PK", "UF"))
)]
tax_summary <- tax_summary[order(Order)]

bar_plot <- ggplot(data = tax_summary, aes(y = Soil, x = RA, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", linewidth = 0.1) +
  facet_wrap2(vars(Plant, Compartment), strip = strip_nested(
    # Plant strip stays vertical; Compartment strip is rotated to horizontal
    text_y = elem_list_text(angle = c(-90, 0)),
    by_layer_y = TRUE,
    size = "variable"
  ), ncol = 1, strip.position = "right") +
  scale_fill_manual(
    values = colors_order$Color,
    breaks = colors_order$Order,
    name = "Bacterial orders"
  ) +
  labs(y = NULL, x = "Cumulative Mean Relative Abundance") +
  # guides(fill = guide_legend(ncol = 2, title.position = "top")) +
  scale_x_continuous(expand = c(.001, .001), limits = c(0, 0.38)) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box.margin = margin(0, 0, 0, -15),
    legend.margin = margin(t = -5),
    strip.background = element_rect(colour = NA),
    legend.key.size = unit(0.25, 'cm'),
    legend.key.spacing.y = unit(0, 'cm'),
    legend.justification = c(0.75, 0),
    axis.title.x = element_text(size = 6, family = "Helvetica"),
    axis.text.x = element_text(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 6,
      family = "Helvetica",
      colour = "black"
    ),
    legend.text = element_text(size = 6, family = "Helvetica"),
    legend.title = element_text(size = 6, family = "Helvetica"),
    strip.text = element_text(size = 6, family = "Helvetica", face = "bold")
  ) +
  NULL; bar_plot

#  Combining plots -------------------------------------------------------------
accuracy_table <- tableGrob(
  ratio_amount[,1:5],
  theme = ttheme_default(base_size = 6, padding = unit(c(1, 1.2), "mm")),
  rows = NULL
)

# Extracting legends from panels A and B and placing them in a separate panel
# next to panel C
legend_bubble <- get_plot_component(
  bubble_plot + theme(
    legend.position = "right",
    legend.margin = margin(0),
    legend.box.margin = margin(0),
    legend.justification = "left",
    legend.key.spacing.x = unit(0.5, "mm"),
    legend.text = element_markdown(size = 6, family = "Helvetica", colour = "black", margin = margin(l = 1, r = 2))
  ),
  "guide-box-right"
)
legend_bar <- get_plot_component(
  bar_plot + theme(
    legend.position = "right",
    legend.margin = margin(0),
    legend.box.margin = margin(0),
    legend.justification = "left",
    legend.key.size = unit(0.2, "cm"),
    legend.key.spacing.x = unit(0.5, "mm")
  ),
  "guide-box-right"
)
# Widths of the bottom row components (in mm), used to set relative widths
grob_width <- function(g) convertWidth(sum(g$widths), "mm", valueOnly = TRUE)
w_table <- grob_width(accuracy_table) + 4
w_legend <- max(grob_width(legend_bubble), grob_width(legend_bar)) + 2

# Legend panel: genotype legend (A) above bacterial order legend (B)
legend_panel <- plot_grid(
  legend_bubble,
  legend_bar,
  ncol = 1,
  align = "v",
  axis = "l",
  rel_heights = c(0.3, 0.7)
)

bottom_row <- plot_grid(
  accuracy_table,
  legend_bar,
  nrow = 1,
  labels = c("C", ""),
  label_size = 8,
  rel_widths = c(w_table, w_legend)
)

final_figure <- plot_grid(
  bubble_plot,
  bar_plot + theme(legend.position = "none"),
  bottom_row,
  nrow = 3,
  label_size = 8,
  labels = c("A", "B", ""),
  rel_heights = c(0.4, 0.45, 0.15)
)

# Saving plot
ggsave(
  filename = "Figure3_Askov_prediction_small.pdf",
  plot = final_figure,
  width = 11,
  height = 11,
  units = "cm"
)

