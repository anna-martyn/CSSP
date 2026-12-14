# Compact (9 x 6 cm) version of Figure 3 ---------------------------------------
# Same content as Construct_figure_small.R (panels A, B, C and both legends),
# rearranged to fit 9 cm wide x 6 cm tall without reducing the 6 pt font size.

# Loading packages and setting colours -----------------------------------------
pkg <- c(
  "data.table",
  "ggplot2",
  "ggh4x",
  "gridExtra",
  "cowplot",
  "ggtext",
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
genotype_labels_legend <- c(
  "WT" = "WT",
  "symrk" = "*symrk*",
  "ccamk" = "*ccamk*",
  "nsp1" = "*nsp1*",
  "nsp2" = "*nsp2*"
)

colors_order <- fread("../../../0_files/Bacterial_order_colors.csv")

# Loading results from prediction analysis
res <- fread("../1_predictions/1_tables/Prediction_results.csv")
tax_summary <- fread("../1_predictions/1_tables/Pred_taxonomic_composition.csv")
ratio_amount <- fread("../1_predictions/1_tables/Pred_accuracy_summary.csv")

# Shared compact theme (all text 6 pt, minimal margins) ------------------------
txt <- function(...) element_text(size = 6, family = "Helvetica", colour = "black", ...)
theme_compact <- theme_bw(base_size = 6, base_family = "Helvetica") +
  theme(
    axis.title = txt(),
    axis.text = txt(),
    strip.text = txt(face = "bold", margin = margin(1, 1, 1, 1)),
    strip.background = element_rect(colour = NA),
    legend.title = txt(),
    legend.text = txt(),
    legend.margin = margin(0),
    legend.box.margin = margin(0),
    legend.key.size = unit(2, "mm"),
    legend.key.spacing = unit(0.3, "mm"),
    panel.spacing = unit(0.8, "mm"),
    axis.ticks.length = unit(0.5, "mm"),
    axis.title.x = txt(margin = margin(t = 0.5)),
    axis.title.y = txt(margin = margin(r = 0.5)),
    plot.margin = margin(1, 1, 1, 1)
  )

# Panel A: prediction results --------------------------------------------------
res[, ":="(
  Host = factor(Host, levels = c("Lotus", "Hordeum")),
  Compartment = factor(Compartment, levels = c("Rhizosphere", "Root")),
  Obs = factor(Obs, levels = c("NPK", "PK", "UF")),
  Pred = factor(Pred, levels = c("UF", "PK", "NPK")),
  Genotype = factor(Genotype, levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2"))
)]
res[, Prediction := Obs == Pred]

# Accuracy per plant-compartment combination, printed in each facet of panel A
accuracy_labels <- ratio_amount[, .(
  Host = factor(Host, levels = levels(res$Host)),
  Compartment = factor(Compartment, levels = levels(res$Compartment)),
  # Accuracy = paste0("Accuracy:\n", Accuracy)
  Accuracy
)]

bubble_plot <- ggplot(data = res) +
  geom_count(aes(x = Obs, y = Pred), color = "lightgrey") +
  scale_size_continuous(range = c(1, 5)) +
  geom_jitter(
    data = res[Prediction == TRUE],
    mapping = aes(x = Obs, y = Pred, fill = Genotype),
    position = position_jitter(width = 0.4, height = 0.3, seed = 2),
    shape = 21, stroke = 0.15, size = 1
  ) +
  geom_jitter(
    data = res[Prediction == FALSE],
    mapping = aes(x = Obs, y = Pred, fill = Genotype),
    position = position_jitter(width = 0.2, height = 0.15, seed = 2),
    shape = 21, stroke = 0.15, size = 1
  ) +
  geom_text(
    data = accuracy_labels,
    mapping = aes(x = Inf, y = Inf, label = Accuracy),
    hjust = 1.15,
    vjust = 1.5,
    size = 6,
    size.unit = "pt",
    family = "Helvetica"
  ) +
  labs(x = "Observed", y = "Predicted") +
  # guides(size = "none", fill = guide_legend(override.aes = list(size = 3), nrow = 2)) +
  guides(
    size = "none",
    fill = guide_legend(override.aes = list(size = 1), nrow = 1, position = "bottom")
  ) +
  # 2 x 2 grid instead of 1 x 4 row
  facet_grid(Compartment ~ Host) +
  scale_fill_manual(values = colors_genotype, labels = genotype_labels_legend) +
  theme_compact +
  theme(legend.text = element_markdown(size = 6, family = "Helvetica"))

# Panel B: taxonomic composition -----------------------------------------------
tax_summary[, ":="(
  Order = droplevels(factor(Order, levels = colors_order$Order)),
  Plant = factor(Plant, levels = c("Lotus", "Hordeum")),
  Compartment = factor(Compartment, levels = c("Rhizosphere", "Root")),
  Soil = factor(Soil, levels = c("NPK", "PK", "UF"))
)]
tax_summary <- tax_summary[order(Order)]

bar_plot <- ggplot(data = tax_summary, aes(y = Soil, x = RA, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", linewidth = 0.1) +
  # 2 x 2 grid matching panel A
  facet_grid2(Compartment ~ Plant, scales = "free_x") +
  scale_fill_manual(
    values = colors_order$Color,
    breaks = colors_order$Order,
    name = "Bacterial orders"
  ) +
  labs(y = NULL, x = "Cumulative mean RA") +
  guides(fill = guide_legend(ncol = 1)) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.03)),
    breaks = c(0, 0.15, 0.3)
  ) +
  theme_compact

# Panel C: ratio table (accuracy is shown in panel A) ------------------------------------------------------
accuracy_table <- tableGrob(
  ratio_amount[, 1:4],
  theme = ttheme_default(base_size = 6, padding = unit(c(0.8, 0.6), "mm")),
  rows = NULL
)
# Small left margin so the panel label "C" does not overlap the header
accuracy_table <- gtable::gtable_add_cols(accuracy_table, unit(2.5, "mm"), pos = 0)

# Combining ------------------------------------------------------------------
legend_order <- get_plot_component(bar_plot, "guide-box-right")

left_col <- plot_grid(
  bubble_plot,
  # accuracy_table,
  ncol = 1,
  labels = "A",
  # labels = c("A", "C"),
  label_size = 8
  # label_x = -0.01,
  # rel_heights = c(0.8, 0.2)
)

# Right column: B above the bacterial order legend
right_col <- plot_grid(
  bar_plot + theme(legend.position = "none"),
  legend_order,
  ncol = 1,
  labels = c("B", ""),
  label_size = 8,
  label_x = -0.03,
  rel_heights = c(0.65, 0.35)
)

final_figure <- plot_grid(
  left_col,
  right_col,
  nrow = 1,
  rel_widths = c(0.6, 0.4)
)

# Saving plot
ggsave(
  filename = "Figure3_Askov_prediction_9x6_noC.pdf",
  plot = final_figure,
  width = 90,
  height = 60,
  units = "mm"
)
