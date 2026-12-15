# Wide differential abundance plot (Hordeum SynCom) ------------------------------
# Like 2_DA_plot_transposed_Hordeum.R (WT mean RA as a grey heat cell instead of
# bar plots), but in the original orientation: isolates are columns, and the
# rows are the taxonomy colour bar followed, per compartment, by WT (heat) and
# the four mutants (DA bubbles). Host and compartment are nested strips on the
# left. Reads the tables written by 0_SC_analysis_Hordeum.R (no MaAsLin2 re-run).

# Setup ------------------------------------------------------------------------
options(warn = -1)
rm(list = ls())

pkg <- c("ggplot2", "ggh4x", "ggnewscale", "dplyr", "tidyr", "scales")
for(pk in pkg){
  suppressPackageStartupMessages(library(pk, character.only = TRUE))
}

# Setting working directory to source file location (RStudio or Rscript)
if (requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Settings ---------------------------------------------------------------------
host <- "Hordeum"
order_col <- "Order"   # name of the taxonomic order column in the tables
mutants <- c("symrk", "ccamk", "nsp1", "nsp2")

# Shared with the Lotus script, so both hosts use the same scale
ra_limits <- c(0, 0.3)
ra_breaks <- c(0, 0.02, 0.1, 0.3)
ra_trans <- "sqrt"  # sqrt scale separates the many low-abundance isolates
da_colors <- c("-1" = "darkblue", "0" = "white", "1" = "red")
da_labels <- c("-1" = "Depleted", "0" = "Non-significant", "1" = "Enriched")

# Loading data -----------------------------------------------------------------
design <- read.table("../1_data/HordeumSC_metadata.txt", header = TRUE, sep = "\t")
res <- list(
  Rhizosphere = read.csv(
    "3_tables/DA_SynCom_Hordeum_rhizo.csv",
    row.names = 1,
    check.names = FALSE
  ),
  Root = read.csv(
    "3_tables/DA_SynCom_Hordeum_root.csv",
    row.names = 1,
    check.names = FALSE
  )
)
order_colors <- read.table(
  "../../../0_files/Bacterial_order_colors.csv",
  header = TRUE,
  sep = ",",
  comment.char = ""
)

# Preparing data ---------------------------------------------------------------
wt_samples <- design$SampleID[design$Genotype == "WT"]

long <- bind_rows(lapply(names(res), function(cp) {
  x <- res[[cp]]
  wt <- intersect(colnames(x), wt_samples)
  data.frame(
    ASVid = x$ASVid,
    Order = ifelse(is.na(x[[order_col]]), "Unknown", x[[order_col]]),
    Compartment = cp,
    mean_RA = rowMeans(x[, wt, drop = FALSE]),
    x[, paste0("DA_", mutants)],
    check.names = FALSE
  )
}))

# Isolates that are DA in at least one mutant in at least one compartment
da_any <- apply(long[, paste0("DA_", mutants)] != 0, 1, any)
isolate_keep <- unique(long$ASVid[!is.na(da_any) & da_any])
long <- long[long$ASVid %in% isolate_keep, ]

# Isolates sorted by order, then ID (C-locale sort, as in the original plot)
asv_levels <- long %>%
  distinct(ASVid, Order) %>%
  arrange(Order, ASVid, .locale = "C") %>%
  pull(ASVid)

col_levels <- c("Order", "WT", mutants)
panel_levels <- c("Order", "Rhizosphere", "Root")

tax_df <- long %>%
  distinct(ASVid, Order) %>%
  mutate(column = "Order", panel = "Order")

wt_df <- long %>%
  transmute(ASVid, column = "WT", panel = Compartment, mean_RA)

da_df <- long %>%
  select(ASVid, Compartment, all_of(paste0("DA_", mutants))) %>%
  pivot_longer(
    cols = -c(ASVid, Compartment),
    names_to = "column",
    names_prefix = "DA_",
    values_to = "DA"
  ) %>%
  mutate(
    panel = Compartment,
    DA = factor(replace_na(DA, 0), levels = c(-1, 0, 1))
  )

fix_levels <- function(d) {
  d$ASVid <- factor(d$ASVid, levels = asv_levels)  # left to right
  d$column <- factor(d$column, levels = rev(col_levels))
  d$panel <- factor(d$panel, levels = panel_levels)
  d$Host <- host
  d
}
tax_df <- fix_levels(tax_df)
wt_df <- fix_levels(wt_df)
da_df <- fix_levels(da_df)

if (max(wt_df$mean_RA) > max(ra_limits)) {
  message("Mean RA in WT exceeds ", max(ra_limits), "; values are squished.")
}

# Plot -------------------------------------------------------------------------
y_labels <- c(
  "Order" = "",
  "WT" = "WT",
  "symrk" = expression(italic("symrk")),
  "ccamk" = expression(italic("ccamk")),
  "nsp1" = expression(italic("nsp1")),
  "nsp2" = expression(italic("nsp2"))
)
panel_labels <- as_labeller(
  c("Order" = "", "Rhizosphere" = "Rhizo-\nsphere", "Root" = "Root",
    "Lotus" = "Lotus", "Hordeum" = "Hordeum")
)

# The DA layer comes first: with free y scales, rows are ordered per panel in
# the order the layers introduce them, so WT (added next) ends up on top.
p_da_w <- ggplot(mapping = aes(x = ASVid, y = column)) +
  geom_point(data = da_df, aes(fill = DA), shape = 21, size = 2) +
  scale_fill_manual(
    name = "Relative abundance\nmutant vs. WT",
    values = da_colors,
    labels = da_labels,
    drop = FALSE
  ) +
  new_scale_fill() +
  geom_tile(
    data = wt_df,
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
    transform = ra_trans,
    oob = squish
  ) +
  new_scale_fill() +
  geom_tile(data = tax_df, aes(fill = Order)) +
  scale_fill_manual(
    name = "Bacterial order",
    values = setNames(order_colors$Color, order_colors$Order)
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
        fill = c("grey85", "white", "grey85", "grey85"),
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
    strip.text = element_text(size = 6, color = "black", face = "bold"),
    strip.background = element_rect(fill = "grey85", colour = NA),
    strip.switch.pad.grid = unit(0, "pt"),
    legend.text = element_text(size = 6, color = "black"),
    legend.title = element_text(size = 6, color = "black"),
    legend.key.size = unit(0.3, "cm"),
    panel.grid = element_blank(),
    panel.spacing = unit(0.1, "cm"),
    plot.margin = margin(0, 0, 0, 0)
  )

# Saving -----------------------------------------------------------------------
n_asv <- length(asv_levels)
ggsave(
  filename = "2_figures/HordeumSynCom_DA_wide.pdf",
  plot = p_da_w + force_panelsizes(
    rows = unit(c(1, 5, 5) * 0.17, "cm"),
    cols = unit(n_asv * 0.17, "cm"),
    TRUE
  ),
  width = n_asv * 0.17 + 6,
  height = 6,
  units = "cm"
)
saveRDS(object = p_da_w, file = "1_rds_files/HordeumSynCom_DA_wide.rds")
