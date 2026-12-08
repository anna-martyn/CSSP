# Setup ------------------------------------------------------------------------
pkg <- c("data.table", "ggplot2", "ggh4x", "cowplot")
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Genotype colours
cols <- c(
  "WT" = "#A9C289",
  "symrk" = "#FEDA8B",
  "ccamk" = "#FDB366",
  "nsp1" = "#C0E4EF",
  "nsp2" = "#6EA6CD",
  "control" = "#cecece"
)

## Loading Lotus data ----------------------------------------------------------
# Lotus feature table filtered for background features
metabolite_data_Lj <- fread(
  "../2_background_removal/1_tables/feature_table_Lotus_filtered_pqn.csv"
)

design_Lj <- fread(
  "../1_data/1_Lotus/LotusCSSP_RootEx_metadata.txt",
  drop = 4:6
)

# Setting sample names in metadata
design_Lj[, Sample_ID := paste0("Sample", Sample_ID)]

# Removing samples not in feature table from metadata
design_Lj <- design_Lj[ Sample_ID %in% colnames(metabolite_data_Lj)]

# Removing control samples from metadata and feature table
non_control_samples <- design_Lj[Genotype != "control", Sample_ID]
design_Lj <- design_Lj[Sample_ID %in% non_control_samples]
metabolite_data_Lj <- metabolite_data_Lj[,
  c("Feature", non_control_samples),
  with = FALSE
]

## Loading Hordeum data --------------------------------------------------------
metabolite_data_Hv <- fread(
  "../2_background_removal/1_tables/feature_table_Hordeum_filtered_pqn.csv"
)
design_Hv <- fread(
  "../1_data/2_Hordeum/HordeumCSSP_RootEx_metadata.txt",
  drop = c(2, 4:7)
)

# Setting sample names in metadata
design_Hv[, Sample_ID := paste0("Sample", Sample_ID)]

# Removing samples not in feature table from metadata
design_Hv <- design_Hv[ Sample_ID %in% colnames(metabolite_data_Hv)]

# Adding plant variable to hordeum metadata
design_Hv[,Plant := "Hordeum"]

# Boxplots for highlighted features --------------------------------------------
## Lotus -----------------------------------------------------------------------
highlighted_features_Lj <- paste0(
  "Feature",
  c(270, 441, 848, 928, 1783, 1130, 903, 932, 439)
)

# Setting more instructive names for highlighted features
name_change <- c(
  "Feature270" = "Coumaric\nacid (F270)",
  "Feature441" = "Ferulic acid\n (F441)",
  "Feature848" = "Liquiritigenin\n (F848)",
  "Feature928" = "Naringenin\n (F928)",
  "Feature1783" = "Quercetin\n (F1783)",
  "Feature1130" = "Diosmetin\n (F1130)",
  "Feature903" = "Formonetin\n (F903)",
  "Feature932" = "Vestitol\n (F932)",
  "Feature439" = "Buxuletin/Sco-\npoletin (F439)"
)

# Setting factor levels
highlighted_features_Lj <- factor(
  highlighted_features_Lj,
  levels = highlighted_features_Lj
)

# Long form feature table
metabolite_long_Lj <- melt(
  data = metabolite_data_Lj,
  id.vars = 1,
  variable.name = "Sample_ID",
  value.name = "Intensity"
)

# Keeping only highligted features in long form feature table
metabolite_long_Lj <- metabolite_long_Lj[Feature %in% highlighted_features_Lj]

# Adding metadata to long feature table
metabolite_long_Lj <- merge(metabolite_long_Lj, design_Lj, "Sample_ID")

# Loading p-values from genotype effects
p_vals_dt <- fread("../4_genotype_effects/1_tables/p_adj_Lj.csv")

# Cleaning up column names
colnames(p_vals_dt) <- gsub("_p_adj", "", colnames(p_vals_dt))

# Long form
p_vals_dt <- melt(
  data = p_vals_dt,
  id.vars = 1,
  variable.name = "Genotype",
  value.name = "p_adj"
)

# Keep only highligted features
p_vals_dt <- p_vals_dt[Feature %in% highlighted_features_Lj]

# Adding significance indicator (*)
# p_vals_dt[, text := ifelse(p_adj < 0.05, "*", "")]
p_vals_dt[,
  text := fcase(
    p_adj < 0.05 , "*" , between(p_adj, 0.05, 0.1) , "✖" ,
    default = ""
  )
]
p_vals_dt[, Genotype := gsub("Genotype", "", Genotype)]

# Adding y-position for significance indicator
y_pos <- metabolite_long_Lj[, .(y_pos = max(Intensity)), list(Feature, Genotype)]
p_vals_dt <- merge(p_vals_dt, y_pos, by = c("Feature", "Genotype"))

# Changing feature names according to name_change vector and setting factor levels
metabolite_long_Lj[, Feature := name_change[as.character(Feature)]]
metabolite_long_Lj[, Feature := factor(Feature, levels = name_change)]
p_vals_dt[, Feature := name_change[as.character(Feature)]]
p_vals_dt[, Feature := factor(Feature, levels = name_change)]

# Loading non-significant results of interest
no_test_dt <- fread(
  "../4_genotype_effects/1_tables/non_sig_features_of_interest_Lotus.csv"
)

# Long format
no_test_dt <- melt(
  no_test_dt,
  id.vars = 1,
  variable.name = "Genotype",
  value.name = "diff"
)

# Keep only highlighted features
no_test_dt <- no_test_dt[Feature %in% highlighted_features_Lj]

# Changing feature names according to name_change vector and setting factor levels
no_test_dt[, Feature := name_change[as.character(Feature)]]
no_test_dt[, Feature := factor(Feature, levels = name_change)]

# Merge with p-value table
p_vals_dt <- merge(
  p_vals_dt,
  no_test_dt,
  by = c("Feature", "Genotype"),
  all.x = TRUE
)

# Marking non-significant but interesting results with a triangle (here, we 
# define a non-significant result as 'interesting' if the feature is never 
# measured in the mutant, but present WT or vice-versa)
p_vals_dt[p_adj > 0.05 & diff != 0, text := "▲"]

# Adjusting y-position of significance indicator
p_vals_dt[, y_pos := y_pos * 1.05]

# Manually adjusting y-position of some labels for aesthetic reasons
p_vals_dt[p_adj > 0.05 & diff != 0 & grepl("F848", Feature), y_pos := 1500]
p_vals_dt[p_adj > 0.05 & diff != 0 & grepl("F439", Feature), y_pos := 1200]
p_vals_dt[Genotype %in% c("ccamk", "nsp1", "nsp2") & grepl("F441", Feature), y_pos := c(1500, 500, 500)]
p_vals_dt[Genotype == "nsp2" & grepl("F903", Feature), y_pos := 200]
p_vals_dt[Genotype == "nsp1" & grepl("F932", Feature), y_pos := 50000]
p_vals_dt[Genotype %in% c("nsp1", "nsp2") & grepl("F270", Feature), y_pos := c(5000, 14000)]
p_vals_dt[Genotype %in% c("nsp1", "nsp2") & grepl("F1783", Feature), y_pos := 250]

# Setting factor level
metabolite_long_Lj[,
  Genotype := factor(
    Genotype,
    levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
  )
]

# Plot
box_plot_highlighted_Lj <- ggplot(
  metabolite_long_Lj,
  aes(x = Genotype, y = Intensity, fill = Genotype)
) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.color = "red") +
  geom_boxplot(linewidth = 0.2, outliers = FALSE) +
  facet_wrap(~Feature, scales = "free", ncol = 3) +
  geom_label(
    data = p_vals_dt[text == "*"],
    aes(y = y_pos, label = text),
    linewidth = NA,
    alpha = 0,
    size = 12 / .pt
  ) +
  geom_label(
    data = p_vals_dt[text != "*"],
    aes(y = y_pos, label = text),
    linewidth = NA,
    alpha = 0,
    size = 6 / .pt
  ) +
  scale_fill_manual(values = cols, breaks = names(cols)) +
  theme_bw() +
  ggtitle("Lotus") +
  theme(
    legend.position = "right",
    strip.background = element_rect(colour = NA),
    axis.title.y = element_text(hjust = 0.2),
    axis.title = element_text(size = 6),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 6, colour = "black"),
    strip.text = element_text(colour = 'black', size = 6, face = "bold"),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 6),
    plot.title = element_text(size = 6, hjust = 0.5, face = "bold"),
    plot.margin = margin(l = 0.1, r = 0.1, t = 0.5, b = 0.5, unit = "line"),
    legend.margin = margin(t = 20, unit = "pt")
  ) +
  facetted_pos_scales(
    y = list(
      Feature == "Formonetin\n (F903)" ~
        scale_y_continuous(limits = c(0, 5000)),
      Feature == "Vestitol\n (F932)" ~
        scale_y_continuous(limits = c(0, 2e+5))
    )
  ) +
  labs(x = NULL, title = "Lotus") +
  guides(fill = "none")

## Hordeum ---------------------------------------------------------------------
highlighted_features_Hv <- paste0(
  "Feature",
  c(2320, 1541, 2155, 494, 2970, 3094)
)

# Setting more instructive names for highlighted features
name_change <- c(
  "Feature2320" = "Gibberellin A11\n (F2320)",
  "Feature1541" = "Epidihydro-\nphaseic acid \n(F1541)",
  "Feature494" = "Esculetin\n (F494)",
  "Feature2155" = "Trihydroxy-\noctadecenoic \nacid (F2155)",
  "Feature2970" = "Symplocoside\n (F2970)",
  "Feature3094" = "Tetracentron-\nside A (F3094)"
)

# Setting factor levels
highlighted_features_Hv <- factor(
  highlighted_features_Hv,
  levels = highlighted_features_Hv
)

# Long form feature table
metabolite_long_Hv <- melt(
  data = metabolite_data_Hv,
  id.vars = 1,
  variable.name = "Sample_ID",
  value.name = "Intensity"
)

# Keeping only highligted features in long form feature table
metabolite_long_Hv <- metabolite_long_Hv[Feature %in% highlighted_features_Hv]

# Adding metadata to long feature table
metabolite_long_Hv <- merge(metabolite_long_Hv, design_Hv, "Sample_ID")

# Loading p-values from genotype effects
p_vals_dt <- fread("../4_genotype_effects/1_tables/p_adj_Hv.csv")

# Cleaning up column names
colnames(p_vals_dt) <- gsub("_p_adj", "", colnames(p_vals_dt))

# Long form
p_vals_dt <- melt(
  data = p_vals_dt,
  id.vars = 1,
  variable.name = "Genotype",
  value.name = "p_adj"
)

# Keep only highligted features
p_vals_dt <- p_vals_dt[Feature %in% highlighted_features_Hv]
p_vals_dt[, Genotype := gsub("Genotype", "", Genotype)]

# Adding significance indicator (*)
# p_vals_dt[, text := ifelse(p_adj < 0.05, "*", "")]
p_vals_dt[,
  text := fcase(
    p_adj < 0.05 , "*" , between(p_adj, 0.05, 0.1) , "✖" ,
    default = ""
  )
]

# Adding y-position for significance indicator
y_pos <- metabolite_long_Hv[,
  .(y_pos = max(Intensity)),
  list(Feature, Genotype)
]
p_vals_dt <- merge(p_vals_dt, y_pos, by = c("Feature", "Genotype"))

# Changing feature names according to name_change vector and setting factor levels
metabolite_long_Hv[, Feature := name_change[as.character(Feature)]]
metabolite_long_Hv[, Feature := factor(Feature, levels = name_change)]
p_vals_dt[, Feature := name_change[as.character(Feature)]]
p_vals_dt[, Feature := factor(Feature, levels = name_change)]

# Loading non-significant results of interest
no_test_dt <- fread("../4_genotype_effects/1_tables/non_sig_features_of_interest_Hordeum.csv")

# Long format
no_test_dt <- melt(
  no_test_dt,
  id.vars = 1,
  variable.name = "Genotype",
  value.name = "diff"
)

# Keep only highlighted features
no_test_dt <- no_test_dt[Feature %in% highlighted_features_Hv]

# Changing feature names according to name_change vector and setting factor levels
no_test_dt[, Feature := name_change[as.character(Feature)]]
no_test_dt[, Feature := factor(Feature, levels = name_change)]

# Merge with p-value table
p_vals_dt <- merge(
  p_vals_dt,
  no_test_dt,
  by = c("Feature", "Genotype"),
  all.x = TRUE
)

# Marking non-significant but interesting results with a triangle (here, we 
# define a non-significant result as 'interesting' if the feature is never 
# measured in the mutant, but present WT or vice-versa)
p_vals_dt[p_adj > 0.05 & diff != 0, text := "▲"]

# Adjusting y-position of significance indicator
p_vals_dt[, y_pos := y_pos * 1.05]

# Manually adjusting y-position of some labels for aesthetic reasons
p_vals_dt[p_adj > 0.05 & diff != 0, y_pos := 50]
p_vals_dt[Genotype %in% c("ccamk", "nsp1", "nsp2") & grepl("F1541", Feature), y_pos := c(50, 160, 130)]
p_vals_dt[Genotype %in% c("ccamk", "nsp1", "nsp2") & grepl("F2320", Feature), y_pos := 100]
# p_vals_dt[Genotype == "ccamk" & grepl("F2970", Feature), y_pos := 750]
# p_vals_dt[Genotype == "symrk" & grepl("F3094", Feature), y_pos := 1900]
p_vals_dt[Genotype %in% c("ccamk", "nsp1") & grepl("F2155", Feature), y_pos := c(12000, 23000)]

# Setting factor level
metabolite_long_Hv[,
  Genotype := factor(
    Genotype,
    levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
  )
]

# Plot
box_plot_highlighted_Hv <- ggplot(
  metabolite_long_Hv,
  aes(x = Genotype, y = Intensity, fill = Genotype)
) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.color = "red") +
  geom_boxplot(linewidth = 0.2, outliers = FALSE) +
  facet_wrap(~Feature, scales = "free", ncol = 3) +
  geom_label(
    data = p_vals_dt[text == "*"],
    aes(y = y_pos, label = text),
    linewidth = NA,
    alpha = 0,
    size = 12 / .pt
  ) +
  geom_label(
    data = p_vals_dt[text != "*"],
    aes(y = y_pos, label = text),
    linewidth = NA,
    alpha = 0,
    size = 6 / .pt
  ) +
  scale_fill_manual(values = cols, breaks = names(cols)) +
  theme_bw() +
  ggtitle("Hordeum") +
  theme(
    legend.position = "right",
    strip.background = element_rect(colour = NA),
    axis.title = element_text(size = 6),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 6, colour = "black"),
    strip.text = element_text(colour = 'black', size = 6, face = "bold"),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 6),
    plot.title = element_text(size = 6, hjust = 0.5, face = "bold"),
    plot.margin = margin(l = 0.1, r = 0.1, t = 0.5, b = 0.5, unit = "line"),
    legend.margin = margin(t = 20, unit = "pt")
  ) +
  labs(x = NULL, y = " ") +
  guides(fill = "none") +
  facetted_pos_scales(
    y = list(
      Feature == "Trihydroxy-\noctadecenoic \nacid (F2155)" ~
        scale_y_continuous(limits = c(0, 30000))
    )
  ) +
  NULL

box_plot_highlighted <- plot_grid(
  box_plot_highlighted_Lj, box_plot_highlighted_Hv,
  ncol = 1,
  rel_heights = c(0.54, 0.46)
)

saveRDS(
  object = box_plot_highlighted,
  file = "1_rds_files/box_plot_highlighted.rds"
)

ggsave(
  filename = "2_figures/box_plot_highlighted.pdf",
  plot = box_plot_highlighted,
  width = 9,
  height = 18,
  units = "cm",
  device = cairo_pdf
)
