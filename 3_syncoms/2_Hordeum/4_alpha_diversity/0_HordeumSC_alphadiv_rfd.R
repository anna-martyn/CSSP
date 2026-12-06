# Setup ------------------------------------------------------------------------
# Cleaning up
options(warn = -1)
rm(list = ls())

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Loading packages
pkg <- c("ggplot2", "data.table", "multcompView", "vegan")
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Loading data
# Rarefied ASV table (no input samples, samples with <1000 reads removed)
# containing only ASVs matched to the SynCom, from
# 3_rarefication/HordeumSynCom_rarefication.R
asv_table <- fread(
  "../3_rarefication/1_tables/HordeumSC_rfd_nocontaminants.txt"
)
design <- fread("../1_data/HordeumSC_metadata.txt", drop = 4:6)

design <- design[
  !SampleID %in%
    c(
      "Hv_WT_HvSC_only_rhizo_3",
      "Hv_WT_HvSC_only_endo_3",
      "Hv_ccamk_HvSC_only_rhizo_1"
    )
]
asv_table <- asv_table[, c("ASVid", design$SampleID), with = FALSE]

# Computing alpha diversity
div <- diversity(asv_table[,-1], MARGIN = 2)
alpha_filt <- data.table(SampleID = names(div), Shannon = div)

# Adding Shannon index to metadata
design <- merge(design, alpha_filt, by = "SampleID")

# Genotypes colours
colors <- c(
  "WT" = "#A9C289",
  "symrk" = "#FEDA8B",
  "ccamk" = "#FDB366",
  "nsp1" = "#C0E4EF",
  "nsp2" = "#6EA6CD"
)

# Plot -------------------------------------------------------------------------
# Main theme
main_theme <- theme(
  panel.background = element_blank(),
  panel.grid.major = element_line(color = "gray90"),
  panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
  axis.line.x = element_line(color = "black"),
  axis.line.y = element_line(color = "black"),
  axis.ticks = element_line(color = "black"),
  axis.text.y = element_text(size = 6, color = "black"),
  axis.text.x = element_text(hjust = 1, angle = 30, size = 6, color = "black"),
  legend.text = element_text(size = 6, color = "black"),
  legend.key = element_blank(),
  axis.title.y = element_text(size = 6),
  legend.position = "none",
  strip.text = element_text(size = 6, color = "black", face = "bold"),
  legend.background = element_blank(),
  plot.title = element_text(size = 6, hjust = 1)
)

# Hypothesis testing -----------------------------------------------------------
# Function to perform ANOVA, tukey HSD, and extract letters
anova_letters <- function(comp){
  anova_comp <- aov(Shannon~Genotype, data = design[Compartment == comp])
  tk_comp <- TukeyHSD(anova_comp)
  letters <- multcompLetters(tk_comp$Genotype[,"p adj"])
  letters <- letters$Letters
  return(data.table(
    Compartment = comp,
    Genotype = names(letters),
    Letter = letters
  ))
}

# Applyign function and merging results
anova_root <- anova_letters("Root")
anova_rhizo <- anova_letters("Rhizosphere")
anova_res <- rbind(anova_root, anova_rhizo)

design <- merge(
  design,
  anova_res,
  by = c("Compartment", "Genotype"),
  all.x = TRUE
)

# Adding y-position for letters
design_y_pos <- design[,.(y_pos = max(Shannon)),.(Compartment, Genotype)]
design <- merge(
  design,
  design_y_pos,
  c("Compartment", "Genotype"),
  all.x = TRUE
)

# Setting factor levels
design[, ":="(
  Genotype = factor(
    Genotype,
    levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
  ),
  Compartment = factor(
    Compartment,
    levels = c("Rhizosphere", "Root", "Nodules")
  )
)]

# Boxplot
box_plot <- ggplot(design, aes(x = Genotype, y = Shannon, fill = Genotype)) +
  geom_boxplot(width = 0.3, outlier.color = NA, alpha = 0.7, linewidth = 0.3) +
  geom_jitter(position = position_jitter(width = 0), size = 1, alpha = 0.5) +
  geom_text(
    data = design,
    aes(x = Genotype, y = y_pos * 1.05, label = Letter),
    inherit.aes = FALSE,
    size = 6 /.pt
  ) +
  scale_fill_manual(values = colors) +
  main_theme +
  labs(y = "", x = "") +
  scale_x_discrete(
    labels = c(
      "WT" = "WT",
      "symrk" = expression(italic("symrk")),
      "ccamk" = expression(italic("ccamk")),
      "nsp1" = expression(italic("nsp1")),
      "nsp2" = expression(italic("nsp2"))
    )
  ) +
  facet_wrap(~Compartment, scales = "free_x", space = "free_x") +
  # expand_limits(y = 0)+
  NULL

# Saving object
saveRDS(
  object = box_plot,
  file = "1_rds_files/HordeumSC_Shannon_matchedASVsonly_rfd.rds"
)

ggsave(
  filename = "2_figures/HordeumSC_Shannon_matchedASVsonly_rfd.pdf",
  plot = box_plot,
  width = 15,
  height = 6,
  units = "cm"
)
