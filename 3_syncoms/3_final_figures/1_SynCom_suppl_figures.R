# Cleaning up
options(warn = -1)
rm(list = ls())

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Loading packages
pkg <- c("ggplot2", "ggtext", "ggpubr", "cowplot", "svglite")
for(pk in pkg){
  library(pk, character.only = TRUE)
}
 
# Loading plots
shannon_plot_Lj <- readRDS(
  "../1_Lotus/5_alpha_diversity/1_rds_files/LotusSC_Shannon_matchedASVsonly_rfd_combined.rds"
)
shannon_plot_Hv <- readRDS(
  "../2_Hordeum/4_alpha_diversity/1_rds_files/HordeumSC_Shannon_matchedASVsonly_rfd.rds"
)
cpcoa_plot_Lj <- readRDS(
  "../1_Lotus/6_cpcoa_pcoa/1_rds_files/LotusSC_cpcoa_matched_ASVs.rds"
)
cpcoa_plot_Hv <- readRDS(
  "../2_Hordeum/5_cpcoa_pcoa/1_rds_files/HordeumSC_cpcoa_matched_ASVs.rds"
)
bar_plot_Lj <- readRDS(
  "../1_Lotus/7_stackedbp_barplots/1_rds_files/LotusSC_order_RA_stackedbp.rds"
)
bar_plot_Hv <- readRDS(
  "../2_Hordeum/6_stackedbp_barplots/1_rds_files/HordeumSC_order_RA_stackedbp.rds"
)
box_plot_nodules <- readRDS(
  "../1_Lotus/3_nodule_cts/1_rds_files/LotusSC_nodule_cts.rds"
)
box_plot_symbionts <- readRDS(
  "../1_Lotus/9_symbionts/1_rds_files/LotusSynCom_symbionts_RA.rds"
)
bubble_plot <- readRDS(
  "../1_Lotus/8_DA_maaslin2/1_rds_files/LotusSynCom_DA_withNodule.rds"
)

order_bar_plot <- readRDS("1_rds_files/Plot_RA_sign_orders.rds")
lgd <- readRDS("../1_Lotus/8_DA_maaslin2/1_rds_files/legend.rds")

blank <- ggplot() + theme_void()

# Extracting legends for for CPCoA plots
legend_cpcoa <- ggpubr::get_legend(
  cpcoa_plot_Lj +
    guides(
      color = guide_legend(title = "Genotype"),
      shape = guide_legend(title = "Compartment")
    ) +
    theme(legend.position = "right")
)

# Removing legends
cpcoa_plot_Lj <- cpcoa_plot_Lj + theme(legend.position = "none")
cpcoa_plot_Hv <- cpcoa_plot_Hv + theme(legend.position = "none")

row1 <- plot_grid(
  blank, box_plot_nodules, shannon_plot_Lj,
  nrow = 1,
  labels = c("A", "B", "C"),
  label_size = 8,
  rel_widths = c(0.3, 0.25, 0.45)
)

row2 <- plot_grid(
  shannon_plot_Hv, cpcoa_plot_Lj, cpcoa_plot_Hv, legend_cpcoa,
  nrow = 1,
  labels = c("D", "E", "F", ""),
  label_size = 8,
  rel_widths = c(0.3, 0.275, 0.275, 0.15)
)

final_plot1 <- plot_grid(
  row1,
  row2,
  order_bar_plot,
  ncol = 1,
  labels = c("", "", "G"),
  label_size = 8,
  rel_heights = c(0.3, 0.3, 0.4)
)

ggsave(
  filename = "Suppl_Figure9_SynCom.pdf",
  plot = final_plot1,
  width = 18,
  height = 22,
  unit = "cm"
)

row3 <- plot_grid(
  bar_plot_Lj, 
  bar_plot_Hv,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 8,
  rel_widths = c(0.5, 0.5)
)

final_plot2 <- plot_grid(
  row3,
  box_plot_symbionts,
  bubble_plot,
  lgd,
  ncol = 1,
  labels = c("", "C", "D"),
  label_size = 8,
  rel_heights = c(0.3, 0.24, 0.4, 0.06)
)

ggsave(
  filename = "Suppl_Figure10_SynCom.pdf",
  plot = final_plot2,
  width = 18,
  height = 20,
  unit = "cm"
)

ggsave(
  filename = "Suppl_Figure10_SynCom.svg",
  plot = final_plot2,
  width = 18,
  height = 20,
  unit = "cm"
)

