# Root exudate LC-MS runs - analytical stability

# Background info --------------------------------------------------------------
# Lotus: every sample was spiked with two internal standards: vanillin-(phenyl-13C6)
# before extraction and (+)-abscisic acid-d6 (D6-ABA) at the final step. A pooled
# QC sample was injected every 7th injection. The control charts show the two
# internal standards in the pooled QCs.
#
# Hordeum: no pooled QC; a reference standard mix ("std2") was injected
# throughout the run (every 16-30 injections). The run also contained samples of
# other experiments; the 24 samples of this study (Sample_ID 448-471) were all
# injected in one block early in the run (shaded in the figure), before an
# instrument stop (MeOH shutdown, dotted line).
# Compounds of the mix are excluded only if there is an analytical reason:
# not detected in all std2 injections (stigmasterol, tartaric acid) or unstable in
# solution (quercetin). The remaining 13 compounds are shown. CVs of all compounds
# of the mix are saved in a separate table for transparency.
#
# Peak areas were extracted with TASQ (Bruker). For each compound, peak areas are
# plotted in injection order as % of the compound's mean, with warning limits
# (mean +/- 2 SD) and action limits (mean +/- 3 SD). Mean and SD are calculated
# from the QC injections only (Lotus) or the std2 injections only (Hordeum).
# Note: in Lotus, internal-standard areas in samples are ~30% lower than in the
# pooled QCs, so samples and QCs are not combined in one chart.

# Set working directory --------------------------------------------------------
setwd(dirname(rstudioapi::getSourceEditorContext()$path))

# Load required packages -------------------------------------------------------
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(cowplot)

# Settings ---------------------------------------------------------------------
lj_aba_file <- "./1_data/Lotus/20240320_CSSP_mutants_neg_rerun_D6ABA.csv"
lj_van_file <- "./1_data/Lotus/20240320_CSSP_mutants_neg_rerun_vanillin.csv"
hv_file     <- "./1_data/Hordeum/230403_RootX_AnnaBatch4_neg_targeted.csv"

# Hordeum: compounds of the standard mix shown
hv_keep <- c("Camphoric Acid", "Cinnamic Acid", "Epicatechin", "Ferulic Acid",
             "Fumaric Acid", "Ketopinic Acid", "L-Tryptophan", "Malic Acid",
             "Naringenin", "p-Coumaric Acid", "Salicylic Acid", "Suberic Acid",
             "Succinic Acid")

# Hordeum: std2 injections used (std2_RA4_2 is a duplicate injection of the
# calibration series and is not used)
hv_std_pattern <- "std2_RA4_1_"

# Hordeum: instrument stops (marked by a dotted line)
hv_event_tag <- "Shutdown"

# Hordeum: samples of this study (Sample_ID in the injection name, see metadata;
# e.g. 448 = neg_230403_AnnaBatch4_448_RB4_1_16949)
hv_sample_ids <- 448:471

out_prefix <- "Figure_S13_QC_control_charts"

# Functions --------------------------------------------------------------------

# Mean, SD, CV and position relative to the limits per compound
add_stats <- function(df) {
  df %>%
    group_by(compound) %>%
    mutate(mu = mean(area), s = sd(area), cv = 100 * s / mu,
           rel = 100 * area / mu,
           outside_2s = abs(area - mu) > 2 * s,
           outside_3s = abs(area - mu) > 3 * s) %>%
    ungroup() %>%
    mutate(panel = sprintf("%s (CV %.1f%%)", compound, cv))
}

# Control chart in % of the mean; limits at 100 +/- 2 CV and 100 +/- 3 CV.
# Optional: dotted vertical lines (vlines) and a shaded range of injections (shade).
cc_plot <- function(df, ncol, xlab, vlines = numeric(0), shade = NULL) {
  lim <- df %>%
    distinct(panel, cv) %>%
    crossing(k = c(-3, -2, 0, 2, 3)) %>%
    mutate(y    = 100 + k * cv,
           kind = case_when(k == 0 ~ "mean", abs(k) == 3 ~ "action", TRUE ~ "warning"))
  ggplot(df, aes(position, rel)) +
    (if (!is.null(shade))
      annotate("rect", xmin = shade[1], xmax = shade[2], ymin = -Inf, ymax = Inf,
               fill = "grey92")
     else NULL) +
    geom_hline(data = lim, aes(yintercept = y, colour = kind, linetype = kind),
               linewidth = 0.4) +
    (if (length(vlines) > 0)
      geom_vline(xintercept = vlines, linetype = "dotted", colour = "grey40", linewidth = 0.4)
     else NULL) +
    geom_line(colour = "#2a6fdb", linewidth = 0.3) +
    geom_point(aes(fill = outside_2s), shape = 21, colour = "white", size = 1.5, stroke = 0.3) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    scale_colour_manual(values = c(action = "#c0392b", warning = "#e08e0b", mean = "grey20"),
                        guide = "none") +
    scale_linetype_manual(values = c(action = "solid", warning = "dashed", mean = "solid"),
                          guide = "none") +
    scale_fill_manual(values = c(`FALSE` = "#2a6fdb", `TRUE` = "#c0392b"), guide = "none") +
    labs(x = xlab, y = "Peak area (% of mean)") +
    theme_classic(base_size = 6) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 6, hjust = 0),
          axis.text = element_text(size = 6, colour = "black"),
          panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))
}


# Lotus: internal standards in pooled QCs --------------------------------------

# D6-ABA export: one "injection;area;..." line per injection (other lines skipped)
aba <- tibble(line = readLines(lj_aba_file, encoding = "latin1")) %>%
  separate(line, into = c("injection", "area"), sep = ";", extra = "drop", fill = "right") %>%
  mutate(area = suppressWarnings(as.numeric(area))) %>%
  filter(str_detect(injection, "_\\d+$"), !is.na(area)) %>%
  mutate(standard = "D6-ABA")

# Vanillin export: one row, one column per injection (incl. blanks and calibration
# standards, which are removed by keeping only the injections of the D6-ABA file)
van <- read.csv(lj_van_file, check.names = FALSE) %>%
  select(-Name, -Formula, -RT, -`m/z`) %>%
  pivot_longer(everything(), names_to = "injection", values_to = "area") %>%
  filter(injection %in% aba$injection) %>%
  mutate(standard = "vanillin")

# Run order: the instrument injection number is the last number of the name
lj <- bind_rows(van, aba) %>%
  mutate(inj_no = as.integer(str_extract(injection, "\\d+$"))) %>%
  group_by(standard) %>%
  arrange(inj_no, .by_group = TRUE) %>%
  mutate(position = row_number()) %>%
  ungroup()

# Internal standards in samples vs. QCs (for information; samples are not plotted)
lj %>%
  mutate(type = ifelse(str_detect(injection, "^QC"), "QC", "Sample")) %>%
  group_by(standard, type) %>%
  summarise(n = n(), mean = mean(area), CV = 100 * sd(area) / mean(area),
            rho_run_order = cor(position, area, method = "spearman"), .groups = "drop") %>%
  print()

lj_qc <- lj %>%
  filter(str_detect(injection, "^QC")) %>%
  mutate(compound = recode(standard,
                           vanillin = "Vanillin-(phenyl-13C6)",
                           `D6-ABA` = "(+)-Abscisic acid-d6")) %>%
  add_stats()


# Hordeum: reference standard mix -----------------------------------------------
hv_all <- read.csv(hv_file, check.names = FALSE) %>%
  filter(!is.na(Name), Name != "")
stopifnot(all(hv_keep %in% hv_all$Name))

inj_cols <- colnames(hv_all)[-(1:4)]
run_pos  <- setNames(seq_along(inj_cols), inj_cols)

# Run positions of the samples of this study (shaded in the figure)
sample_x <- run_pos[str_detect(inj_cols,
                               paste0("AnnaBatch4_(", paste(hv_sample_ids, collapse = "|"), ")_"))]
cat("Samples of this study:", length(sample_x), "injections, run positions",
    paste(range(sample_x), collapse = "-"), "\n")
stopifnot(length(sample_x) == length(hv_sample_ids))   # each sample injected once

# CV of all compounds in the std2 injections (incl. excluded compounds)
cv_all <- hv_all %>%
  select(Name, RT, all_of(inj_cols)) %>%
  pivot_longer(-c(Name, RT), names_to = "injection", values_to = "area") %>%
  filter(str_detect(injection, hv_std_pattern)) %>%
  group_by(Name, RT) %>%
  summarise(n_injections = n(), n_detected = sum(area > 0),
            CV_pct = round(100 * sd(area) / mean(area), 1), .groups = "drop") %>%
  mutate(shown = Name %in% hv_keep) %>%
  arrange(desc(shown), CV_pct)
write_tsv(cv_all, paste0(out_prefix, "_Hordeum_all_compounds_CV.tsv"))
print(cv_all, n = Inf)

# std2 injections of the compounds shown
hv <- hv_all %>%
  filter(Name %in% hv_keep) %>%
  select(Name, all_of(inj_cols)) %>%
  pivot_longer(-Name, names_to = "injection", values_to = "area") %>%
  filter(str_detect(injection, hv_std_pattern)) %>%
  mutate(position = run_pos[injection],
         compound = str_replace(Name, " Acid", " acid")) %>%
  add_stats()

# Instrument stops between the first and last std2 injection
event_x <- run_pos[str_detect(inj_cols, hv_event_tag)]
event_x <- event_x[event_x > min(hv$position) & event_x < max(hv$position)]
cat("Instrument stop at run position", event_x, "\n")

# std2 injections bracketing the samples of this study (the last one before the
# first sample to the first one after the last sample), in % of the mean
bracket <- c(max(hv$position[hv$position < min(sample_x)]),
             min(hv$position[hv$position > max(sample_x)]))
hv %>%
  filter(position >= bracket[1], position <= bracket[2]) %>%
  mutate(rel = round(rel)) %>%
  select(compound, position, rel) %>%
  pivot_wider(names_from = position, values_from = rel, names_prefix = "inj_") %>%
  as.data.frame() %>% print(row.names = FALSE)


# Summary table ----------------------------------------------------------------
qc_summary <- bind_rows(lj_qc %>% mutate(host = "Lotus"),
                        hv %>% mutate(host = "Hordeum")) %>%
  group_by(host, compound) %>%
  summarise(n_injections = n(), CV_pct = round(first(cv), 1),
            min_pct_of_mean = round(min(rel), 1), max_pct_of_mean = round(max(rel), 1),
            n_outside_2SD = sum(outside_2s), n_outside_3SD = sum(outside_3s),
            .groups = "drop")
write_tsv(qc_summary, paste0(out_prefix, "_summary.tsv"))
print(qc_summary, n = Inf)


# Figure -----------------------------------------------------------------------
p_lj <- cc_plot(lj_qc, ncol = 2, xlab = "Injection no. (samples and pooled QCs)")
p_hv <- cc_plot(hv, ncol = 5, xlab = "Injection no. in sequence",
                vlines = event_x, shade = range(sample_x))

fig <- plot_grid(p_lj, p_hv, ncol = 1, labels = c("A", "B"), label_size = 8,
                 rel_heights = c(1, 2.3))

ggsave(paste0(out_prefix, ".pdf"), fig, width = 18, height = 16, units = "cm")
print(fig)
