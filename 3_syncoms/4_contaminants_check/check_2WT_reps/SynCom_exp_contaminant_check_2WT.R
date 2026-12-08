# Lotus and Hordeum SynCom experiments - non-SynCom features (contaminants)
# SENSITIVITY CHECK: Hordeum wild-type samples rhizo_1 and endo_1 removed
# (two wild-type replicates per compartment instead of three)

# Background info --------------------------------------------------------------
# Same analysis as SynCom_contaminant_check.R (Suppl. Fig. S10), except that
# wild-type replicate 1 of the Hordeum rhizosphere and root is removed before
# all calculations. Output is written to a separate folder (Results_2WT) so the
# main results are not overwritten. Lotus is unchanged.
#
# Notes:
# - With 2 vs. 6 samples, the Wilcoxon rank-sum test cannot reach p < 0.05
#   (smallest possible p ~ 0.07), so all mutant vs. wild-type comparisons in
#   panel A will be "ns" for Hordeum. Compare the distributions, not the stars.
# - The differential abundance check (part 3d of the main script) is skipped:
#   the MaAsLin2 results were calculated with three wild-type replicates.

# Set working directory --------------------------------------------------------
setwd(dirname(rstudioapi::getSourceEditorContext()$path))

# Load required packages -------------------------------------------------------
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(vegan)
library(cowplot)

# Settings ---------------------------------------------------------------------

# Hordeum wild-type samples to remove (matched by the end of the sample ID)
exclude_pattern <- "_(rhizo|endo)_3$"

# Input files per host ---------------------------------------------------------
cfg_lotus <- list(
  host           = "Lotus",
  feature_file   = "../../1_Lotus/1_data/LotusSC_ASVtable.tsv",
  metadata_file  = "../../1_Lotus/1_data/LotusSC_metadata.txt",
  taxonomy_file  = "../../1_Lotus/1_data/LjSC_taxonomy.txt",
  syncom_pattern = "Lj",
  spike_ids      = c("85fa8bb918a926d97659d9b64ca6fedd"))

cfg_hordeum <- list(
  host           = "Hordeum",
  feature_file   = "../../2_Hordeum/1_data/HordeumSC_ASVtable.tsv",
  metadata_file  = "../../2_Hordeum/1_data/HordeumSC_metadata.txt",
  taxonomy_file  = "../../2_Hordeum/1_data/CerealSC_taxonomy_May23.txt",
  syncom_pattern = "_",
  spike_ids      = c())

# Non-inoculated Enterobacterales strain (two features, likely different 16S
# rRNA operons of the same strain) and the share of reads above which a sample
# is considered to carry it
entero_ids <- c("931ceae7b121c3a084311d252fdda9a5",
                "43345457cb99c4e2f14704a90367f918")
entero_threshold <- 5

# Labels for non-SynCom features shown individually in the composition plot
feature_labels <- c(
  "931ceae7b121c3a084311d252fdda9a5" = "Enterobacterales (ASV 1)",
  "43345457cb99c4e2f14704a90367f918" = "Enterobacterales (ASV 2)",
  "fe9bac93c378d88d9c0c7b6898f0116c" = "fe9bac93 (97% to P4_C7)")

# Non-SynCom features with at least this share (%) of all non-SynCom reads in
# wild-type plants (either compartment) are shown individually
min_share <- 5

out_dir <- "Results_2WT"
dir.create(out_dir, showWarnings = FALSE)

# Samples with fewer reads are excluded (same criterion as for alpha diversity)
min_reads <- 1000

# Factor levels and colours ----------------------------------------------------
genotype_order    <- c("WT", "symrk", "ccamk", "nsp1", "nsp2")
compartment_order <- c("Rhizosphere", "Root")
colors <- c("WT" = "#A9C289", "symrk" = "#FEDA8B", "ccamk" = "#FDB366",
            "nsp1" = "#C0E4EF", "nsp2" = "#6EA6CD")
genotype_labels <- c(WT = "WT", symrk = expression(italic(symrk)),
                     ccamk = expression(italic(ccamk)),
                     nsp1 = expression(italic(nsp1)),
                     nsp2 = expression(italic(nsp2)))

# Functions --------------------------------------------------------------------
load_host <- function(cfg) {
  feat <- read_tsv(cfg$feature_file, skip = 1, show_col_types = FALSE)
  colnames(feat)[1] <- "ASV"
  feat <- feat %>% filter(!ASV %in% cfg$spike_ids)
  
  meta <- read_tsv(cfg$metadata_file, show_col_types = FALSE) %>%
    dplyr::rename(sample_id = SampleID, genotype = Genotype, compartment = Compartment) %>%
    filter(compartment %in% compartment_order) %>%
    mutate(genotype    = factor(genotype, levels = genotype_order),
           compartment = factor(compartment, levels = compartment_order))
  stopifnot(!any(is.na(meta$genotype)))
  
  feat %>%
    pivot_longer(-ASV, names_to = "sample_id", values_to = "count") %>%
    filter(sample_id %in% meta$sample_id) %>%
    mutate(syncom = grepl(cfg$syncom_pattern, ASV), host = cfg$host) %>%
    left_join(meta %>% dplyr::select(sample_id, genotype, compartment), by = "sample_id")
}

compare_vs_wt <- function(df) {
  df %>%
    group_by(compartment) %>%
    group_modify(function(d, key) {
      bind_rows(lapply(setdiff(levels(droplevels(d$genotype)), "WT"), function(m) {
        x <- d$value[d$genotype == "WT"]
        y <- d$value[d$genotype == m]
        tibble(mutant = m, n_wt = length(x), n_mut = length(y),
               fold_change = median(y) / median(x),
               p = wilcox.test(y, x, exact = FALSE)$p.value)
      }))
    }) %>%
    ungroup() %>%
    mutate(p_adj = p.adjust(p, method = "BH"))
}

stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                               p < 0.05 ~ "*", TRUE ~ "ns")


# Load data --------------------------------------------------------------------
counts <- bind_rows(load_host(cfg_lotus), load_host(cfg_hordeum)) %>%
  mutate(host = factor(host, levels = c("Lotus", "Hordeum")))

# Remove Hordeum wild-type replicate 1 (rhizosphere and root) -------------------
exclude_ids <- counts %>%
  filter(host == "Hordeum", genotype == "WT", grepl(exclude_pattern, sample_id)) %>%
  distinct(sample_id) %>% pull(sample_id)
cat("Removed samples:", paste(exclude_ids, collapse = ", "), "\n")
stopifnot(length(exclude_ids) == 2)   # check: exactly rhizo_1 and endo_1
counts <- counts %>% filter(!sample_id %in% exclude_ids)


# Part 1: Share of non-SynCom reads --------------------------------------------
non_syncom <- counts %>%
  group_by(host, sample_id, genotype, compartment) %>%
  summarise(total_reads    = sum(count),
            non_syncom_pct = 100 * sum(count[!syncom]) / sum(count),
            .groups = "drop")

low_samples <- non_syncom$sample_id[non_syncom$total_reads < min_reads]
non_syncom  <- non_syncom %>% filter(!sample_id %in% low_samples)
counts      <- counts %>% filter(!sample_id %in% low_samples)
write_tsv(non_syncom, file.path(out_dir, "Non_SynCom_share_per_sample_2WT.tsv"))

# Number of samples per host, compartment and genotype after filtering
non_syncom %>% count(host, compartment, genotype) %>%
  pivot_wider(names_from = genotype, values_from = n) %>%
  as.data.frame() %>% print(row.names = FALSE)

# Overview per host and compartment
non_syncom %>%
  group_by(host, compartment) %>%
  summarise(pct_median = round(median(non_syncom_pct), 1),
            pct_min = round(min(non_syncom_pct), 1),
            pct_max = round(max(non_syncom_pct), 1), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

# Wild-type values per sample (Hordeum)
non_syncom %>% filter(host == "Hordeum", genotype == "WT") %>%
  mutate(non_syncom_pct = round(non_syncom_pct, 1)) %>%
  as.data.frame() %>% print(row.names = FALSE)

stats_share <- non_syncom %>%
  mutate(value = non_syncom_pct) %>%
  group_by(host) %>%
  group_modify(function(d, key) compare_vs_wt(d)) %>%
  ungroup()
write_tsv(stats_share, file.path(out_dir, "Non_SynCom_share_stats_2WT.tsv"))

stats_share %>%
  mutate(fold_change = round(fold_change, 2), p_adj = signif(p_adj, 2),
         sig = stars(p_adj)) %>%
  dplyr::select(host, compartment, mutant, n_wt, n_mut, fold_change, p_adj, sig) %>%
  as.data.frame() %>% print(row.names = FALSE)

ann <- non_syncom %>%
  group_by(host, compartment) %>%
  summarise(y = max(non_syncom_pct) * 1.1, .groups = "drop") %>%
  right_join(stats_share, by = c("host", "compartment")) %>%
  mutate(genotype = factor(mutant, levels = genotype_order),
         label    = ifelse(n_wt < 3, "", stars(p_adj)))   # not shown with < 3 WT samples

p_share <- ggplot(non_syncom, aes(genotype, non_syncom_pct, fill = genotype)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 1.2) +
  geom_text(data = ann, aes(genotype, y, label = label),
            inherit.aes = FALSE, size = 3.2) +
  facet_grid(compartment ~ host, scales = "free_y") +
  scale_fill_manual(values = colors) +
  labs(x = NULL, y = "Non-SynCom reads (%)") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))


# Part 2: Do wild-type and mutants contain the same non-SynCom features? -------
contam <- counts %>% filter(!syncom, count > 0)

reads_shared <- function(d, from, to) {
  asv_to <- unique(d$ASV[d$genotype == to])
  x <- d[d$genotype == from, ]
  round(100 * sum(x$count[x$ASV %in% asv_to]) / sum(x$count), 1)
}

shared <- contam %>%
  group_by(host, compartment) %>%
  group_modify(function(d, key) {
    bind_rows(lapply(setdiff(genotype_order, "WT"), function(m) {
      tibble(mutant = m,
             mut_reads_in_WT_ASVs_pct = reads_shared(d, m, "WT"),
             WT_reads_in_mut_ASVs_pct = reads_shared(d, "WT", m))
    }))
  }) %>%
  ungroup()
write_tsv(shared, file.path(out_dir, "Non_SynCom_shared_reads_2WT.tsv"))
shared %>% filter(host == "Hordeum") %>% as.data.frame() %>% print(row.names = FALSE)


# Part 3: Non-SynCom features in Hordeum ----------------------------------------

# 3a) Which features make up the non-SynCom reads? -----------------------------
rank_wt <- counts %>%
  filter(host == "Hordeum", !syncom, genotype == "WT") %>%
  group_by(compartment, ASV) %>%
  summarise(reads = sum(count), .groups = "drop") %>%
  group_by(compartment) %>%
  mutate(pct_of_nonSynCom = 100 * reads / sum(reads)) %>%
  arrange(compartment, desc(pct_of_nonSynCom)) %>%
  mutate(cum_pct = cumsum(pct_of_nonSynCom)) %>%
  ungroup()
write_tsv(rank_wt, file.path(out_dir, "Hordeum_nonSynCom_features_ranked_WT_2WT.tsv"))

# Features shown individually (note: may differ from the 3-WT version, because
# the ranking is based on the remaining wild-type samples)
show_ids <- unique(rank_wt$ASV[rank_wt$pct_of_nonSynCom >= min_share])
cat("Features shown individually:", paste(show_ids, collapse = ", "), "\n")

lab <- function(id) ifelse(id %in% names(feature_labels),
                           paste0(id, " (", feature_labels[id], ")"), id)

comp_df <- counts %>%
  filter(host == "Hordeum") %>%
  group_by(sample_id) %>%
  mutate(pct = 100 * count / sum(count)) %>%
  ungroup() %>%
  filter(!syncom) %>%
  mutate(feature = ifelse(ASV %in% show_ids, lab(ASV), "Other non-SynCom")) %>%
  group_by(sample_id, genotype, compartment, feature) %>%
  summarise(pct = sum(pct), .groups = "drop") %>%
  mutate(rep     = sub(".*_", "", sample_id),
         feature = factor(feature, levels = c(lab(show_ids), "Other non-SynCom")))
write_tsv(comp_df, file.path(out_dir, "Hordeum_nonSynCom_composition_per_sample_2WT.tsv"))

feat_cols <- c(setNames(c("#B2182B", "#EF8A62", "#67A9CF", "#1B7837", "#7FBF7B",
                          "#984EA3", "#C2A5CF", "#FDDBC7")[seq_along(show_ids)],
                        lab(show_ids)),
               "Other non-SynCom" = "grey75")

p_comp <- ggplot(comp_df, aes(rep, pct, fill = feature)) +
  geom_col(width = 0.8) +
  facet_grid(compartment ~ genotype, scales = "free", space = "free_x") +
  scale_fill_manual(values = feat_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Biological replicate", y = "Non-SynCom reads (% of all reads)") +
  theme_bw() +
  theme(strip.text.x = element_text(face = "italic"),
        legend.position = "bottom",
        legend.text = element_text(size = 6)) +
  guides(fill = guide_legend(ncol = 1))

# 3b) Share of the Enterobacterales strain per sample --------------------------
entero <- counts %>%
  filter(host == "Hordeum") %>%
  group_by(sample_id, genotype, compartment) %>%
  summarise(entero_pct     = 100 * sum(count[ASV %in% entero_ids]) / sum(count),
            non_syncom_pct = 100 * sum(count[!syncom]) / sum(count),
            .groups = "drop") %>%
  mutate(entero = entero_pct > entero_threshold)
write_tsv(entero, file.path(out_dir, "Hordeum_Enterobacterales_per_sample_2WT.tsv"))

entero %>%
  filter(genotype == "WT" | entero_pct > 0.1) %>%
  mutate(across(ends_with("_pct"), ~ round(.x, 1))) %>%
  arrange(compartment, genotype, sample_id) %>%
  as.data.frame() %>% print(row.names = FALSE)

# 3c) PCoA of SynCom members -------------------------------------------------
pcoa <- bind_rows(lapply(compartment_order, function(comp) {
  m <- counts %>%
    filter(host == "Hordeum", syncom, compartment == comp) %>%
    dplyr::select(sample_id, ASV, count) %>%
    pivot_wider(names_from = ASV, values_from = count, values_fill = 0)
  ra  <- as.matrix(m[, -1]) / rowSums(m[, -1])
  res <- cmdscale(vegdist(ra, method = "bray"), k = 2, eig = TRUE)
  var_expl <- res$eig / sum(res$eig[res$eig > 0])
  tibble(sample_id = m$sample_id, PCo1 = res$points[, 1], PCo2 = res$points[, 2],
         compartment = comp,
         var1 = round(100 * var_expl[1], 1), var2 = round(100 * var_expl[2], 1))
})) %>%
  left_join(entero %>% dplyr::select(sample_id, genotype, entero, entero_pct),
            by = "sample_id") %>%
  mutate(compartment = factor(compartment, levels = compartment_order))

pcoa %>% distinct(compartment, var1, var2) %>% print()

p_pcoa <- ggplot(pcoa, aes(PCo1, PCo2, colour = genotype, shape = entero)) +
  geom_point(size = 2) +
  facet_wrap(~ compartment, scales = "free") +
  scale_colour_manual(values = colors, labels = genotype_labels, name = "Genotype") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("FALSE" = "no", "TRUE" = "yes"),
                     name = "Enterobacterales\n(>5% of reads)") +
  theme_bw()


# Supplementary figure (same layout as Suppl. Fig. S10) ------------------------
small_text <- theme(text = element_text(size = 6),
                    axis.text = element_text(size = 6, colour = "black"),
                    strip.text = element_text(size = 6),
                    plot.title = element_text(size = 6, face = "bold"),
                    legend.text = element_text(size = 6),
                    legend.title = element_text(size = 6),
                    legend.key.size = unit(0.3, "cm"),
                    legend.margin = margin(0, 0, 0, 0))

p_share_si <- p_share +
  facet_wrap(~ host + compartment, scales = "free_y", nrow = 2, dir = "v",
             labeller = labeller(.multi_line = FALSE)) +
  scale_x_discrete(labels = genotype_labels) +
  small_text
p_share_si$layers[[3]]$aes_params$size <- 6 / .pt

p_pcoa_si <- p_pcoa + small_text +
  theme(legend.position = "right",
        legend.key.size = unit(0.25, "cm"))

p_comp_si <- p_comp + small_text +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 6, colour = "black"))

lgd_comp <- ggpubr::get_legend(
  p_comp + small_text +
    theme(legend.position = "right",
          legend.justification = "left",
          legend.key.size = unit(0.25, "cm"),
          legend.spacing.y = unit(0, "cm")) +
    guides(fill = guide_legend(ncol = 1)),
  position = "right"
)

row1 <- plot_grid(p_share_si, p_pcoa_si, ncol = 2, labels = c("A", "B"),
                  label_size = 8, rel_widths = c(1, 1.1),
                  align = "h", axis = "tb")
row2 <- plot_grid(p_comp_si, lgd_comp, ncol = 2, labels = c("C", ""),
                  label_size = 8, rel_widths = c(1.2, 1))
fig_si <- plot_grid(row1, row2, ncol = 1, rel_heights = c(1, 1))

ggsave(file.path(out_dir, "Suppl_Figure10_contaminants_2WT.pdf"), fig_si,
       width = 18, height = 15, units = "cm")
print(fig_si)
3