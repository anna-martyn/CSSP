# Lotus and Hordeum SynCom experiments - non-SynCom features (contaminants)

# Background info --------------------------------------------------------------
# In the SynCom experiments, ASVs were assigned to SynCom members using the 16S
# rRNA V5-V7 sequences of the inoculated isolates (VSEARCH, open-reference
# clustering at 99% identity). Features not matching any SynCom member (e.g.
# seed-borne or contaminating bacteria) were removed prior to downstream analysis.

# Here, we check for each host separately:
# 1) how many reads non-SynCom features account for in rhizosphere and root,
#    and whether this share differs between wild-type and CSSP mutants;
# 2) whether wild-type and mutants contain the same non-SynCom features;
# 3) for Hordeum, which non-SynCom features make up these reads, which samples
#    carry a non-inoculated Enterobacterales strain (best BLAST hit
#    Enterobacter; two features, likely different 16S rRNA operons of the same
#    strain), and whether this affects beta diversity and differential
#    abundance results of the SynCom members.

# In Lotus, spike-in DNA was added during library preparation; spike-in reads
# are removed before calculating the share of non-SynCom reads. No spike-in was
# used for Hordeum.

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

# Input files per host ---------------------------------------------------------
# SynCom members are identified by their feature ID, as in all other SynCom
# analyses (matched features are named after the isolate: "Lj..." in Lotus, and
# contain "_" in Hordeum; unmatched features have hash IDs).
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

# Differential abundance results of the Hordeum SynCom experiment (MaAsLin2 and
# structural zeros; output of 0_SC_analysis_Hordeum.R, one file per compartment)
da_files <- c(
  Rhizosphere = "../../2_Hordeum/7_DA_maaslin2/3_tables/DA_SynCom_Hordeum_rhizo.csv",
  Root        = "../../2_Hordeum/7_DA_maaslin2/3_tables/DA_SynCom_Hordeum_root.csv")

# Non-inoculated Enterobacterales strain (two features, likely different 16S
# rRNA operons of the same strain) and the share of reads above which a sample
# is considered to carry it
entero_ids <- c("931ceae7b121c3a084311d252fdda9a5",
                "43345457cb99c4e2f14704a90367f918")
entero_threshold <- 5

# Labels for non-SynCom features shown individually in the composition plot
# (all other features shown individually are labelled with their short ID)
feature_labels <- c(
  "931ceae7b121c3a084311d252fdda9a5" = "Enterobacterales (ASV 1)",
  "43345457cb99c4e2f14704a90367f918" = "Enterobacterales (ASV 2)",
  "fe9bac93c378d88d9c0c7b6898f0116c" = "fe9bac93 (97% to P4_C7)")

# Non-SynCom features with at least this share (%) of all non-SynCom reads in
# wild-type plants (either compartment) are shown individually
min_share <- 5

# Pseudocount added to mean relative abundances before calculating log2 fold
# changes, and the value at which log2 fold changes are capped for plotting
# (isolates absent from one group, i.e. structural zeros, otherwise reach
# values of about +/-15).
pseudo  <- 1e-5
lfc_cap <- 8

out_dir <- "Results"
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

# Load ASV table and metadata of one host ---------------------------------------
# Returns the counts in long format (rhizosphere and root only, spike-in removed)
# with a column indicating whether a feature is a SynCom member.
load_host <- function(cfg) {
  feat <- read_tsv(cfg$feature_file, skip = 1, show_col_types = FALSE)
  colnames(feat)[1] <- "ASV"
  feat <- feat %>% filter(!ASV %in% cfg$spike_ids)
  
  # Check that the ID-based definition of SynCom members agrees with the
  # taxonomy file (both lists should be empty)
  tax_ids  <- read_tsv(cfg$taxonomy_file, show_col_types = FALSE)[[1]]
  matched  <- feat$ASV[grepl(cfg$syncom_pattern, feat$ASV)]
  in_table <- feat$ASV[rowSums(feat[, -1]) > 0]
  cat(cfg$host, "- matched features missing from taxonomy file:",
      paste(setdiff(matched, tax_ids), collapse = ", "), "\n")
  cat(cfg$host, "- taxonomy-file features in table but not matched by ID:",
      paste(setdiff(intersect(tax_ids, in_table), matched), collapse = ", "), "\n")
  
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

# Mutant vs. wild-type comparison ----------------------------------------------
# Wilcoxon rank-sum test of each mutant vs. wild-type, separately for each
# compartment. P-values are adjusted for multiple testing using Benjamini-Hochberg.
# We use: fold change = median of mutant / median of WT.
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

# Significance labels from adjusted p-values
stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                               p < 0.05 ~ "*", TRUE ~ "ns")


# Load data --------------------------------------------------------------------
counts <- bind_rows(load_host(cfg_lotus), load_host(cfg_hordeum)) %>%
  mutate(host = factor(host, levels = c("Lotus", "Hordeum")))


# Part 1: Share of non-SynCom reads --------------------------------------------

# Percentage of reads per sample that belong to non-SynCom features
non_syncom <- counts %>%
  group_by(host, sample_id, genotype, compartment) %>%
  summarise(total_reads    = sum(count),
            non_syncom_pct = 100 * sum(count[!syncom]) / sum(count),
            .groups = "drop")

# Inspect samples with low read numbers, then exclude them
non_syncom %>% filter(total_reads < min_reads) %>%
  as.data.frame() %>% print(row.names = FALSE)
low_samples <- non_syncom$sample_id[non_syncom$total_reads < min_reads]
non_syncom  <- non_syncom %>% filter(!sample_id %in% low_samples)
counts      <- counts %>% filter(!sample_id %in% low_samples)
write_tsv(non_syncom, file.path(out_dir, "Non_SynCom_share_per_sample.tsv"))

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

# Mutant vs. wild-type, separately for each host (BH correction within each host)
stats_share <- non_syncom %>%
  mutate(value = non_syncom_pct) %>%
  group_by(host) %>%
  group_modify(function(d, key) compare_vs_wt(d)) %>%
  ungroup()
write_tsv(stats_share, file.path(out_dir, "Non_SynCom_share_stats.tsv"))

stats_share %>%
  mutate(fold_change = round(fold_change, 2), p_adj = signif(p_adj, 2),
         sig = stars(p_adj)) %>%
  dplyr::select(host, compartment, mutant, n_wt, n_mut, fold_change, p_adj, sig) %>%
  as.data.frame() %>% print(row.names = FALSE)

# Plot share of non-SynCom reads per host and compartment
ann <- non_syncom %>%
  group_by(host, compartment) %>%
  summarise(y = max(non_syncom_pct) * 1.1, .groups = "drop") %>%
  right_join(stats_share, by = c("host", "compartment")) %>%
  mutate(genotype = factor(mutant, levels = genotype_order), label = stars(p_adj))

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
ggsave(file.path(out_dir, "Non_SynCom_share.pdf"), p_share, width = 5, height = 4.5)
print(p_share)


# Part 2: Do wild-type and mutants contain the same non-SynCom features? -------

# Non-SynCom reads only
contam <- counts %>% filter(!syncom, count > 0)

# For each host, compartment and mutant, we calculate:
#   - the share of non-SynCom reads in the mutant that belong to features also
#     detected in wild-type (in at least one sample), and
#   - the share of non-SynCom reads in wild-type that belong to features also
#     detected in the mutant.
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
write_tsv(shared, file.path(out_dir, "Non_SynCom_shared_reads.tsv"))
shared %>% as.data.frame() %>% print(row.names = FALSE)


# Part 3: Non-SynCom features in Hordeum ----------------------------------------

# 3a) Which features make up the non-SynCom reads? -----------------------------
# Non-SynCom features ranked by their share of all non-SynCom reads in
# wild-type plants (pooled per compartment)
rank_wt <- counts %>%
  filter(host == "Hordeum", !syncom, genotype == "WT") %>%
  group_by(compartment, ASV) %>%
  summarise(reads = sum(count), .groups = "drop") %>%
  group_by(compartment) %>%
  mutate(pct_of_nonSynCom = 100 * reads / sum(reads)) %>%
  arrange(compartment, desc(pct_of_nonSynCom)) %>%
  mutate(cum_pct = cumsum(pct_of_nonSynCom)) %>%
  ungroup()
write_tsv(rank_wt, file.path(out_dir, "Hordeum_nonSynCom_features_ranked_WT.tsv"))

# Mean share (% of all reads) of the top features in each genotype, to see
# whether they are specific to wild-type or occur in all genotypes
top_ids <- rank_wt %>% group_by(compartment) %>% slice_head(n = 10) %>% pull(ASV) %>% unique()
counts %>%
  filter(host == "Hordeum") %>%
  group_by(sample_id) %>%
  mutate(pct = 100 * count / sum(count)) %>%
  ungroup() %>%
  filter(ASV %in% top_ids) %>%
  group_by(compartment, ASV, genotype) %>%
  summarise(mean_pct = round(mean(pct), 2), .groups = "drop") %>%
  pivot_wider(names_from = genotype, values_from = mean_pct) %>%
  left_join(rank_wt %>% dplyr::select(compartment, ASV, pct_of_nonSynCom_WT = pct_of_nonSynCom),
            by = c("compartment", "ASV")) %>%
  arrange(compartment, desc(pct_of_nonSynCom_WT)) %>%
  mutate(ASV = substr(ASV, 1, 8), pct_of_nonSynCom_WT = round(pct_of_nonSynCom_WT, 1)) %>%
  as.data.frame() %>% print(row.names = FALSE)

# Composition of non-SynCom reads per sample: features with >= min_share % of
# wild-type non-SynCom reads (either compartment) are shown individually
show_ids <- unique(rank_wt$ASV[rank_wt$pct_of_nonSynCom >= min_share])
# Legend labels: full feature ID, followed by a short description if available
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
print(p_comp)

# Save stacked barplot and the underlying data
ggsave(file.path(out_dir, "Hordeum_nonSynCom_composition_stackedbp.pdf"), p_comp,
       width = 18, height = 12, units = "cm")
write_tsv(comp_df, file.path(out_dir, "Hordeum_nonSynCom_composition_per_sample.tsv"))

# 3b) Share of the Enterobacterales strain per sample --------------------------
entero <- counts %>%
  filter(host == "Hordeum") %>%
  group_by(sample_id, genotype, compartment) %>%
  summarise(entero_pct     = 100 * sum(count[ASV %in% entero_ids]) / sum(count),
            non_syncom_pct = 100 * sum(count[!syncom]) / sum(count),
            .groups = "drop") %>%
  mutate(entero = entero_pct > entero_threshold)
write_tsv(entero, file.path(out_dir, "Hordeum_Enterobacterales_per_sample.tsv"))

entero %>%
  filter(genotype == "WT" | entero_pct > 0.1) %>%
  mutate(across(ends_with("_pct"), ~ round(.x, 1))) %>%
  arrange(compartment, genotype, sample_id) %>%
  as.data.frame() %>% print(row.names = FALSE)

# Wild-type samples with and without the strain
wt_all   <- entero$sample_id[entero$genotype == "WT"]
wt_clean <- entero$sample_id[entero$genotype == "WT" & !entero$entero]

# 3c) PCoA of SynCom members with Enterobacterales-carrying samples marked -----
# As in Fig. 6C: relative abundance of SynCom features only, Bray-Curtis, PCoA
# per compartment.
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

# Position of wild-type samples and variance explained (for the caption)
pcoa %>% filter(genotype == "WT") %>%
  mutate(across(c(PCo1, PCo2, entero_pct), ~ round(.x, 2))) %>%
  arrange(compartment, PCo1) %>%
  as.data.frame() %>% print(row.names = FALSE)
pcoa %>% distinct(compartment, var1, var2) %>% print()

p_pcoa <- ggplot(pcoa, aes(PCo1, PCo2, colour = genotype, shape = entero)) +
  geom_point(size = 2) +
  facet_wrap(~ compartment, scales = "free") +
  scale_colour_manual(values = colors, labels = genotype_labels, name = "Genotype") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("FALSE" = "no", "TRUE" = "yes"),
                     name = "Enterobacterales\n(>5% of reads)") +
  theme_bw()
print(p_pcoa)

# 3d) Differential abundance compared with wild-type without the strain -------
# For each isolate with significant differential abundance (DA) in a mutant, we
# compare the log2 fold change (mutant vs. wild-type, based on mean relative
# abundances) calculated against all wild-type plants with that calculated
# against wild-type plants without the strain only. Isolates close to the
# diagonal are unaffected by its presence. This is a descriptive check, not a
# statistical test.
ra_hv <- counts %>%
  filter(host == "Hordeum", syncom) %>%
  group_by(sample_id) %>%
  mutate(ra = count / sum(count)) %>%
  ungroup()

# Mean relative abundance of an isolate in a set of samples of one compartment
mean_ra <- function(asv, comp, samples) {
  mean(ra_hv$ra[ra_hv$ASV == asv & ra_hv$compartment == comp &
                  ra_hv$sample_id %in% samples])
}

da_check <- bind_rows(lapply(compartment_order, function(comp) {
  da <- read.csv(da_files[[comp]], check.names = FALSE)
  bind_rows(lapply(setdiff(genotype_order, "WT"), function(m) {
    da %>%
      dplyr::select(ASV = ASVid, Genus,
                    DA = all_of(paste0("DA_", m)), Lfc = all_of(paste0("Lfc_", m))) %>%
      mutate(DA = as.numeric(DA), Lfc = as.numeric(Lfc)) %>%
      filter(!is.na(DA), DA != 0) %>%
      mutate(compartment = comp, mutant = m,
             structural_zero = is.infinite(Lfc))
  }))
})) %>%
  rowwise() %>%
  mutate(
    mut_samples = list(entero$sample_id[entero$genotype == mutant]),
    ra_mut      = mean_ra(ASV, compartment, mut_samples),
    ra_wt_all   = mean_ra(ASV, compartment, wt_all),
    ra_wt_clean = mean_ra(ASV, compartment, wt_clean),
    lfc_all     = log2((ra_mut + pseudo) / (ra_wt_all + pseudo)),
    lfc_clean   = log2((ra_mut + pseudo) / (ra_wt_clean + pseudo))) %>%
  ungroup() %>%
  dplyr::select(-mut_samples) %>%
  mutate(same_sign = sign(lfc_clean) == sign(DA))
write_tsv(da_check, file.path(out_dir, "Hordeum_DA_check_WT_without_Enterobacterales.tsv"))

# Summary per compartment: number of DA isolate-mutant combinations, number with
# the same direction compared with wild-type without the strain, and Spearman
# correlation of the two log2 fold changes
da_summary <- da_check %>%
  group_by(compartment) %>%
  summarise(n_DA        = n(),
            n_same_sign = sum(same_sign),
            rho         = round(cor(lfc_all, lfc_clean, method = "spearman"), 2),
            .groups = "drop")
write_tsv(da_summary, file.path(out_dir, "Hordeum_DA_check_summary.tsv"))
print(da_summary)

# Isolates whose direction differs
da_check %>% filter(!same_sign) %>%
  dplyr::select(compartment, mutant, ASV, Genus, DA, lfc_all, lfc_clean) %>%
  mutate(across(c(lfc_all, lfc_clean), ~ round(.x, 2))) %>%
  as.data.frame() %>% print(row.names = FALSE)

# Plot (values capped at +/- lfc_cap for display)
cap <- function(x) pmax(pmin(x, lfc_cap), -lfc_cap)

p_da <- da_check %>%
  mutate(mutant      = factor(mutant, levels = setdiff(genotype_order, "WT")),
         compartment = factor(compartment, levels = compartment_order),
         DA          = factor(DA, levels = c(-1, 1)),
         lfc_all     = cap(lfc_all),
         lfc_clean   = cap(lfc_clean)) %>%
  ggplot(aes(lfc_all, lfc_clean, colour = DA, shape = mutant)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.5, alpha = 0.8) +
  facet_wrap(~ compartment) +
  scale_colour_manual(values = c("-1" = "darkblue", "1" = "red"),
                      labels = c("-1" = "Depleted", "1" = "Enriched"),
                      name = "Differential\nabundance") +
  scale_shape_manual(values = c(symrk = 16, ccamk = 17, nsp1 = 15, nsp2 = 18),
                     labels = genotype_labels[-1], name = "Mutant") +
  coord_equal(xlim = c(-lfc_cap, lfc_cap), ylim = c(-lfc_cap, lfc_cap)) +
  labs(x = expression(log[2]~"FC mutant vs. all WT"),
       y = expression(log[2]~"FC mutant vs. WT without Enterobacterales")) +
  theme_bw()
print(p_da)


# Supplementary figure ---------------------------------------------------------
small_text <- theme(text = element_text(size = 6),
                    axis.text = element_text(size = 6, colour = "black"),
                    strip.text = element_text(size = 6),
                    plot.title = element_text(size = 6, face = "bold"),
                    legend.text = element_text(size = 6),
                    legend.title = element_text(size = 6),
                    legend.key.size = unit(0.3, "cm"),
                    legend.margin = margin(0, 0, 0, 0))

# (A) Non-SynCom share: one strip per panel ("Lotus, Rhizosphere"), free y-axes
p_share_si <- p_share +
  facet_wrap(~ host + compartment, scales = "free_y", nrow = 2, dir = "v",
             labeller = labeller(.multi_line = FALSE)) +
  scale_x_discrete(labels = genotype_labels) +
  small_text
p_share_si$layers[[3]]$aes_params$size <- 6 / .pt

# (B) PCoA
p_pcoa_si <- p_pcoa + small_text +
  theme(legend.position = "right",
        legend.key.size = unit(0.25, "cm"))

# (C) Composition of non-SynCom reads in Hordeum, without legend
p_comp_si <- p_comp + small_text +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 6, colour = "black"))

# Legend of (C), one column, placed to the right of C
lgd_comp <- ggpubr::get_legend(
  p_comp + small_text +
    theme(legend.position = "right",
          legend.justification = "left",
          legend.key.size = unit(0.25, "cm"),
          legend.spacing.y = unit(0, "cm")) +
    guides(fill = guide_legend(ncol = 1)),
  position = "right"
)

# Row 1: A + B
row1 <- plot_grid(p_share_si, p_pcoa_si, ncol = 2, labels = c("A", "B"),
                  label_size = 8, rel_widths = c(1, 1.1),
                  align = "h", axis = "tb")

# Row 2: C + its legend
row2 <- plot_grid(p_comp_si, lgd_comp, ncol = 2, labels = c("C", ""),
                  label_size = 8, rel_widths = c(1.2, 1))

fig_si <- plot_grid(row1, row2, ncol = 1, rel_heights = c(1, 1))

ggsave(file.path(out_dir, "Suppl_Figure10_contaminants.pdf"), fig_si,
       width = 18, height = 15, units = "cm")
