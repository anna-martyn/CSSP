# Setup ------------------------------------------------------------------------
# Cleaning up
options(warn = -1)
rm(list = ls())

# Loading packages
pkg <- c(
  "ggplot2",
  "tibble",
  "Maaslin2",
  "ggh4x",
  "dplyr",
  "tidyr",
  "patchwork",
  "ggnewscale",
  "scales"
)
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Loading file with structural zero function
source("Structural_zeros.R")

# Loading data
design <- read.table(
  "../1_data/LotusSC_metadata.txt",
  header = TRUE,
  sep = "\t"
)
asv_table <- read.table(
  "../1_data/LotusSC_ASVtable.tsv",
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  comment.char = "",
  skip = 1
)
taxonomy <- read.table(
  "../1_data/LjSC_taxonomy.txt",
  sep = "\t",
  header = TRUE,
  fill = TRUE
)

# Keep only ASVs matched to SynCom
asv_table_matched <- asv_table[grepl("Lj", rownames(asv_table)), ]

# Library sizes (needed for Structural_zeros3)
design$library_size <- colSums(asv_table_matched[, design$SampleID])

# Splitting data by compartment
samples_rhizo <- design$SampleID[design$Compartment == "Rhizosphere"]
samples_root  <- design$SampleID[design$Compartment == "Root"]

asv_table_rhizo <- asv_table_matched[, samples_rhizo, drop = FALSE]
asv_table_root <- asv_table_matched[, samples_root, drop = FALSE]

design_rhizo <- design %>%
  filter(SampleID %in% samples_rhizo) %>%
  column_to_rownames("SampleID")

design_root <- design %>%
  filter(SampleID %in% samples_root) %>%
  column_to_rownames("SampleID")

# Genotype factor levels
design_rhizo$Genotype <- factor(
  design_rhizo$Genotype, levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
)
design_root$Genotype  <- factor(
  design_root$Genotype, levels = c("WT", "symrk", "ccamk", "nsp1", "nsp2")
)

# Initialising results table
results_rhizo <- data.frame(matrix(
  NA,
  nrow = nrow(asv_table_matched),
  ncol = 8
))
rownames(results_rhizo) <- rownames(asv_table_matched)
colnames(results_rhizo) <- c(
  paste("Lfc", c("symrk", "ccamk", "nsp1", "nsp2"), sep = "_"),
  paste("DA", c("symrk", "ccamk", "nsp1", "nsp2"), sep = "_")
)
results_root <- results_rhizo

# Structural zero analysis -----------------------------------------------------
da_sz_rhizo <- Structural_zeros3(
  asv_table_rhizo,
  design_rhizo,
  group = "Genotype",
  ref = "WT",
  min_reads = 20,
  min_present_reps = 2
)

da_sz_root <- Structural_zeros3(
  asv_table_root,
  design_root,
  group = "Genotype",
  ref = "WT",
  min_reads = 20,
  min_present_reps = 2
)

# Differential abundance analysis ----------------------------------------------
# Rhizosphere
da_maa_rhizo <- Maaslin2(
  input_data = asv_table_rhizo,
  input_metadata = design_rhizo,
  output = "Maaslin2_rhizo",
  fixed_effects = "Genotype",
  min_prevalence = 0.1,
  plot_heatmap = F,
  plot_scatter = F
)
res <- da_maa_rhizo$results

for(g in c("symrk", "ccamk", "nsp1", "nsp2")){
  res_g <- res[res$value == g, ]
  cols <- paste(c("Lfc", "DA"), g, sep = "_")
  rows <- res_g$feature
  results_rhizo[rows, cols[1]] <- res_g$coef
  results_rhizo[rows, cols[2]] <- (res_g$qval < 0.05) * sign(res_g$coef)
}

# Updating results with structural zeros
all_da_rhizo <- Reduce("union", da_sz_rhizo$struc_zero_DA)
struc_zero_wt <- da_sz_rhizo$struc_zero_table[all_da_rhizo, 1]
struc_zero_mutants <- da_sz_rhizo$struc_zero_table[all_da_rhizo, -1]
da_sz_sign_rhizo <- struc_zero_wt - struc_zero_mutants

for(g in c("symrk", "ccamk", "nsp1", "nsp2")){
  idx <- da_sz_rhizo$struc_zero_DA[[g]]
  results_rhizo[idx, paste0("DA_", g)] <- da_sz_sign_rhizo[idx, g]
  results_rhizo[idx, paste0("Lfc_", g)] <- da_sz_sign_rhizo[idx, g] * Inf
}

# Root
da_maa_root <- Maaslin2(
  input_data = asv_table_root,
  input_metadata = design_root,
  output = "Maaslin2_root",
  fixed_effects = "Genotype",
  min_prevalence = 0.1,
  plot_heatmap = FALSE,
  plot_scatter = FALSE
)

res <- da_maa_root$results
res %>%
  group_by(feature) %>%
  summarise(DA = any(qval < 0.05)) %>%
  print(n = Inf)

for(g in c("symrk", "ccamk", "nsp1", "nsp2")){
  res_g <- res[res$value == g,]
  cols <- paste(c("Lfc", "DA"), g, sep = "_")
  rows <- res_g$feature
  results_root[rows, cols[1]] <- res_g$coef
  results_root[rows, cols[2]] <- (res_g$qval < 0.05) * sign(res_g$coef)
}

# Updating results with structural zeros
all_da_root <- Reduce("union", da_sz_root$struc_zero_DA)
struc_zero_wt <- da_sz_root$struc_zero_table[all_da_root, 1]
struc_zero_mutants <- da_sz_root$struc_zero_table[all_da_root, -1]
da_sz_sign_root <- struc_zero_wt - struc_zero_mutants

for(g in c("symrk", "ccamk", "nsp1", "nsp2")){
  idx <- da_sz_root$struc_zero_DA[[g]]
  results_root[idx, paste0("DA_", g)] <- da_sz_sign_root[idx, g]
  results_root[idx, paste0("Lfc_", g)] <- da_sz_sign_root[idx, g] * Inf
}

# Merging results with taxonomy and relative abundance info
RA_rhizo <- t(t(asv_table_rhizo)/colSums(asv_table_rhizo))
RA_root  <- t(t(asv_table_root)/colSums(asv_table_root))

# Rhizosphere
results_rhizo <- merge(
  results_rhizo,
  taxonomy,
  by.x = 0,
  by.y = "ASVid"
)
colnames(results_rhizo)[1] <- "ASVid"

results_rhizo <- merge(
  x = results_rhizo,
  y = RA_rhizo,
  by.x = "ASVid",
  by.y = 0
)

# Root
results_root <- merge(
  x = results_root,
  y = taxonomy,
  by.x = 0,
  by.y = "ASVid"
)
colnames(results_root)[1] <- "ASVid"

results_root <- merge(
  x = results_root,
  y = RA_root,
  by.x = "ASVid",
  by.y = 0
)

# ASVs to keep in visualisation
rhizo_any <- apply(results_rhizo[,6:9] != 0, 1, any)
root_any <- apply(results_root[,6:9] != 0, 1, any)
rhizo_any[is.na(rhizo_any)] <- FALSE
root_any[is.na(root_any)] <- FALSE
isolate_keep <- results_rhizo$ASVid[rhizo_any|root_any]

# Saving results
write.csv(x = results_rhizo, file = "3_tables/DA_SynCom_Lotus_rhizo.csv")
write.csv(x = results_root, file = "3_tables/DA_SynCom_Lotus_root.csv")

# Plot highlighting DA ASVs ----------------------------------------------------

# Mean RA for WT in Rhizosphere and Root
asv_table_RA <- sweep(asv_table_matched, 2, colSums(asv_table_matched), "/")
asv_RA_long <- as.data.frame(asv_table_RA) %>%
  rownames_to_column("ASVid") %>%
  pivot_longer(cols = -ASVid, names_to = "SampleID", values_to = "RA") %>%
  left_join(design %>% select(SampleID, Compartment, Genotype), by = "SampleID")

# Keep only WT samples
asv_RA_wt <- asv_RA_long %>%
  filter(Genotype=="WT") %>%
  group_by(ASVid, Compartment) %>%
  summarise(mean_RA = mean(RA, na.rm=TRUE), .groups="drop")

# Adding taxonomy
asv_RA_wt <- asv_RA_wt %>%
  left_join(taxonomy %>% select(ASVid, order), by="ASVid") %>%
  mutate(order = ifelse(is.na(order), "Unknown", order))

# Ordering ASVs by taxonomic order
asv_order_levels <- asv_RA_wt %>%
  distinct(ASVid, order) %>%
  arrange(order) %>%
  pull(ASVid)

asv_RA_wt$ASVid <- factor(asv_RA_wt$ASVid, levels = asv_order_levels)

# Compartment factor levels
asv_RA_wt$Compartment <- factor(
  asv_RA_wt$Compartment,
  levels = c("Rhizosphere", "Root", "Nodules")
)

asv_RA_wt <- asv_RA_wt %>% filter(ASVid %in% isolate_keep)

asv_RA_wt$column <- "WT"
asv_RA_wt$panel <- asv_RA_wt$Compartment
asv_RA_wt$Host <- "Lotus"

asv_RA_wt <- asv_RA_wt %>% filter(Compartment != "Nodules")

write.csv(asv_RA_wt, "3_tables/asv_RA_wt_Lj.csv")

## Taxonomic color bar ---------------------------------------------------------
colors <- read.table(
  "../../../0_files/Bacterial_order_colors.csv",
  header = TRUE,
  sep = ",",
  comment.char = ""
)

tax_bar <- asv_RA_wt %>%
  distinct(ASVid, order) %>% 
  filter(ASVid %in% isolate_keep)

tax_bar$column <- "Order"
tax_bar$panel <- "Order"
tax_bar$Host <- "Lotus"

write.csv(tax_bar, "3_tables/tax_bar_Lj.csv")

## Bubble plot preparation -----------------------------------------------------
# Long form with selected columns
da_rhizo <- results_rhizo %>%
  select(ASVid, DA_symrk, DA_ccamk, DA_nsp1, DA_nsp2) %>%
  pivot_longer(cols = -ASVid, names_to = "Genotype", values_to = "DA") %>%
  mutate(
    Compartment = "Rhizosphere",
    Genotype = recode(
      Genotype,
      DA_symrk = "symrk",
      DA_ccamk = "ccamk",
      DA_nsp1 = "nsp1",
      DA_nsp2 = "nsp2"
    )
  )

da_root <- results_root %>%
  select(ASVid, DA_symrk, DA_ccamk, DA_nsp1, DA_nsp2) %>%
  pivot_longer(cols = -ASVid, names_to = "Genotype", values_to = "DA") %>%
  mutate(
    Compartment = "Root",
    Genotype = recode(
      Genotype,
      DA_symrk = "symrk",
      DA_ccamk = "ccamk",
      DA_nsp1 = "nsp1",
      DA_nsp2 = "nsp2"
    )
  )

# Combining rhizosphere and root tables
da_all <- bind_rows(da_rhizo, da_root)

# Setting factor levels
da_all$ASVid <- factor(da_all$ASVid, levels = asv_order_levels)
da_all$Genotype <- factor(
  da_all$Genotype,
  levels = c("symrk", "ccamk", "nsp1", "nsp2")
)
da_all$Genotype <- factor(
  da_all$Genotype,
  levels = rev(c("symrk", "ccamk", "nsp1", "nsp2"))
)

# Replacing NA with 0 to get blank entries in bubble plot
da_all <- da_all %>% 
  replace_na(list(DA = 0))

da_all$DA <- factor(da_all$DA, levels = c(-1, 0, 1))
da_colors <- c("-1" = "darkblue", "0" = "white", "1" = "red")

# Keep only ASVs that are DA in at least on mutant for display
da_all <- da_all %>% filter(ASVid %in% isolate_keep)

da_all$column <- da_all$Genotype
da_all$panel <- da_all$Compartment
da_all$Host <- "Lotus"

write.csv(da_all, "3_tables/da_all_Lj.csv")

