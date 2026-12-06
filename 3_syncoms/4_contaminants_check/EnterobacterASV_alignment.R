# Hordeum SynCom experiment - is the "Enterobacter" ASV a variant of a SynCom member?

# Background info --------------------------------------------------------------
# A non-SynCom ASV (931ceae7b121c3a084311d252fdda9a5), assigned to Enterobacter
# by BLAST, accounts for 8-47% of reads in four Hordeum wild-type samples. ASVs
# were matched to SynCom members with VSEARCH at 99% identity, so an ASV that
# differs from a SynCom isolate by more than ~1% would be classified as
# non-SynCom, even if it originates from that isolate (e.g. an rRNA operon
# variant or a sequencing/PCR variant).
# Here, we align the ASV to the 16S V5-V7 sequences of all SynCom isolates and
# report the closest matches. As in the spike-in check, we use pairwise
# alignments (Biostrings).

# Setup ------------------------------------------------------------------------
options(warn = -1)
rm(list = ls())
setwd(dirname(rstudioapi::getSourceEditorContext()$path))

library(Biostrings)

# Input files (adjust names) ---------------------------------------------------
asv_fasta    <- "Enterobacter_cont.fasta"
syncom_fasta <- "../2_Hordeum/0_preprocessing/CerealSynCom_v5v7_noDuplicates.fasta"
entero_id    <- "931ceae7b121c3a084311d252fdda9a5"

out_dir <- "Results_alignment"
dir.create(out_dir, showWarnings = FALSE)

# Load sequences ---------------------------------------------------------------
asv <- readDNAStringSet(asv_fasta)
names(asv) <- sub(" .*", "", names(asv))
if (entero_id %in% names(asv)) asv <- asv[entero_id]
asv <- asv[[1]]

syncom <- readDNAStringSet(syncom_fasta)
names(syncom) <- sub(" .*", "", names(syncom))

cat("ASV length:", length(asv), "\n")
cat("Number of SynCom sequences:", length(syncom), "\n")
print(summary(width(syncom)))

# Alignment settings -----------------------------------------------------------
# The ASV is aligned over its full length ("global"), and the reference only
# over the matching part ("local"), so that SynCom sequences that are longer
# than the ASV (e.g. full V5-V7 regions extracted from genomes) are not
# penalised for their overhanging ends.
sub_mat <- nucleotideSubstitutionMatrix(match = 1, mismatch = -1, baseOnly = FALSE)

align_one <- function(query, ref) {
  pairwiseAlignment(pattern = query, subject = ref, type = "global-local",
                    substitutionMatrix = sub_mat,
                    gapOpening = 5, gapExtension = 2)
}

# Align against all SynCom sequences -------------------------------------------
# Both orientations are tested, in case the reference sequences are stored in
# reverse complement; the better-scoring orientation is kept.
res <- lapply(seq_along(syncom), function(i) {
  ref   <- syncom[[i]]
  a_fwd <- align_one(asv, ref)
  a_rev <- align_one(reverseComplement(asv), ref)
  is_rev <- score(a_rev) > score(a_fwd)
  a      <- if (is_rev) a_rev else a_fwd
  
  n_match   <- nmatch(a)
  n_mismatch <- nmismatch(a)
  ind        <- indel(a)                             # gap positions (both strings)
  n_indel    <- sum(unlist(width(insertion(ind)))) + sum(unlist(width(deletion(ind))))
  aln_len    <- nchar(a)
  
  data.frame(
    SynCom_ID        = names(syncom)[i],
    orientation      = if (is_rev) "reverse" else "forward",
    ref_length       = length(ref),
    aligned_length   = aln_len,
    matches          = n_match,
    mismatches       = n_mismatch,
    gap_positions    = n_indel,
    # identity over the alignment (as reported by VSEARCH, which excludes
    # terminal gaps) and over the full ASV length
    pct_identity_aln = round(100 * n_match / aln_len, 2),
    pct_identity_asv = round(100 * n_match / length(asv), 2),
    score            = score(a)
  )
})
res <- do.call(rbind, res)
res <- res[order(-res$pct_identity_aln, res$mismatches), ]
rownames(res) <- NULL

write.csv(res, file.path(out_dir, "Enterobacter_ASV_vs_SynCom_identity.csv"),
          row.names = FALSE)

# Inspect closest matches ------------------------------------------------------
print(head(res, 15))

# Number of SynCom isolates within typical thresholds
cat("\nSynCom sequences with >= 99% identity:", sum(res$pct_identity_aln >= 99), "\n")
cat("SynCom sequences with >= 97% identity:", sum(res$pct_identity_aln >= 97), "\n")

# Write the alignments of the three closest matches to a text file, to see
# where the differences are located (e.g. single positions vs. whole regions)
top_ids <- head(res$SynCom_ID, 3)
sink(file.path(out_dir, "Enterobacter_ASV_top_alignments.txt"))
for (id in top_ids) {
  ref   <- syncom[[id]]
  a_fwd <- align_one(asv, ref)
  a_rev <- align_one(reverseComplement(asv), ref)
  a     <- if (score(a_rev) > score(a_fwd)) a_rev else a_fwd
  cat("\n=====", id, "=====\n")
  writePairwiseAlignments(a, block.width = 80)
}
sink()

# Optional: all non-SynCom ASVs -------------------------------------------------
# To see whether other non-SynCom ASVs are close variants of SynCom members as
# well, the same comparison can be run for every non-SynCom ASV. This requires
# the representative sequences of all ASVs (e.g. the QIIME2 rep-seqs fasta).
run_all_nonsyncom <- TRUE

if (run_all_nonsyncom) {
  repseqs <- readDNAStringSet("../2_Hordeum/1_data/HordeumSC_new-ref-seqs-or-99.fasta")      # adjust name
  names(repseqs) <- sub(" .*", "", names(repseqs))
  non_syncom <- repseqs[!grepl("_", names(repseqs))]           # hash IDs only
  
  best_hit <- do.call(rbind, lapply(names(non_syncom), function(id) {
    q <- non_syncom[[id]]
    ident <- sapply(seq_along(syncom), function(i) {
      a <- align_one(q, syncom[[i]])
      100 * nmatch(a) / nchar(a)
    })
    data.frame(ASV = id, best_SynCom_ID = names(syncom)[which.max(ident)],
               best_pct_identity = round(max(ident), 2))
  }))
  best_hit <- best_hit[order(-best_hit$best_pct_identity), ]
  write.csv(best_hit, file.path(out_dir, "NonSynCom_ASVs_best_SynCom_hit.csv"),
            row.names = FALSE)
  print(head(best_hit, 20))
}
