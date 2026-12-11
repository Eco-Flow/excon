#!/usr/bin/Rscript

# CAFE input preparation WITH differential filtering.
# Used on retry when the un-filtered base run fails on a large size differential.
# Mirrors cafe_prep.R (subsetting, dated-tree handling, reasoned report) and adds
# a max-minus-min differential filter. The families it leaves out for their size go
# to the large-family track, whose count table CAFE_LARGE_FAMILY_COUNTS builds from
# hog_filtering_report.tsv (bin/cafe_large_families.R).
#
# Positional args (supplied by cafe_prep.nf):
#   args[1] = max_differential threshold (max-min copies) (default 50)
#   args[2] = branch-length scale factor applied AFTER chronoMPL() (default 1000)
#             Ignored when the tree is already dated (args[3] == "true").
#   args[3] = "true" if --input_tree_is_dated (tree validated + used unchanged)

library(ape)
library(data.table)
# R cuts error messages at 1000 characters by default, which can lose the lists of
# tip names in them
options(warning.length = 8170)

# The branches of a tree of length zero or less (or missing), for an error: CAFE5
# rejects them. From --iqtree_species_tree they mean species with identical sequences
# in the supermatrix, which CONCAT_SINGLE_COPY warns about with the details.
describe_bad_branches <- function(tr) {
  bad   <- !is.finite(tr$edge.length) | tr$edge.length <= 0
  node  <- tr$edge[bad, 2]
  tips  <- sub("\\.clean$", "", tr$tip.label[node[node <= Ntip(tr)]])
  n_int <- sum(node > Ntip(tr))
  where <- c(if (length(tips)) paste("the branches to", paste(tips, collapse = ", ")),
             if (n_int) paste(n_int, if (n_int == 1) "internal branch" else "internal branches"))
  paste0(sum(bad), if (sum(bad) == 1) " branch" else " branches",
         " of length zero or less (or missing), which CAFE5 can't use: ",
         paste(where, collapse = ", and "), ".\n",
         "With --iqtree_species_tree, this usually means IQ-TREE found identical sequences ",
         "for these species in its supermatrix: see the warning from CONCAT_SINGLE_COPY ",
         "earlier in the log. Use OrthoFinder's species tree instead (remove ",
         "--iqtree_species_tree), or lower --iqtree_min_occupancy if that gives enough orthogroups.")
}

args <- commandArgs(trailingOnly = TRUE)
max_differential <- if (length(args) >= 1) as.numeric(args[1]) else
  as.numeric(Sys.getenv("CAFE_MAX_DIFF", "50"))
scale_factor <- if (length(args) >= 2) as.numeric(args[2]) else 1000
is_dated     <- if (length(args) >= 3) tolower(args[3]) %in% c("true", "1", "yes") else FALSE
# args[4] = --cafe_max_copies (default 100)
MAX_COPIES   <- if (length(args) >= 4) as.integer(args[4]) else 100L

cat("================================================\n")
cat("CAFE PREP with Differential Filtering\n")
cat("Threshold (max-min):", max_differential, "\n")
cat("Dated input tree:", is_dated, "\n")
cat("================================================\n\n")

## ------------------------------------------------------------------
## 1. Tree
## ------------------------------------------------------------------
tre <- read.tree('pruned_tree')
stopifnot("Input tree must be rooted" = is.rooted(tre))
stopifnot("Input tree must be binary" = is.binary(tre))
if (any(is.na(tre$edge.length)) || any(tre$edge.length <= 0)) {
  stop("The input tree has ", describe_bad_branches(tre))
}

if (is_dated) {
  if (!is.ultrametric(tre, tol = 1e-3)) {
    stop("--input_tree_is_dated set but supplied tree is not ultrametric.")
  }
} else {
  if (!is.ultrametric(tre)) tre <- chronoMPL(tre)
  # See cafe_prep.R for why chronoMPL() can produce non-positive branch
  # lengths and why clamping (not re-filtering) is the correct fix.
  n_nonpositive <- sum(tre$edge.length <= 0)
  if (n_nonpositive > 0) {
    positive_lengths <- tre$edge.length[tre$edge.length > 0]
    epsilon <- if (length(positive_lengths) > 0) min(positive_lengths) * 0.01 else 1e-6
    cat("WARNING: chronoMPL() produced", n_nonpositive,
        "non-positive branch length(s) — clamping to", signif(epsilon, 4),
        "so CAFE5 can proceed.\n")
    tre$edge.length[tre$edge.length <= 0] <- epsilon
  }
  tre$edge.length <- tre$edge.length * scale_factor
}
tree_leaves <- tre$tip.label

## ------------------------------------------------------------------
## 2. N0 subset to tree leaves
## ------------------------------------------------------------------
hog_wide <- fread('N0.tsv')
id_col <- if ('HOG' %in% names(hog_wide)) 'HOG' else 'Orthogroup'
for (drop_col in c('OG', 'Gene Tree Parent Clade')) {
  if (drop_col %in% names(hog_wide)) hog_wide[, (drop_col) := NULL]
}
species_cols <- setdiff(names(hog_wide), id_col)
missing_leaves <- setdiff(tree_leaves, species_cols)
if (length(missing_leaves) > 0) {
  stop("Tree leaves absent from N0.tsv columns: ",
       paste(missing_leaves, collapse = ", "))
}
hog_wide <- hog_wide[, c(id_col, tree_leaves), with = FALSE]
all_hogs <- hog_wide[[id_col]]

## ------------------------------------------------------------------
## 3. Long form -> complete count matrix
## ------------------------------------------------------------------
hog <- melt(hog_wide, id.vars = id_col, variable.name = 'species', value.name = 'pid')
hog <- hog[pid != '']
hog[, n := vapply(strsplit(pid, ', '), length, integer(1))]
hog[, species := factor(species, levels = tree_leaves)]
counts <- dcast(hog, get(id_col) ~ species, value.var = 'n', fill = 0, drop = c(TRUE, FALSE))
setnames(counts, 'id_col', 'HOG')
for (leaf in tree_leaves) if (!leaf %in% names(counts)) counts[, (leaf) := 0L]
setcolorder(counts, c('HOG', tree_leaves))

## ------------------------------------------------------------------
## 4. Stats + exclusion reasons (incl. differential threshold)
## ------------------------------------------------------------------
cmat <- as.matrix(counts[, ..tree_leaves])
stats <- data.table(
  HOG               = counts$HOG,
  n_species_present = rowSums(cmat > 0),
  n_max             = apply(cmat, 1, max),
  n_min             = apply(cmat, 1, min),
  total_genes       = rowSums(cmat)
)
stats[, differential := n_max - n_min]

empty_hogs <- setdiff(all_hogs, counts$HOG)
if (length(empty_hogs) > 0) {
  stats <- rbind(stats, data.table(
    HOG = empty_hogs, n_species_present = 0L, n_max = 0L, n_min = 0L,
    total_genes = 0L, differential = 0L
  ))
}

max_copies_reason <- paste0('max_copies_ge_', MAX_COPIES)
reason <- rep('retained', nrow(stats))
reason[stats$differential > max_differential]  <- 'differential_gt_threshold'
reason[stats$n_max >= MAX_COPIES]              <- max_copies_reason
reason[stats$n_species_present == 1]           <- 'single_species'
reason[stats$n_species_present == 0]           <- 'empty_after_subset'
stats[, exclusion_reason := reason]
stats[, excluded := exclusion_reason != 'retained']

setorder(stats, exclusion_reason, -differential)
fwrite(stats, 'hog_filtering_report.tsv', sep = '\t')
cat("\n--- Filtering summary (reason : n HOGs) ---\n")
print(stats[, .N, by = exclusion_reason])

## ------------------------------------------------------------------
## 5. Retained counts + tree + large-family table
## ------------------------------------------------------------------
keep_hogs <- stats[exclusion_reason == 'retained', HOG]
counts_keep <- counts[HOG %in% keep_hogs]
counts_keep[, Desc := 'n/a']
setcolorder(counts_keep, c('Desc', 'HOG', tree_leaves))
fwrite(counts_keep, 'hog_gene_counts.tsv', sep = '\t')
cat("Retained families:", nrow(counts_keep), "\n")

stopifnot("Tree tips must match gene-count columns" =
            setequal(tre$tip.label, tree_leaves))
write.tree(tre, 'cafe_input_tree.txt')
write.tree(tre, 'SpeciesTree_rooted_ultra.txt')

cat("================================================\n")
