# Run from the companion repository root after the 10-iteration R500 analysis.
result_file <- file.path("R500_DiPALM_10_iterations", "R500_DiPALM_results.rds")
cluster_file <- file.path("R500_post_DiPALM_10_iterations",
                          "kME_DiPALM_pattern_clusters.csv")
out <- "R500_kME_merge_review"

result <- readRDS(result_file)
pattern_cor <- result$patternCor
genes <- rownames(pattern_cor)
assignments <- read.csv(cluster_file, colClasses = c(Gene = "character",
                                                      cluster = "integer"))
labels <- as.character(sort(unique(assignments$cluster)))
stopifnot(
  is.matrix(pattern_cor), is.numeric(pattern_cor),
  !is.null(genes), identical(genes, colnames(pattern_cor)),
  !anyNA(genes), all(nzchar(genes)), !anyDuplicated(genes),
  !anyDuplicated(assignments$Gene), setequal(genes, assignments$Gene),
  setequal(genes, result$sig.genes),
  setequal(as.character(assignments$cluster), labels)
)

cluster <- assignments$cluster[match(genes, assignments$Gene)]
members <- split(seq_along(genes), factor(cluster, levels = labels))
sizes <- lengths(members)
stopifnot(all(sizes >= 2L))
similarity <- matrix(NA_real_, length(labels), length(labels),
                     dimnames = list(labels, labels))
tolerance <- 1e-12
max_asymmetry <- 0

for (i in seq_along(members)) {
  for (j in seq_len(i)) {
    block <- pattern_cor[members[[i]], members[[j]], drop = FALSE]
    reverse_block <- pattern_cor[members[[j]], members[[i]], drop = FALSE]
    stopifnot(all(is.finite(block)), all(is.finite(reverse_block)),
              all(abs(block) <= 1 + tolerance),
              all(abs(reverse_block) <= 1 + tolerance))
    asymmetry <- max(abs(block - t(reverse_block)))
    stopifnot(asymmetry <= tolerance)
    max_asymmetry <- max(max_asymmetry, asymmetry)

    if (i == j) {
      similarity[i, i] <- mean(block[row(block) != col(block)])
    } else {
      similarity[i, j] <- similarity[j, i] <-
        (mean(block) + mean(reverse_block)) / 2
    }
  }
}

# as.dist uses the direct dissimilarity between each pair of clusters.
# dist would calculate Euclidean distances between their dissimilarity profiles.
tree <- hclust(as.dist(1 - similarity), method = "complete")
within <- data.frame(cluster = as.integer(labels), n_genes = unname(sizes),
                     mean_within_patternCor = unname(diag(similarity)))

# A row with two negative merge indices joins two original cluster leaves.
sibling_rows <- which(tree$merge[, 1] < 0 & tree$merge[, 2] < 0)
leaf_a <- -tree$merge[sibling_rows, 1]
leaf_b <- -tree$merge[sibling_rows, 2]
a <- pmin(leaf_a, leaf_b)
b <- pmax(leaf_a, leaf_b)
candidates <- data.frame(
  cluster_a = as.integer(labels[a]), cluster_b = as.integer(labels[b]),
  n_genes_a = unname(sizes[a]), n_genes_b = unname(sizes[b]),
  mean_between_patternCor = similarity[cbind(a, b)],
  merge_height = tree$height[sibling_rows]
)

dir.create(out, showWarnings = FALSE)
write.csv(data.frame(cluster = as.integer(labels), similarity, check.names = FALSE),
          file.path(out, "kME_cluster_similarity.csv"), row.names = FALSE)
write.csv(within, file.path(out, "kME_within_cluster_summary.csv"), row.names = FALSE)
write.csv(candidates, file.path(out, "kME_candidate_pairs.csv"), row.names = FALSE)

pdf(file.path(out, "kME_cluster_similarity_dendrogram.pdf"), width = 15, height = 7)
plot(tree, hang = -1, cex = 0.75, xlab = "Original kME cluster",
     ylab = "Complete-linkage height (1 - mean patternCor)",
     main = "R500 kME cluster similarity", sub = "")
invisible(dev.off())

cat(sprintf("Validated %d genes in %d clusters. Maximum asymmetry: %.3g\n",
            length(genes), length(labels), max_asymmetry))
print(candidates, row.names = FALSE)
