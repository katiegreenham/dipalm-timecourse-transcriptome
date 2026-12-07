# Recreate the chapter dendrogram from the compact similarity CSV.
# Run r500_kme_merge_review.R first if the review outputs are not present.
out <- "R500_kME_merge_review"
tab <- read.csv(file.path(out, "kME_cluster_similarity.csv"),
                check.names = FALSE)
labels <- as.character(tab$cluster)
similarity <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(similarity) <- "double"
rownames(similarity) <- labels
stopifnot(identical(colnames(similarity), labels),
          nrow(similarity) == ncol(similarity),
          all(is.finite(similarity)),
          isTRUE(all.equal(similarity, t(similarity))))
tree <- hclust(as.dist(1 - similarity), method = "complete")
leaf_labels <- tree$labels[tree$order]
highlight <- c("57", "71")
stopifnot(all(highlight %in% leaf_labels))
positions <- match(highlight, leaf_labels)
stopifnot(diff(sort(positions)) == 1L)

draw_figure <- function() {
  oldpar <- par(mar = c(4.2, 4.9, 2, 0.8), mgp = c(2.7, 0.7, 0))
  on.exit(par(oldpar), add = TRUE)
  plot(tree, labels = FALSE, hang = -1,
       xlab = "", ylab = "Complete-linkage height (1 - mean patternCor)",
       main = "R500 kME cluster similarity", sub = "")
  text(seq_along(leaf_labels), rep(-0.028, length(leaf_labels)),
       leaf_labels, srt = 90, adj = 1, xpd = TRUE, cex = 0.66,
       col = ifelse(leaf_labels %in% highlight, "#B12A2A", "#222222"),
       font = ifelse(leaf_labels %in% highlight, 2, 1))
  rect(min(positions) - 0.48, 0, max(positions) + 0.48, 0.18,
       border = "#B12A2A", lwd = 1.6)
  mtext("Original kME cluster", side = 1, line = 3.2)
}

png(file.path(out, "kME_cluster_dendrogram_chapter.png"),
    width = 2640, height = 1090, res = 240)
draw_figure()
dev.off()
pdf(file.path(out, "kME_cluster_dendrogram_chapter.pdf"),
    width = 11, height = 4.55)
draw_figure()
dev.off()
