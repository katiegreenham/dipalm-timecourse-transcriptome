# Illustrative review of a close kME cluster pair. Run from the repository root.
# This creates a separate merged table; the original assignments are unchanged.
out <- "R500_kME_merge_review"
assignments <- read.csv(file.path("R500_post_DiPALM_10_iterations",
                                  "kME_DiPALM_pattern_clusters.csv"))
candidates <- read.csv(file.path(out, "kME_candidate_pairs.csv"))
expr <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names = 1,
                           check.names = FALSE))
meta <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(expr), meta$dipalm_sample),
          !anyDuplicated(assignments$Gene),
          all(assignments$Gene %in% rownames(expr)))

keep_cluster <- 57L
merge_cluster <- 71L
stopifnot(any(candidates$cluster_a == keep_cluster &
              candidates$cluster_b == merge_cluster))
reviewed <- assignments
reviewed$cluster[reviewed$cluster == merge_cluster] <- keep_cluster
write.csv(reviewed,
          file.path(out, "kME_clusters_57_71_illustrative_merge.csv"),
          row.names = FALSE)

times <- sort(unique(meta$time_index))
zt <- meta$zt_hour[match(times, meta$time_index)]
conditions <- c("Control", "Cold")
profiles <- do.call(cbind, lapply(conditions, function(trt)
  sapply(times, function(tt)
    rowMeans(expr[, meta$treatment == trt & meta$time_index == tt,
                  drop = FALSE]))))
rownames(profiles) <- rownames(expr)
z <- t(scale(t(profiles)))
stopifnot(all(is.finite(z[assignments$Gene, ])))
colors <- c(Control = "#0072B2", Cold = "#D55E00")

draw_panel <- function(genes, title) {
  zz <- z[genes, , drop = FALSE]
  mu <- colMeans(zz)
  spread <- apply(zz, 2, sd)
  plot(1:6, mu[1:6], type = "n", xaxt = "n", xlim = c(1, 6),
       ylim = c(-2.2, 2.2), xlab = "Zeitgeber time (h)",
       ylab = "Standardized expression", main = title)
  axis(1, at = 1:6, labels = sprintf("%02d", zt))
  for (j in seq_along(conditions)) {
    ix <- ((j - 1) * 6 + 1):(j * 6)
    polygon(c(1:6, 6:1),
            c(mu[ix] - spread[ix], rev(mu[ix] + spread[ix])),
            border = NA, col = adjustcolor(colors[[j]], alpha.f = 0.18))
    lines(1:6, mu[ix], col = colors[[j]], lwd = 2.5)
  }
}

genes_57 <- assignments$Gene[assignments$cluster == keep_cluster]
genes_71 <- assignments$Gene[assignments$cluster == merge_cluster]
draw_figure <- function() {
  oldpar <- par(mfrow = c(1, 3), mar = c(4, 4.3, 3, 0.7),
                oma = c(0, 0, 1.2, 0), mgp = c(2.4, 0.7, 0))
  on.exit(par(oldpar), add = TRUE)
  draw_panel(genes_57, sprintf("Cluster 57 (n = %d)", length(genes_57)))
  legend("bottomleft", conditions, col = colors, lwd = 2.5, bty = "n")
  draw_panel(genes_71, sprintf("Cluster 71 (n = %d)", length(genes_71)))
  draw_panel(c(genes_57, genes_71),
             sprintf("Illustrative merge (n = %d)",
                     length(genes_57) + length(genes_71)))
}

png(file.path(out, "kME_57_71_merge_example.png"),
    width = 2400, height = 790, res = 240)
draw_figure()
dev.off()
pdf(file.path(out, "kME_57_71_merge_example.pdf"), width = 10, height = 3.3)
draw_figure()
dev.off()
cat("Example pair:", keep_cluster, "and", merge_cluster,
    "; original assignments retained.\n")
