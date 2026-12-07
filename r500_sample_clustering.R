# Exploratory sample clustering for the R500 worked example.
x <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names=1,
                        check.names=FALSE))
m <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(x), m$dipalm_sample))
keep <- apply(x, 1, sd) > 0
z <- t(scale(t(x[keep, , drop=FALSE])))
d <- dist(t(z))
hc <- hclust(d, method="average")
labs <- paste(m$treatment, paste0("T", m$time_index),
              paste0("R", m$replicate), sep=".")
hc$labels <- labs
draw_sample_tree <- function() {
  par(mar=c(8,6,3,1))
  plot(hc, main="R500 sample clustering", xlab="", sub="",
       ylab="Distance between standardized gene profiles", cex=.55,
       cex.lab=.9, hang=-1)
}
png("R500_sample_clustering.png", width=2100, height=1080, res=180)
draw_sample_tree()
dev.off()
dir.create("figures", showWarnings=FALSE)
cairo_pdf("figures/Fig2A.pdf", width=11.67, height=6)
draw_sample_tree()
dev.off()
cairo_ps("figures/Fig2A.eps", width=11.67, height=6, onefile=FALSE)
draw_sample_tree()
dev.off()
