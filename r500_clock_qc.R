# Plot verified R500 CCA1 and TOC1 orthologs as a time-order QC check.
# Usage: Rscript r500_clock_qc.R <CCA1_R500_ID> <TOC1_R500_ID>
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Supply verified CCA1 and TOC1 R500 gene IDs")
names(args) <- c("CCA1", "TOC1")
expr <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names=1,
                           check.names=FALSE))
meta <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(expr), meta$dipalm_sample))
if (!all(args %in% rownames(expr)))
  stop("One or both IDs are absent from the prepared R500 expression matrix")
png("R500_clock_gene_QC.png", width=1500, height=700, res=160)
oldpar <- par(mfrow=c(1,2), mar=c(4.8,4.5,3,1))
colors <- c(Control="#2471A3", Cold="#C0392B")
times <- sort(unique(meta$time_index))
for (nm in names(args)) {
  y <- as.numeric(expr[args[[nm]], ])
  plot(NA, xlim=c(.7,6.3), ylim=range(y), xaxt="n",
       xlab="Zeitgeber time (h)", ylab="TMM-normalized log2 CPM",
       main=paste0(nm, ": ", args[[nm]]))
  axis(1, at=times, labels=sprintf("%02d", meta$zt_hour[match(times, meta$time_index)]))
  for (trt in names(colors)) {
    means <- numeric(length(times))
    for (i in seq_along(times)) {
      j <- which(meta$treatment==trt & meta$time_index==times[[i]])
      points(rep(times[[i]], length(j))+seq(-.09,.09,length.out=length(j)),
             y[j], col=adjustcolor(colors[[trt]], alpha.f=.55), pch=16, cex=.7)
      means[[i]] <- mean(y[j])
    }
    lines(times, means, col=colors[[trt]], lwd=2.5)
    points(times, means, col=colors[[trt]], pch=16)
  }
  legend("topright", names(colors), col=colors, lwd=2.5, bty="n")
}
par(oldpar)
dev.off()
