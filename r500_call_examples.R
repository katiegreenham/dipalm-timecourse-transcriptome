# Plot two genes retained in the 10-iteration R500 DiPALM analysis.
expr <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names=1,
                           check.names=FALSE))
meta <- read.csv("R500_sample_metadata.csv")
out <- "R500_post_DiPALM_10_iterations"
kme <- read.csv(file.path(out,"kME_DiPALM_pattern_clusters.csv"))
kmed <- read.csv(file.path(out,"kMed_expression_clusters.csv"))
stopifnot(identical(colnames(expr), meta$dipalm_sample))
genes <- c(kME="BraR500.07G307900", kMed="BraR500.03G372400")
stopifnot(all(genes %in% rownames(expr)),
          genes[["kME"]] %in% kme$Gene,
          genes[["kMed"]] %in% kmed$Gene)
times <- sort(unique(meta$time_index))
zt <- meta$zt_hour[match(times, meta$time_index)]
cols <- c(Control="#333333", Cold="#0072B2")
png(file.path(out,"R500_10_iteration_call_examples.png"),
    width=1400, height=700, res=150)
oldpar <- par(mfrow=c(1,2), mar=c(5,5,3,1))
for (nm in names(genes)) {
  gene <- genes[[nm]]
  y <- as.numeric(expr[gene, ])
  ylim <- range(y) + c(-.1,.1)*diff(range(y))
  plot(NA, xlim=c(1,6), ylim=ylim, xaxt="n", xlab="Time point (ZT)",
       ylab="log2 CPM", main=paste0("10-iteration ",nm," call\n",gene))
  axis(1, at=times, labels=paste0("ZT",sprintf("%02d",zt)))
  for (trt in names(cols)) {
    means <- ses <- numeric(length(times))
    for (i in seq_along(times)) {
      j <- which(meta$treatment==trt & meta$time_index==times[[i]])
      stopifnot(length(j)==4L)
      vals <- y[j]
      means[[i]] <- mean(vals)
      ses[[i]] <- sd(vals)/sqrt(length(vals))
    }
    arrows(times,means-ses,times,means+ses,angle=90,code=3,
           length=.03,col=cols[[trt]])
    lines(times,means,type="b",pch=if (trt=="Control") 16 else 17,
          lwd=2,col=cols[[trt]])
  }
  legend("topleft",names(cols),col=cols,pch=c(16,17),lty=1,bty="n",cex=.8)
}
par(oldpar)
dev.off()
