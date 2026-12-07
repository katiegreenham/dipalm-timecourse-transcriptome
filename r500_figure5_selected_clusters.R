# Create the six-panel teaching figure from the fixed 10-iteration DiPALM
# cluster assignments. Run from the repository root after the cluster CSVs exist.
out <- "R500_post_DiPALM_10_iterations"
expr <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names=1,
                           check.names=FALSE))
meta <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(expr),meta$dipalm_sample))
times <- sort(unique(meta$time_index))
zt <- meta$zt_hour[match(times,meta$time_index)]
conditions <- c("Control","Cold")
mean_profile <- do.call(cbind,lapply(conditions,function(trt)
  sapply(times,function(tt) rowMeans(expr[,meta$treatment==trt &
                                      meta$time_index==tt,drop=FALSE]))))
rownames(mean_profile) <- rownames(expr)
kme <- read.csv(file.path(out,"kME_DiPALM_pattern_clusters.csv"))
kmed <- read.csv(file.path(out,"kMed_expression_clusters.csv"))
selected <- list(kME=c(1L,3L,53L),kMed=c(1L,4L,8L))
stopifnot(all(selected$kME %in% kme$cluster),
          all(selected$kMed %in% kmed$cluster))
colors <- c(Control="#0072B2",Cold="#D55E00")

png(file.path(out,"R500_10_iteration_selected_clusters.png"),
    width=1800,height=1100,res=180)
oldpar <- par(mfrow=c(2,3),mar=c(3.6,4.2,2.9,.8),
              oma=c(0,0,1.2,0),mgp=c(2.2,.65,0),cex.axis=.86)
for (type in names(selected)) {
  groups <- if (type=="kME") kme else kmed
  for (cl in selected[[type]]) {
    genes <- groups$Gene[groups$cluster==cl]
    z <- mean_profile[genes,,drop=FALSE]
    z <- t(scale(t(z)))
    z <- z[apply(z,1,function(v) all(is.finite(v))),,drop=FALSE]
    stopifnot(nrow(z)>1L)
    mu <- colMeans(z)
    spread <- apply(z,2,sd)
    plot(1:6,mu[1:6],type="n",xaxt="n",xlim=c(1,6),
         ylim=range(mu-spread,mu+spread),
         xlab="Zeitgeber time (h)",ylab="Standardized expression",
         main=sprintf("%s cluster %d (n=%d)",type,cl,nrow(z)),
         cex.main=1.03)
    axis(1,at=1:6,labels=sprintf("%02d",zt))
    for (j in seq_along(conditions)) {
      ix <- ((j-1)*6+1):(j*6)
      polygon(c(1:6,6:1),c(mu[ix]-spread[ix],rev(mu[ix]+spread[ix])),
              border=NA,col=adjustcolor(colors[[j]],alpha.f=.18))
      lines(1:6,mu[ix],col=colors[[j]],lwd=2.4)
    }
    if (type=="kME" && cl==selected$kME[[1]])
      legend("bottomleft",conditions,col=colors,lwd=2.4,bty="n",cex=.82)
  }
}
par(oldpar)
dev.off()
