# Apply the historical cold-analysis dynamic tree cut to DiPALM outputs.
# Run from the companion directory. Outputs are small enough to add to GitHub.
stopifnot(requireNamespace("DiPALM", quietly=TRUE),
          requireNamespace("dynamicTreeCut", quietly=TRUE))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) <= 1L, all(args %in% c("--iterations=10", "--iterations=100")))
iterations <- if (identical(args, "--iterations=10")) 10L else 100L
result_file <- file.path(sprintf("R500_DiPALM_%d_iterations", iterations),
                         "R500_DiPALM_results.rds")
stopifnot(file.exists(result_file))
res <- readRDS(result_file)
stopifnot(all(c("sig.genes","sig.MedGenes","patternCor") %in% names(res)))
out <- if (iterations == 10L) "R500_post_DiPALM_10_iterations" else
  "R500_post_DiPALM"
dir.create(out, showWarnings=FALSE)

expr <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names=1,
                           check.names=FALSE))
meta <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(expr),meta$dipalm_sample))
times <- sort(unique(meta$time_index))
conds <- c("Control","Cold")
mean_profile <- do.call(cbind,lapply(conds,function(trt)
  sapply(times,function(tt) rowMeans(expr[,meta$treatment==trt &
                                     meta$time_index==tt,drop=FALSE]))))
rownames(mean_profile) <- rownames(expr)
zt <- meta$zt_hour[match(times,meta$time_index)]

# DiPALM returns patternCor but not cluster labels. The historical cold
# analysis used complete linkage and a dynamic tree cut for kME genes.
pcor <- res$patternCor
stopifnot(is.matrix(pcor), nrow(pcor)>1L, nrow(pcor)==ncol(pcor),
          identical(rownames(pcor),colnames(pcor)),
          all(rownames(pcor) %in% res$sig.genes),
          all(is.finite(pcor)))
pcor <- (pcor+t(pcor))/2
pcor[pcor > 1] <- 1
pcor[pcor < -1] <- -1
diag(pcor) <- 1
pdistance <- 1-pcor
ptree <- hclust(as.dist(pdistance),method="complete")
pcluster <- dynamicTreeCut::cutreeDynamic(dendro=ptree,distM=pdistance,
                                minClusterSize=100,deepSplit=1)
kme <- data.frame(Gene=ptree$labels,cluster=as.integer(pcluster))
write.csv(kme,file.path(out,"kME_DiPALM_pattern_clusters.csv"),
          row.names=FALSE)
rm(pcor,pdistance,ptree,pcluster); gc()

# Cluster kMed calls separately from their expression profiles with the
# same hierarchical/dynamic-tree workflow, not k-means.
med_ids <- intersect(res$sig.MedGenes,rownames(expr))
stopifnot(length(med_ids)>1L)
med_expr <- expr[med_ids,,drop=FALSE]
med_expr <- med_expr[apply(med_expr,1,sd)>0,,drop=FALSE]
med_cor <- cor(t(med_expr),use="pairwise.complete.obs")
stopifnot(all(is.finite(med_cor)))
med_distance <- 1-med_cor
med_tree <- hclust(as.dist(med_distance),method="complete")
med_cluster <- dynamicTreeCut::cutreeDynamic(dendro=med_tree,distM=med_distance,
                                   minClusterSize=100,deepSplit=1)
kmed <- data.frame(Gene=med_tree$labels,cluster=as.integer(med_cluster))
write.csv(kmed,file.path(out,"kMed_expression_clusters.csv"),
          row.names=FALSE)
rm(med_expr,med_cor,med_distance,med_tree,med_cluster); gc()

# A numbered label is descriptive. Cluster 0 contains genes not assigned by
# dynamicTreeCut and is retained in the CSV but omitted from the plot.
plot_overview <- function(groups,filename,title) {
  clusters <- sort(unique(groups$cluster[groups$cluster>0]))
  if (!length(clusters)) stop("No assigned clusters to plot: ",title)
  z <- mean_profile[groups$Gene,,drop=FALSE]
  z <- t(scale(t(z)))
  rownames(z) <- groups$Gene
  keep <- apply(z,1,function(v)all(is.finite(v)))
  z <- z[keep,,drop=FALSE]
  groups <- groups[keep,,drop=FALSE]
  pdf(file.path(out,filename),width=11,height=8.5,onefile=TRUE)
  on.exit(dev.off(),add=TRUE)
  colors <- c(Control="#0072B2",Cold="#D55E00")
  for (page in split(clusters,ceiling(seq_along(clusters)/12))) {
    old <- par(mfrow=c(3,4),mar=c(2.4,2.7,2.1,.6),
               oma=c(2,2,2,.2),mgp=c(1.6,.4,0),cex.axis=.72)
    for (cl in page) {
      zz <- z[groups$cluster==cl,,drop=FALSE]
      mu <- colMeans(zz); sds <- apply(zz,2,sd)
      plot(1:6,mu[1:6],type="n",xaxt="n",xlim=c(1,6),
           ylim=range(mu-sds,mu+sds,finite=TRUE),xlab="",ylab="",
           main=sprintf("Cluster %d (n=%d)",cl,nrow(zz)),cex.main=.8)
      axis(1,at=1:6,labels=sprintf("%02d",zt),cex.axis=.68)
      for(j in 1:2) {
        ix<-((j-1)*6+1):(j*6)
        polygon(c(1:6,6:1),c(mu[ix]-sds[ix],rev(mu[ix]+sds[ix])),
                border=NA,col=adjustcolor(colors[j],alpha.f=.15))
        lines(1:6,mu[ix],col=colors[j],lwd=2)
      }
    }
    mtext(title,side=3,outer=TRUE,line=.5,cex=1.1,font=2)
    mtext("Zeitgeber time (h)",side=1,outer=TRUE,line=.2,cex=.85)
    mtext("Standardized expression",side=2,outer=TRUE,line=.2,cex=.85)
    par(old)
  }
}
plot_overview(kme,"kME_all_DiPALM_pattern_clusters.pdf",
              "All kME DiPALM pattern clusters")
plot_overview(kmed,"kMed_all_expression_clusters.pdf",
              "All kMed expression clusters")
cat("kME cluster sizes:\n"); print(table(kme$cluster))
cat("kMed cluster sizes:\n"); print(table(kmed$cluster))
