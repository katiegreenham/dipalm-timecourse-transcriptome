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
png("R500_sample_clustering.png", width=2100, height=760, res=180)
par(mar=c(8,5,2,1))
plot(hc, main="R500 sample clustering", xlab="", sub="",
     ylab="Distance between standardized gene profiles", cex=.55,
     hang=-1)
dev.off()
