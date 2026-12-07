library(WGCNA)
x <- as.matrix(read.csv("R500_DiPALM_input.csv", row.names = 1,
                        check.names = FALSE))
m <- read.csv("R500_sample_metadata.csv")
m <- m[match(colnames(x), m$dipalm_sample), ]
stopifnot(!anyNA(m$sample))
g <- interaction(m$treatment, m$time_index, drop = TRUE)
datExpr <- t(sapply(split(seq_len(ncol(x)), g),
                    function(j) rowMeans(x[, j, drop = FALSE])))
stopifnot(ncol(datExpr) == 27247L, nrow(datExpr) == 12L)
powers <- c(1:10, seq(12, 30, 2))
fit <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = "signed", corFnc = "bicor",
                         corOptions = list(use = "pairwise.complete.obs"),
                         blockSize = 1000, verbose = 1)$fitIndices
png("R500_full_power_diagnostic.png", width = 1400,
    height = 650, res = 150)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
plot(fit$Power, fit$SFT.R.sq, type = "b", pch = 16,
     xlab = "Soft-thresholding power", ylab = "Scale-free topology fit")
abline(v = 18, lty = 2)
plot(fit$Power, fit$mean.k., type = "b", pch = 16, log = "y",
     xlab = "Soft-thresholding power", ylab = "Mean connectivity")
abline(v = 18, lty = 2)
dev.off()
write.csv(fit, "R500_full_power_diagnostic.csv", row.names = FALSE)
print(fit)
