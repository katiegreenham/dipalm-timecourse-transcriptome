# Optional descriptive peak-change bins for the 10-iteration kME calls.
# These sampled maxima are not fitted phase estimates or rhythmicity tests.
out <- "R500_post_DiPALM_10_iterations"
groups <- read.csv(file.path(out,"kME_DiPALM_pattern_clusters.csv"))
expr <- as.matrix(read.csv("R500_DiPALM_input.csv",row.names=1,
                           check.names=FALSE))
meta <- read.csv("R500_sample_metadata.csv")
stopifnot(identical(colnames(expr),meta$dipalm_sample),
          all(groups$Gene %in% rownames(expr)))
times <- sort(unique(meta$time_index))
stopifnot(length(times)==6L)
zt <- meta$zt_hour[match(times,meta$time_index)]
profile <- function(condition) sapply(times,function(tt)
  rowMeans(expr[groups$Gene,meta$treatment==condition &
                meta$time_index==tt,drop=FALSE]))
control <- profile("Control")
cold <- profile("Cold")
peak_control <- max.col(control,ties.method="first")
peak_cold <- max.col(cold,ties.method="first")
steps <- (peak_cold-peak_control) %% length(times)
change <- c("same","later","later","opposite","earlier","earlier")[steps+1L]
result <- data.frame(Gene=groups$Gene,cluster=groups$cluster,
                     control_peak_ZT=zt[peak_control],
                     cold_peak_ZT=zt[peak_cold],
                     peak_change=change)
write.csv(result,file.path(out,"R500_kME_peak_change_groups.csv"),
          row.names=FALSE)
print(table(result$peak_change))
