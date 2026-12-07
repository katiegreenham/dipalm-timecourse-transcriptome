# Run the R500 DiPALM example from this repository directory.
# Examples: Rscript r500_dipalm_full.R --iterations=10 --threads=4
#           Rscript r500_dipalm_full.R --iterations=100 --threads=4
args <- commandArgs(trailingOnly = TRUE)
value_for <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) > 1L) stop("Specify --", name, " only once")
  if (!length(hit)) return(default)
  as.integer(sub(paste0("^--", name, "="), "", hit))
}
iterations <- value_for("iterations", 10L)
wgcna_threads <- value_for("threads", 4L)
stopifnot(iterations %in% c(10L, 100L), wgcna_threads >= 1L,
          all(grepl("^--(iterations|threads)=[0-9]+$", args)))
stopifnot(requireNamespace("DiPALM", quietly = TRUE),
          packageVersion("DiPALM") >= "1.3")
input_file <- "R500_DiPALM_input.csv"
stopifnot(file.exists(input_file))
set.seed(20261129)
run_dir <- sprintf("R500_DiPALM_%d_iterations", iterations)
dir.create(file.path(run_dir, "iterations"), recursive = TRUE,
           showWarnings = FALSE)
dir.create(file.path(run_dir, "logs"), recursive = TRUE,
           showWarnings = FALSE)
sig_ratio <- if (iterations == 10L) 1 else 0.95
writeLines(c(paste("DiPALM version:", as.character(packageVersion("DiPALM"))),
             paste("Iterations:", iterations),
             paste("Minimum significant iterations:",
                   as.integer(iterations * sig_ratio)),
             paste("WGCNA threads:", wgcna_threads),
             paste("Seed:", 20261129),
             capture.output(sessionInfo())),
           file.path(run_dir, "run_environment.txt"))
results <- DiPALM::main(
  expr.file = input_file,
  threads = c(wgcna_threads, 1L),
  wgcna.power = 18,
  iterations = iterations,
  p.value = 0.05,
  sig.ratio = sig_ratio,
  col.format = "[TREATMENT].[REPLICATE].[TIME]",
  ctrl.treatment = "Control",
  tmpdir = file.path(run_dir, "iterations"),
  logdir = file.path(run_dir, "logs"),
  clear.old.files = FALSE
)
stopifnot(is.list(results), is.matrix(results$patternCor),
          all(c("sig.genes", "sig.MedGenes") %in% names(results)))
result_file <- file.path(run_dir, "R500_DiPALM_results.rds")
saveRDS(results, result_file)
cat("Saved:", result_file, "\n")
cat("kME genes:", length(results$sig.genes), "\n")
cat("kMed genes:", length(results$sig.MedGenes), "\n")
