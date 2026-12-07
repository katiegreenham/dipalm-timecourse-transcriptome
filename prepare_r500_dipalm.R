args <- commandArgs(trailingOnly=TRUE)
source_file <- if (length(args)) args[[1]] else "ExprsGenes.RData"
output_file <- "R500_DiPALM_input.csv"
metadata_file <- "R500_sample_metadata.csv"
gene_map_file <- "R500_gene_id_map.csv"

data_env <- new.env(parent = emptyenv())
load(source_file, envir = data_env)
input <- data_env$R500_AllExprGenes_logCPM
stopifnot(is.data.frame(input), "V1" %in% names(input))

original_gene_ids <- as.character(input$V1)
stopifnot(!anyNA(original_gene_ids),
          all(grepl("\\.v2\\.1$", original_gene_ids)))
gene_ids <- sub("\\.v2\\.1$", "", original_gene_ids)
stopifnot(!anyDuplicated(gene_ids))
gene_map <- data.frame(original_id = original_gene_ids,
                       analysis_id = gene_ids)
expression <- as.matrix(input[, setdiff(names(input), "V1"), drop = FALSE])
storage.mode(expression) <- "double"
stopifnot(!anyNA(expression), all(is.finite(expression)))
rownames(expression) <- gene_ids

sample_names <- colnames(expression)
# The public object calls the cold condition "Freeze"; chapter inputs use
# "Cold" consistently while preserving the source sample name in metadata.
parts <- regmatches(sample_names,
                    regexec("^(Control|Freeze)\\.R([1-4])\\.([1-6])$", sample_names))
stopifnot(all(lengths(parts) == 4L))
metadata <- data.frame(
  sample = sample_names,
  treatment = sub("^Freeze$", "Cold", vapply(parts, `[[`, "", 2L)),
  replicate = as.integer(vapply(parts, `[[`, "", 3L)),
  time_index = as.integer(vapply(parts, `[[`, "", 4L))
)
metadata$dipalm_sample <- paste(metadata$treatment, metadata$replicate,
                                metadata$time_index, sep = ".")
# The study sampled every four hours, beginning at ZT17. Preserve both the
# numeric input index and the inferred biological time for plotting.
metadata$hours_from_first <- 4L * (metadata$time_index - 1L)
metadata$zt_hour <- (17L + metadata$hours_from_first) %% 24L
metadata <- metadata[order(match(metadata$treatment, c("Control", "Cold")), metadata$replicate,
                           metadata$time_index), ]
stopifnot(nrow(metadata) == 48L)
stopifnot(all(table(metadata$treatment, metadata$time_index) == 4L))
stopifnot(all(table(metadata$treatment, metadata$replicate) == 6L))

expression <- expression[, metadata$sample, drop = FALSE]
colnames(expression) <- metadata$dipalm_sample
write.csv(expression, output_file, row.names = TRUE, quote = FALSE)
write.csv(metadata, metadata_file, row.names = FALSE, quote = FALSE)
write.csv(gene_map, gene_map_file, row.names = FALSE, quote = FALSE)

cat("Genes:", nrow(expression), "\n")
cat("Samples:", ncol(expression), "\n")
cat("Per treatment/time cell:", unique(as.vector(table(metadata$treatment,
                                                      metadata$time_index))), "\n")
cat("Expression range:", paste(range(expression), collapse = " to "), "\n")
cat("Input:", output_file, "\n")
cat("Metadata:", metadata_file, "\n")
cat("Gene ID map:", gene_map_file, "\n")
