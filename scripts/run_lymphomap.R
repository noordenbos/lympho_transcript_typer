args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(2, 3))) {
  stop("Usage: Rscript run_lymphomap.R <normalized_matrix.tsv> <predictions.tsv> [data_type]")
}

input_path <- args[[1]]
output_path <- args[[2]]
data_type <- if (length(args) == 3) args[[3]] else "RNAseq_TPM_log2p1"

if (!requireNamespace("LymphoMapR", quietly = TRUE)) {
  stop("LymphoMapR is not installed. Install with remotes::install_github('Green-Lab-MDACC/LymphoMapR').")
}

data("train_data", package = "LymphoMapR")

expr <- read.delim(input_path, check.names = FALSE, stringsAsFactors = FALSE)
genes <- expr[[1]]
mat <- as.matrix(expr[, -1, drop = FALSE])
rownames(mat) <- genes
storage.mode(mat) <- "numeric"

result <- LymphoMapR::run_LymphoMap(mat, data_type = data_type)
pred <- result$pred

if (is.null(pred)) {
  out <- data.frame(
    patient_alias = colnames(mat),
    prediction = NA_character_,
    probability = NA_real_,
    status = "no_pred_field",
    stringsAsFactors = FALSE
  )
} else if (is.vector(pred) && is.null(dim(pred))) {
  out <- data.frame(
    patient_alias = names(pred),
    prediction = as.character(pred),
    probability = NA_real_,
    status = "ok",
    stringsAsFactors = FALSE
  )
} else {
  out <- as.data.frame(pred, stringsAsFactors = FALSE)
  if ("sample_id" %in% colnames(out)) {
    out <- cbind(patient_alias = out$sample_id, out)
  } else if (!("patient_alias" %in% colnames(out))) {
    out <- cbind(patient_alias = rownames(out), out)
  }
  if (!("status" %in% colnames(out))) {
    out$status <- "ok"
  }
}

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write.table(out, output_path, sep = "\t", row.names = FALSE, quote = FALSE)
