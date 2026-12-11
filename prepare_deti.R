# Build one human intron table for Fig. 4C/D and Fig. S8C/D/E.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript prepare_deti.R RDA_DIR output.csv")
suppressPackageStartupMessages(library(DESeq2))
read_condition <- function(condition) {
  saved <- new.env()
  load(file.path(args[1], paste0(condition, "_CHR_CYTO.rda")), envir = saved)
  res <- saved$res.diff
  stopifnot(all(c("IR.change", "padj") %in% colnames(res)), !anyDuplicated(rownames(res)))
  frame <- data.frame(intron = rownames(res), deti = res$IR.change, padj = res$padj)
  names(frame)[2:3] <- paste0(c("DI_", "padj_"), condition)
  frame
}
conditions <- lapply(c("NLS", "NES", "KD"), read_condition)
# The source files for this experiment have the same locus universe. Join by ID.
stopifnot(all(vapply(conditions, function(x) setequal(x$intron, conditions[[1]]$intron), logical(1))))
d <- Reduce(function(a, b) merge(a, b, by = "intron", sort = FALSE), conditions)
d$delta_DI_NLS_NES <- d$DI_NLS - d$DI_NES
d$delta_DI_NLS_KD <- d$DI_NLS - d$DI_KD
d$delta_DI_NES_KD <- d$DI_NES - d$DI_KD
dir.create(dirname(args[2]), showWarnings = FALSE, recursive = TRUE)
write.csv(d, args[2], row.names = FALSE, na = "NA")
cat("Saved", nrow(d), "matched intron loci\n")
