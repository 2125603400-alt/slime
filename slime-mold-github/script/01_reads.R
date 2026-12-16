# Optional, slow route from paired FASTQs. Run from the repository root.
# Use "check" to validate input paths without starting denoising.
library(dada2)
args <- commandArgs(TRUE)
if (length(args) != 1 || !args %in% c("check","build")) stop("Choose check or build")
samples <- read.csv("data/samples.csv")
samples <- samples[order(samples$ID), ]
stopifnot(identical(samples$ID, 1:13), !anyDuplicated(samples$SRR),
          all(grepl("^SRR[0-9]+$", samples$SRR)),
          identical(as.integer(factor(samples$project, levels = unique(samples$project))), rep(1:2,c(6,7))))
reads <- function(ids, end) file.path("data/raw", paste0(ids, "_", end, ".fastq.gz"))
ref <- "data/train.fa.gz"
inputs <- c(reads(samples$SRR, 1), reads(samples$SRR, 2), ref, "data/host.nwk")
missing <- inputs[!file.exists(inputs) | file.size(inputs) == 0]
if (length(missing)) stop("Missing or empty: ", paste(missing, collapse = ", "))
message("All paired files, reference and host tree are present.")
if (args == "check") quit(status = 0)
out <- "report/checkpoint"
if (length(list.files(out))) stop("Move the previous report/checkpoint aside before rebuilding.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Each project has a different amplicon. Fit independent error models and
# keep separate sequence tables until both projects have passed filtering.
process <- function(key, ids, trim, window) {
  set.seed(4016)
  message("Processing ", key)
  f <- file.path(tempdir(), paste0(key, ids, "_F.fastq"))
  r <- file.path(tempdir(), paste0(key, ids, "_R.fastq"))
  ft <- filterAndTrim(reads(ids,1), f, reads(ids,2), r, trimLeft = trim,
                      truncLen = c(250,250), maxN = 0, maxEE = c(2,2),
                      truncQ = 2, rm.phix = TRUE, compress = FALSE, multithread = FALSE)
  stopifnot(nrow(ft) == length(ids), all(ft[,2] > 0))
  # Learn both models before inference to preserve the seeded sampling order.
  learn <- function(files) learnErrors(files, nbases = 1e8, randomize = TRUE, multithread = FALSE)
  errF <- learn(f)
  errR <- learn(r)
  df <- dada(f, err = errF, pool = "pseudo", multithread = FALSE)
  dr <- dada(r, err = errR, pool = "pseudo", multithread = FALSE)
  pairs <- mergePairs(df, f, dr, r, minOverlap = 12, maxMismatch = 0)
  names(pairs) <- ids
  tab <- makeSequenceTable(pairs)
  bp <- nchar(colnames(tab))
  tab <- tab[, bp >= window[1] & bp <= window[2], drop = FALSE]
  clean <- removeBimeraDenovo(tab, method = "consensus", multithread = FALSE)
  stopifnot(identical(rownames(clean), ids), all(rowSums(clean) > 0))
  tracking <- data.frame(sample = ids, input = ft[,1], filtered = ft[,2],
                         merged = sapply(pairs, function(x) sum(x$abundance)), nonchim = rowSums(clean))
  write.csv(tracking, file.path(out, paste0(key, ".csv")), row.names = FALSE)
  saveRDS(clean, file.path(out, paste0(key, ".rds")))
  clean
}

# Compare the archived reverse trim with one extra base removed in A.
# B is processed once and reused in both comparisons.
a20 <- process("A20", samples$SRR[1:6], c(17,20), c(380,480))
a21 <- process("A21", samples$SRR[1:6], c(17,21), c(380,480))
b <- process("B", samples$SRR[7:13], c(0,0), c(250,350))
for (trim in 20:21) {
  pooled <- mergeSequenceTables(if (trim == 20) a20 else a21, b)
  set.seed(20261107)
  tx <- assignTaxonomy(pooled, ref, tryRC = TRUE, minBoot = 50, multithread = 3)
  saveRDS(tx, file.path(out, paste0("tax", trim, ".rds")))
}
writeLines(capture.output(sessionInfo()), file.path(out, "versions.txt"))
