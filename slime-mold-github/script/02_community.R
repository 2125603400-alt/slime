# Run from the repository root. Choose a complete checkpoint set explicitly.
library(vegan)
library(ape)
args <- commandArgs(TRUE)
if (length(args) != 1 || !args %in% c("saved", "rebuilt"))
  stop("Use Rscript script/02_community.R saved OR rebuilt")
src <- if (args == "saved") "data/checkpoint" else "report/checkpoint"
dir.create("report", showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path("report", paste0(name, ".csv")), row.names = FALSE)
samples <- read.csv("data/samples.csv")
samples <- samples[order(samples$ID), ]
stopifnot(identical(samples$ID, 1:13), !anyDuplicated(samples$SRR),
          identical(as.integer(factor(samples$project, levels = unique(samples$project))), rep(1:2, c(6,7))))

# Match by accession, never by the incidental row order of a file.
load_set <- function(prefix, ids) {
  x <- readRDS(file.path(src, paste0(prefix, ".rds")))
  tr <- read.csv(file.path(src, paste0(prefix, ".csv")))
  runs <- samples$SRR[ids]
  stopifnot(setequal(rownames(x), runs), setequal(tr$sample, runs),
            !anyDuplicated(tr$sample), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  x <- x[runs, , drop = FALSE]
  tr <- tr[match(runs, tr$sample), c("sample","input","filtered","merged","nonchim")]
  stopifnot(all(x >= 0), all(x == floor(x)), all(rowSums(x) == tr$nonchim), all(tr$nonchim > 0))
  list(x = x, tracking = tr)
}
a <- load_set("A20", 1:6)
alt <- load_set("A21", 1:6)
b <- load_set("B", 7:13)
save_table(rbind(a$tracking, b$tracking), "tracking")
save_table(merge(a$tracking, alt$tracking, by = "sample", suffixes = c("_20","_21")), "trim_tracking")

# An unresolved unit pools all ASVs with the same fallback label.
# It is a reporting category and cannot establish genus or species identity.
labels_for <- function(tx) {
  g <- tx[, "Genus"]
  for (i in which(is.na(g) | trimws(g) == "")) {
    v <- tx[i, c("Family","Order","Class","Phylum")]
    v <- v[!is.na(v) & trimws(v) != ""]
    g[i] <- if (length(v)) paste0("Unassigned_", gsub("[^A-Za-z0-9]", "_", v[1])) else "Unassigned_unknown"
  }
  unname(g)
}
tax <- readRDS(file.path(src, "tax20.rds"))
tax_alt <- readRDS(file.path(src, "tax21.rds"))
# Only A changes in this sensitivity test. Keep B's original classifications.
tax_alt[colnames(b$x), ] <- tax[colnames(b$x), ]
combine <- function(first, tx) {
  seqs <- c(colnames(first), colnames(b$x))
  stopifnot(!anyDuplicated(seqs), !anyDuplicated(rownames(tx)), setequal(seqs, rownames(tx)))
  mat <- matrix(0, 13, length(seqs), dimnames = list(samples$SRR, seqs))
  mat[rownames(first), colnames(first)] <- first
  mat[rownames(b$x), colnames(b$x)] <- b$x
  # Retain abundance order so the seeded subsampling has a stable column order.
  mat <- mat[, order(-colSums(mat)), drop = FALSE]
  grouped <- t(rowsum(t(mat), labels_for(tx[colnames(mat), ]), reorder = FALSE))
  stopifnot(all(rowSums(grouped) == rowSums(mat)))
  list(asv = mat, groups = grouped)
}
base <- combine(a$x, tax)
other <- combine(alt$x, tax_alt)
x <- base$asv
m <- base$groups
save_table(data.frame(ID = samples$ID, m, check.names = FALSE), "groups")
# Richness and Shannon entropy refer to different units before and after aggregation.
set.seed(20261107)
rare <- replicate(100, {
  y <- rrarefy(x, min(rowSums(x)))
  cbind(rowSums(y > 0), diversity(y))
})
save_table(data.frame(samples[, c("ID","SRR","host")], reads = rowSums(x),
                      ASVs = rowSums(x > 0), H_ASV = diversity(x),
                      units = rowSums(m > 0), H_units = diversity(m),
                      depth = min(rowSums(x)), rare_ASVs = rowMeans(rare[,1,]),
                      rare_H = rowMeans(rare[,2,])), "alpha")

# Test whether the unresolved family signal in B comes from shared variants.
hit <- labels_for(tax[colnames(b$x), ]) == "Unassigned_Simkaniaceae"
variants <- b$x[, hit, drop = FALSE]
if (ncol(variants)) colnames(variants) <- paste0("variant_", seq_len(ncol(variants)))
save_table(data.frame(ID = 7:13, variants), "simkaniaceae")

# Recluster after exclusions. This differs from simply removing tips from a fixed tree.
trees <- list()
for (trim in 20:21) {
  sets <- if (trim == 20) list(integer(), 12, c(9,12), c(7,9)) else list(integer())
  for (drop in sets) {
    for (mode in c("counts","relative","named_relative")) {
      y <- if (trim == 20) m else other$groups
      rownames(y) <- samples$ID
      y <- y[!samples$ID %in% drop, , drop = FALSE]
      if (mode == "named_relative") y <- y[, !startsWith(colnames(y), "Unassigned_"), drop = FALSE]
      stopifnot(all(rowSums(y) > 0))
      if (mode != "counts") y <- y / rowSums(y)
      d <- vegdist(y, "bray")
      if (!length(drop)) write.csv(as.matrix(d), sprintf("report/bray_%s_%s.csv", mode, trim))
      for (method in c("ward.D2","average")) {
        tr <- as.phylo(hclust(d, method))
        trees[[length(trees)+1]] <- data.frame(trim, mode, method,
          excluded = paste(drop, collapse = "_"), tree = write.tree(tr, digits = -1))
      }
    }
  }
}
save_table(do.call(rbind, trees), "trees")
set.seed(20261107)
fit <- metaMDS(vegdist(m, "bray"), k = 2, trymax = 100, trace = 0)
save_table(data.frame(ID = samples$ID, fit$points, stress = fit$stress), "nmds")
save_table(data.frame(trim = 20:21, reads = c(sum(m), sum(other$groups)),
                      units = c(ncol(m), ncol(other$groups))), "summary")
writeLines(c(paste("Source:", src), capture.output(sessionInfo())), "report/session.txt")
