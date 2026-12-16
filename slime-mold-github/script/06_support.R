# Optional check of bipartition support in the archived 18S bootstrap trees.
# These reference trees are separate from the 13-tip host hypothesis.
library(ape)
bs <- readRDS("data/core8_fit.rds")$bs
stopifnot(length(bs) > 0)
dir.create("report", showWarnings = FALSE)
# Accession fragments identify the reference tips even when labels contain
# taxon names or version suffixes. Reject missing or ambiguous matches.
identify <- function(tree, key) {
  ids <- grep(key, tree$tip.label, fixed = TRUE)
  stopifnot(length(ids) == 1)
  ids
}
supports <- function(tree, keys) {
  target <- vapply(keys, function(k) identify(tree, k), integer(1))
  rest <- setdiff(seq_along(tree$tip.label), target)
  # Either side of an unrooted split can be stored as a descendant clade.
  any(vapply(prop.part(tree), function(side)
    setequal(side, target) || setequal(side, rest), logical(1)))
}
pair <- c("AM168033","AM168039")
results <- list()
for (pruned in c(FALSE, TRUE)) {
  trees <- if (pruned) lapply(bs, function(t) drop.tip(t, identify(t, "PP590202"))) else bs
  outer <- c(pair, "AY040335", if (!pruned) "PP590202")
  for (keys in list(pair, outer)) {
    hits <- vapply(trees, supports, logical(1), keys = keys)
    results[[length(results)+1]] <- data.frame(pruned, tips = paste(keys, collapse = "+"),
      supported = sum(hits), replicates = length(hits), fraction = mean(hits))
  }
}
write.csv(do.call(rbind, results), "report/support.csv", row.names = FALSE)
