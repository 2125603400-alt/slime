# Generate presentation figures from the CSV outputs, without embedded results.
library(ape)
dir.create("figures", showWarnings = FALSE)
s <- read.csv("data/samples.csv")
s <- s[order(s$ID), ]
g <- read.csv("report/groups.csv", check.names = FALSE)
ord <- read.csv("report/nmds.csv")
trees <- read.csv("report/trees.csv", colClasses = "character")
tests <- read.csv("report/tests.csv")
stopifnot(all(g$ID == s$ID), all(ord$ID == s$ID))
labs <- sprintf("%02d  %s", s$ID, s$host)
colour <- c("#00796B","#315A98")[match(s$project, unique(s$project))]
start <- function(name, height = 8) {
  png(file.path("figures", paste0(name, ".png")), width = 13, height = height, units = "in", res = 180)
  par(fg = "#203846", col.axis = "#203846", col.main = "#203846", las = 1)
}

# Rank named units by their mean within-sample share. Preserve the family
# category of interest so its contribution can be compared across libraries.
m <- as.matrix(g[, -1])
pct <- 100 * m / rowSums(m)
unresolved <- startsWith(colnames(m), "Unassigned_")
top <- head(names(sort(colMeans(pct)[!unresolved], decreasing = TRUE)), 8)
focus <- colnames(m) == "Unassigned_Simkaniaceae"
plotmat <- cbind(pct[,top,drop = FALSE],
                 "Other named" = rowSums(pct[,!unresolved & !colnames(m) %in% top,drop = FALSE]),
                 "Simkaniaceae (unresolved genus)" = rowSums(pct[,focus,drop = FALSE]),
                 "Other unresolved" = rowSums(pct[,unresolved & !focus,drop = FALSE]))
stopifnot(all(abs(rowSums(plotmat) - 100) < 1e-6))
write.csv(data.frame(ID = s$ID, plotmat, check.names = FALSE), "report/composition_pct.csv", row.names = FALSE)
palette <- c("#00756D","#28649B","#D39A33","#906DB3","#AA4762","#7AC2BA",
             "#9AA22D","#7B523B","#ADBCC8","#E96339","#E1E7EB")
start("01_composition", 9)
layout(matrix(1:2, 2), heights = c(3,1))
par(mar = c(4,16,3,2))
barplot(t(plotmat[rev(seq_len(nrow(m))),]), horiz = TRUE, names.arg = rev(labs),
        col = palette, border = NA, xlim = c(0,100), xaxs = "i", cex.names = .87,
        main = "Bacterial composition by host", xlab = "Share of retained reads (%)")
par(mar = rep(0,4))
plot.new()
legend("center", legend = colnames(plotmat), fill = palette, ncol = 2, bty = "n", cex = .92)
dev.off()

# Label points by ID. The two project colours also distinguish host groups.
start("02_nmds")
par(mar = c(5,5,4,2))
plot(ord$MDS1, ord$MDS2, asp = 1, type = "n", xlab = "NMDS 1", ylab = "NMDS 2",
     xlim = extendrange(ord$MDS1, f = .12), ylim = extendrange(ord$MDS2, f = .18),
     main = sprintf("Bray-Curtis ordination   |   Stress %.4f", ord$stress[1]))
grid(col = "#DFE7EA")
points(ord$MDS1, ord$MDS2, pch = 21, bg = colour, col = "white", cex = 2.9)
text(ord$MDS1, ord$MDS2, sprintf("%02d", s$ID), col = "white", cex = .78, font = 2)
legend("topleft", legend = unique(s$project), col = unique(colour), pch = 16, bty = "n")
dev.off()

# Both panels show branching order only. Branch lengths have no common scale.
host <- read.tree("data/host.nwk")
row <- subset(trees, trim == "20" & mode == "counts" & method == "ward.D2" & excluded == "")
stopifnot(nrow(row) == 1)
community <- read.tree(text = row$tree)
start("03_trees")
par(mfrow = c(1,2), mar = c(1,1,4,1))
panel <- function(tr, title) {
  ids <- as.integer(tr$tip.label)
  tr$tip.label <- labs[ids]
  plot(tr, use.edge.length = FALSE, tip.color = colour[ids], edge.width = 2,
       edge.color = "#455F70", label.offset = .12, cex = .82, no.margin = FALSE)
  title(main = title)
}
panel(host, "Host reference topology")
panel(community, "Bacterial community clustering")
dev.off()

# Include a compact text entry point for readers who do not open CSVs first.
summary_table <- read.csv("report/summary.csv")
primary <- subset(tests, scenario == "20_counts_ward.D2")
stopifnot(nrow(primary) == 1)
writeLines(c("# Community analysis", "",
             sprintf("Reverse trim %d nt: %d retained reads, %d taxonomic units.",
                     summary_table$trim, summary_table$reads, summary_table$units), "",
             sprintf("Baseline NMDS stress: %.5f.", ord$stress[1]),
             sprintf("Within-project CID: %.6f. Inclusive lower-tail p = %.6f (%d assignments).",
                     primary$CID, primary$p_lower, primary$assignments), "",
             "Project and host group coincide. The comparison cannot isolate a host effect.",
             "See tests.csv for sensitivity analyses and session.txt for the input route."),
           "report/summary.md")
