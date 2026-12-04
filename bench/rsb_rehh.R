# rehh's side of bench/rsb_rehh.py: scan_hh on each population of a panel
# written by that script, for the given gap settings.
#
#   Rscript bench/rsb_rehh.R HAPS.tsv OUT.tsv THREADS [SCALEGAP MAXGAP]
#
# HAPS.tsv: the number of haplotypes of the first population, then one line
# per site: pos, a tab, its haplotypes as a string of 0 and 1 (the first
# population's first). OUT.tsv: pos, ines1, ines2 (bp; NA as rehh gives it).
suppressMessages(library(rehh))
a <- commandArgs(TRUE)
threads <- as.integer(a[3])
lines <- readLines(a[1])
split <- as.integer(lines[1])
tab <- regexpr("\t", lines[-1], fixed = TRUE)
pos <- as.numeric(substr(lines[-1], 1, tab - 1))
haps <- substring(lines[-1], tab + 1)
rm(lines)
m <- nchar(haps[1])
g <- vapply(haps, function(x) as.integer(charToRaw(x)) - 48L, integer(m), USE.NAMES = FALSE)
rm(haps)
stopifnot(all(g %in% 0:1))
hh <- function(rows) {
  h <- g[rows, , drop = FALSE]  # haplotype x site
  rownames(h) <- paste0("h", rows); colnames(h) <- paste0("m", seq_along(pos))
  new("haplohh", chr.name = "1", positions = setNames(pos, colnames(h)), haplo = h)
}
ines <- sapply(list(1:split, (split + 1):m), function(rows) {
  p <- hh(rows)
  t0 <- proc.time()[["elapsed"]]
  s <- if (length(a) >= 5) {
    scan_hh(p, polarized = FALSE, scalegap = as.numeric(a[4]), maxgap = as.numeric(a[5]),
            threads = threads)
  } else {
    scan_hh(p, polarized = FALSE, threads = threads)
  }
  message(sprintf("rsb_rehh.R: %d haplotypes, %d sites, scan_hh %.0f s",
                  length(rows), length(pos), proc.time()[["elapsed"]] - t0))
  stopifnot(identical(s$POSITION, pos))
  s$INES
})
write.table(data.frame(pos = as.integer(pos), ines1 = ines[, 1], ines2 = ines[, 2]), a[2],
            sep = "\t", quote = FALSE, row.names = FALSE)
