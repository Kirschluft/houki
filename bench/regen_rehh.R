# The rehh reference of Rsb in tests/fixtures (tests/fixtures/README.md):
# rehh's scan_hh on tiny.vcf, the first 10 samples against
# the last 10 (the XP split of the selscan references), given houki's
# sites: all but those monomorphic in both populations, which rehh would
# keep as markers. Three cases, houki's options for each in tests/concordance.rs:
#   off    scan_hh's defaults: no gap rules, loci reaching the border NA
#   gaps   scalegap 2000, maxgap 5000 (small enough to act on tiny's gaps)
#   trunc  off, with discard_integration_at_border = FALSE
# Writes case, pos, ines1, ines2 (bp) of the loci where both INES are
# positive and finite, the loci rehh's ines2rsb gives a finite Rsb, then
# ines2rsb's RSB (standardised by median and SD) and LOGPVALUE (two-sided).
#
#   Rscript bench/regen_rehh.R tests/fixtures/tiny.vcf OUT.tsv.gz
suppressMessages(library(rehh))
args <- commandArgs(TRUE)
lines <- readLines(args[1])
header <- strsplit(grep("^#CHROM", lines, value = TRUE), "\t")[[1]]
body <- strsplit(grep("^#", lines, value = TRUE, invert = TRUE), "\t")
pos <- as.numeric(sapply(body, `[`, 2))
samples <- header[-(1:9)]
stopifnot(length(samples) == 20)
# hap x marker: sample i's two haplotypes are rows 2i - 1 and 2i
g <- do.call(cbind, lapply(body, function(x) {
  as.integer(unlist(strsplit(x[-(1:9)], "|", fixed = TRUE)))
}))
stopifnot(nrow(g) == 40, all(g %in% 0:1))
# houki's XP panel: sites monomorphic in both populations are dropped
poly <- colSums(g) %% 40 != 0
g <- g[, poly]; pos <- pos[poly]
hh <- function(rows) {
  h <- g[rows, , drop = FALSE]
  rownames(h) <- paste0("h", rows); colnames(h) <- paste0("m", seq_along(pos))
  new("haplohh", chr.name = "1", positions = setNames(pos, colnames(h)), haplo = h)
}
pops <- list(hh(1:20), hh(21:40))
out <- gzfile(args[2], "w")
writeLines("case\tpos\tines1\tines2\trsb\tlogp", out)
for (case in c("off", "gaps", "trunc")) {
  ines <- sapply(pops, function(p) {
    s <- switch(case,
      off = scan_hh(p, polarized = FALSE),
      gaps = scan_hh(p, polarized = FALSE, scalegap = 2000, maxgap = 5000),
      trunc = scan_hh(p, polarized = FALSE, discard_integration_at_border = FALSE))
    stopifnot(identical(s$POSITION, pos))
    s$INES
  })
  ok <- is.finite(ines[, 1]) & is.finite(ines[, 2]) & ines[, 1] > 0 & ines[, 2] > 0
  scan <- function(i) data.frame(CHR = "1", POSITION = pos, INES = ines[, i])
  rsb <- ines2rsb(scan(1), scan(2), "A", "B", verbose = FALSE)
  stopifnot(identical(rsb$POSITION, pos), identical(is.finite(rsb[[3]]), ok))
  writeLines(sprintf("%s\t%d\t%.10g\t%.10g\t%.10g\t%.10g", case, as.integer(pos[ok]),
                     ines[ok, 1], ines[ok, 2], rsb[[3]][ok], rsb[[4]][ok]), out)
  message(sprintf("regen_rehh: %s, %d of %d loci", case, sum(ok), length(pos)))
}
close(out)
