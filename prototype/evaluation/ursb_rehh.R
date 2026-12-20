# The rehh reference point of research.md 3.31 (prototype/evaluation/ursb.py
# rehh): rehh 3.2.3's scan_hh on one replicate's VCF, phased and with phased =
# FALSE (rows 2i - 1 and 2i one individual), the first N_A samples against the
# rest, on houki's XP panel (sites monomorphic in both populations dropped),
# with houki's gap rules (scalegap 20 kb, maxgap 200 kb). Writes pos and
# ln(INES1 / INES2) of each rule where both INES are positive and finite.
#
#   Rscript ursb_rehh.R IN.vcf N_A OUT.tsv
suppressMessages(library(rehh))
args <- commandArgs(TRUE)
lines <- readLines(args[1])
na <- as.integer(args[2])
body <- strsplit(grep("^#", lines, value = TRUE, invert = TRUE), "\t")
pos <- as.numeric(sapply(body, `[`, 2))
g <- do.call(cbind, lapply(body, function(x) {
  as.integer(unlist(strsplit(x[-(1:9)], "|", fixed = TRUE)))
}))
stopifnot(all(g %in% 0:1), nrow(g) %% 2 == 0, na %% 2 == 0)
poly <- colSums(g) %% nrow(g) != 0
g <- g[, poly, drop = FALSE]; pos <- pos[poly]
hh <- function(rows) {
  h <- g[rows, , drop = FALSE]
  rownames(h) <- paste0("h", rows); colnames(h) <- paste0("m", seq_along(pos))
  new("haplohh", chr.name = "1", positions = setNames(pos, colnames(h)), haplo = h)
}
pops <- list(hh(1:na), hh((na + 1):nrow(g)))
rsb <- function(phased) {
  ines <- sapply(pops, function(p) {
    s <- scan_hh(p, polarized = FALSE, phased = phased, scalegap = 20000, maxgap = 200000)
    stopifnot(identical(s$POSITION, pos))
    s$INES
  })
  ok <- is.finite(ines[, 1]) & is.finite(ines[, 2]) & ines[, 1] > 0 & ines[, 2] > 0
  ifelse(ok, log(ines[, 1] / ines[, 2]), NA)
}
out <- data.frame(pos = as.integer(pos), phased = rsb(TRUE), unphased = rsb(FALSE))
write.table(out, args[3], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
