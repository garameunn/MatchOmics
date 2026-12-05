## ============================================================
##  52_summarize_S5_cs_T1_byN.R — Scenario 4 (S5), type-1 error by N and confounding share
##  Extends the T1 part of 43_summarize_S5_cs_curve_ind.R (N = 1,000) to N = 500 and 200.
##  Needs: v4_raw/results/v4/T1/NSAMP<N>_REP2000_RATE<r>_S5.RData            (share 0.1)
##         v6_raw/full/T1/NSAMP<N>_REP2000_RATE<r>_S5_cs{0.2,0.3,0.5}.RData  (N = 500/200)
##  Output (new): v6_summary/summary_S5_cs_T1_byN.csv; missing files are skipped and listed.
##  Checks: N = 1,000 must equal summary_S5_cs_curve_ind.csv, share 0.1 must equal v4_summary/summary_v4N_S5_long.csv.
##  Usage (from code/): & "C:\R\R-4.3.1\bin\Rscript.exe" 52_summarize_S5_cs_T1_byN.R ; then python code/53_stable9_byN.py (project root)
## ============================================================
root <- "../results"
load(file.path(root, "v4_raw", "data", "psdifflist.RData"))
norder <- c("1000" = 1, "500" = 2, "200" = 3)
METH <- c(LR_PSspline = "LR-PSspline", wrep_cal0.3_ind = "MatchOmics-0.3-ind", wrep_cal0.3_ex = "MatchOmics-0.3")
load_mat <- function(f) { e <- new.env(); load(f, envir = e); e$pvalues[[length(e$pvalues)]] }
rows <- list(); missing <- character(0)
for (N in c(1000, 500, 200)) {
  psd <- psdifflist[[norder[as.character(N)]]]; dimm <- length(psd)
  top20 <- order(psd, decreasing = TRUE)[1:20]
  for (cs in c(0.1, 0.2, 0.3, 0.5)) for (rate in c(0.1, 0.2, 0.3)) {
    tag <- sprintf("NSAMP%d_REP2000_RATE%.1f_S5", N, rate)
    f <- if (cs == 0.1) file.path(root, "v4_raw/results/v4/T1", paste0(tag, ".RData")) else
      file.path(root, "v6_raw/full/T1", sprintf("%s_cs%g.RData", tag, cs))
    if (!file.exists(f)) { missing <- c(missing, basename(f)); next }
    m <- load_mat(f); stopifnot(nrow(m) == 2000 * dimm)
    tx <- (seq_len(nrow(m)) - 1) %% dimm + 1
    for (k in names(METH)) for (ss in c("all", "top20")) {
      p <- m[if (ss == "all") TRUE else tx %in% top20, paste0("sig_", k)]
      na <- mean(is.na(p)); p[is.na(p)] <- 1
      rows[[length(rows) + 1]] <- data.frame(N = N, cs = cs, rate = rate, subset = ss, method = METH[[k]],
                                             T1 = mean(p < 0.05), na_t1 = na)
    }
  }
}
L <- do.call(rbind, rows)
chk <- function(ref, by) {
  x <- merge(L, ref, by = by, suffixes = c("", ".ref")); d <- max(abs(x$T1 - x$T1.ref))
  message(sprintf("  check: %d rows, max |diff| = %.1e", nrow(x), d)); stopifnot(nrow(x) > 0, d < 1e-12)
}
r1 <- read.csv(file.path(root, "v6_summary/summary_S5_cs_curve_ind.csv")); r1$N <- 1000
chk(r1[, c("N", "cs", "rate", "subset", "method", "T1")], c("N", "cs", "rate", "subset", "method"))
r2 <- read.csv(file.path(root, "v4_summary/summary_v4N_S5_long.csv")); r2 <- r2[r2$method %in% names(METH), ]
r2$method <- METH[r2$method]; r2$cs <- 0.1
chk(r2[, c("N", "cs", "rate", "subset", "method", "T1")], c("N", "cs", "rate", "subset", "method"))
write.csv(L, file.path(root, "v6_summary/summary_S5_cs_T1_byN.csv"), row.names = FALSE)
w <- reshape(L[L$method != "MatchOmics-0.3-ind", -7], idvar = c("N", "subset", "cs", "rate"), timevar = "method", direction = "wide")
print(format(w[order(-w$N, w$subset, w$rate, w$cs), ], digits = 3), row.names = FALSE)
message(sprintf("max NA share %.3f; missing files: %d", max(L$na_t1), length(missing)))
if (length(missing)) message(paste("  ", missing, collapse = "\n"))
