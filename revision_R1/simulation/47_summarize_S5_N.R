## ============================================================
##  47_summarize_S5_N.R — manuscript Scenario 4 (internal S5) at N = 1,000 / 500 / 200
##  Run: 08_Sim_v4_server.R --mode t1|power --nsamp 500|200
##  Copy server results/v4/{T1,Power}/NSAMP{500,200}_*_S5*.RData into
##  results/v4_raw/results/v4/{T1,Power}/ (next to the N = 1,000 files) and logs to v4_raw/logs/.
##  Definitions identical to 23_summarize_v4.R / 10_summarize_v3.R (NA p -> 1; AdjPw threshold = 5% quantile
##  of the same method's null p in the same subset; top 20 by psdifflist of that N).
##  N = 1,000 is recomputed as a check: must equal summary_v4_long.csv (S5) exactly.
##  Missing files are skipped with a message (so the script can be run before the server results arrive).
##  Output (new): results/v4_summary/summary_v4N_S5_long.csv, summary_v4N_S5.txt
##  Usage (from code/): & "C:\R\R-4.3.1\bin\Rscript.exe" 47_summarize_S5_N.R
##  Then: python code/44_stables_R3.py (from the project root) fills the N = 500/200 columns of STables 9–10.
## ============================================================
base_dir <- "../results/v4_raw"
out_dir  <- "../results/v4_summary"
load(file.path(base_dir, "data", "psdifflist.RData"))
norder <- c("1000" = 1, "500" = 2, "200" = 3)
load_mat <- function(f) { e <- new.env(); load(f, envir = e); e$pvalues[[length(e$pvalues)]] }
fpath <- function(N, mode, rate) file.path(base_dir, "results", "v4", if (mode == "t1") "T1" else "Power",
  sprintf("NSAMP%d_REP%d_RATE%.1f_S5%s.RData", N, if (mode == "t1") 2000 else 1000, rate,
          if (mode == "t1") "" else "_b0.01"))

rows <- list()
for (N in c(1000, 500, 200)) {
  psd <- psdifflist[[norder[as.character(N)]]]; dimm <- length(psd)
  top20 <- order(psd, decreasing = TRUE)[1:20]
  taxon_of <- function(m) (seq_len(nrow(m)) - 1) %% dimm + 1
  for (rate in c(0.1, 0.2, 0.3)) {
    fp <- fpath(N, "power", rate); ft <- fpath(N, "t1", rate)
    if (!file.exists(fp) || !file.exists(ft)) { message(sprintf("  [MISSING] N=%d rate=%.1f", N, rate)); next }
    pw <- load_mat(fp); t1 <- load_mat(ft)
    stopifnot(nrow(pw) %% dimm == 0, nrow(t1) %% dimm == 0)
    for (s in grep("^sig_", colnames(pw), value = TRUE)) {
      if (!s %in% colnames(t1)) next
      p <- pw[, s]; p[is.na(p)] <- 1; p0 <- t1[, s]; p0[is.na(p0)] <- 1
      for (ss in c("all", "top20")) {
        keep  <- if (ss == "all") rep(TRUE, length(p))  else taxon_of(pw) %in% top20
        keep0 <- if (ss == "all") rep(TRUE, length(p0)) else taxon_of(t1) %in% top20
        thr <- quantile(p0[keep0], 0.05, names = FALSE)
        rows[[length(rows) + 1]] <- data.frame(N = N, scenario = "S5", rate = rate, subset = ss,
          method = sub("^sig_", "", s), RawPw = mean(p[keep] < 0.05), T1 = mean(p0[keep0] < 0.05),
          AdjPw = mean(p[keep] < thr), na_rate = mean(is.na(pw[keep, sub("^sig_", "coef_", s)])),
          na_rate_t1 = mean(is.na(t1[keep0, sub("^sig_", "coef_", s)])))
      }
    }
    rm(pw, t1); gc()
  }
}
L <- do.call(rbind, rows)

## check N = 1,000 against summary_v4_long.csv
ref <- read.csv(file.path(out_dir, "summary_v4_long.csv"))
ref <- ref[ref$scenario == "S5", c("N", "rate", "subset", "method", "T1", "AdjPw")]
m <- merge(L[L$N == 1000, c("N", "rate", "subset", "method", "T1", "AdjPw")], ref,
           by = c("N", "rate", "subset", "method"), suffixes = c("", ".ref"))
chk <- max(abs(m$T1 - m$T1.ref), abs(m$AdjPw - m$AdjPw.ref))
message(sprintf("N = 1000 check vs summary_v4_long.csv: %d rows, max |diff| = %.2e %s",
                nrow(m), chk, if (chk < 1e-12) "(OK)" else "(MISMATCH)"))
stopifnot(chk < 1e-12)

write.csv(L, file.path(out_dir, "summary_v4N_S5_long.csv"), row.names = FALSE)
key <- c("LR_PS", "LR_Combat", "LR_PSspline", "IPW_DR", "OW_DR", "wrep_nocal_ex", "wrep_cal0.3_ex", "wrep_cal0.3_ind")
sink(file.path(out_dir, "summary_v4N_S5.txt"), split = TRUE)
cat("47_summarize_S5_N.R |", format(Sys.time()), "| Scenario 4 (S5) by N, h2 = 0.01\n")
for (val in c("T1", "AdjPw")) {
  d <- L[L$method %in% key, c("subset", "N", "rate", "method", val)]
  w <- reshape(d, idvar = c("subset", "N", "rate"), timevar = "method", direction = "wide")
  names(w) <- sub(paste0("^", val, "\\."), "", names(w))
  w <- w[order(w$subset, -w$N, w$rate), c("subset", "N", "rate", intersect(key, names(w)))]
  if (val == "AdjPw") {
    w$MO_vs_LRPS <- w$wrep_cal0.3_ind / w$LR_PS; w$MO_vs_spline <- w$wrep_cal0.3_ind / w$LR_PSspline
    w$MO_vs_nocal <- w$wrep_cal0.3_ex / w$wrep_nocal_ex
  }
  cat(sprintf("\n==== %s ====\n", val)); num <- sapply(w, is.numeric)
  w[num & !names(w) %in% c("N", "rate")] <- round(w[num & !names(w) %in% c("N", "rate")], 3)
  print(w, row.names = FALSE)
}
cat(sprintf("\nmax NA rate power / T1: %.4f / %.4f\n", max(L$na_rate), max(L$na_rate_t1)))
sink()
