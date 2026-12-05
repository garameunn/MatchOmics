## ============================================================
##  43_summarize_S5_cs_curve_ind.R — Scenario 4 (S5) by confounding share, N = 1,000
##  LR-PSspline vs MatchOmics-0.3 (LR-PS for reference) at conf_share
##  0.1 (08_Sim_v4_server.R), 0.2, 0.3, 0.5 (36_Sim_v6_server.R; same data / seeds otherwise).
##  Usage: Rscript 43_summarize_S5_cs_curve_ind.R   (local, from code/). Figures in the paper use the IND curve (R1 convention).
##  Needs: v4_raw/results/v4/{T1,Power}/*_S5[_b0.01].RData        (cs 0.1)
##         v6_raw/full/{T1,Power}/*_S5_cs{0.2,0.3,0.5}[_b0.01].RData
##         v4_raw/data/psdifflist.RData (top 20 taxa)
##  Definitions as 23_summarize_v4.R (NA p -> not rejected; AdjPw threshold
##  = 5% quantile of the same method's null p values, same subset).
##  Output: v6_summary/summary_S5_cs_curve_ind.csv, summary_S5_cs_curve_ind.txt
## ============================================================
root    <- "../results"
out_dir <- file.path(root, "v6_summary")
dir.create(out_dir, showWarnings = FALSE)
load(file.path(root, "v4_raw", "data", "psdifflist.RData"))
psd   <- psdifflist[[1]]; dimm <- length(psd)
top20 <- order(psd, decreasing = TRUE)[1:20]
taxon_of <- function(m) (seq_len(nrow(m)) - 1) %% dimm + 1
METH <- c(LR_PS = "LR-PS", LR_PSspline = "LR-PSspline", wrep_cal0.3_ex = "MatchOmics-0.3", wrep_cal0.3_ind = "MatchOmics-0.3-ind")

load_mat <- function(f) {
  if (!file.exists(f)) stop("missing: ", f)
  e <- new.env(); load(f, envir = e); e$pvalues[[length(e$pvalues)]]
}
path_of <- function(cs, rate, mode) {
  if (cs == 0.1) {
    d <- file.path(root, "v4_raw", "results", "v4", if (mode == "t1") "T1" else "Power")
    tag <- "S5"
  } else {
    d <- file.path(root, "v6_raw", "full", if (mode == "t1") "T1" else "Power")
    tag <- sprintf("S5_cs%g", cs)
  }
  file.path(d, sprintf("NSAMP1000_REP%d_RATE%.1f_%s%s.RData", if (mode == "t1") 2000 else 1000,
                       rate, tag, if (mode == "t1") "" else "_b0.01"))
}

rows <- list()
for (cs in c(0.1, 0.2, 0.3, 0.5)) for (rate in c(0.1, 0.2, 0.3)) {
  t1 <- load_mat(path_of(cs, rate, "t1")); pw <- load_mat(path_of(cs, rate, "power"))
  for (meth in names(METH)) for (ss in c("all", "top20")) {
    s  <- paste0("sig_", meth)
    k0 <- if (ss == "all") rep(TRUE, nrow(t1)) else taxon_of(t1) %in% top20
    k1 <- if (ss == "all") rep(TRUE, nrow(pw)) else taxon_of(pw) %in% top20
    p0 <- t1[k0, s]; na0 <- mean(is.na(p0)); p0[is.na(p0)] <- 1
    p  <- pw[k1, s]; na1 <- mean(is.na(p));  p[is.na(p)]  <- 1
    thr <- quantile(p0, 0.05, names = FALSE)
    rows[[length(rows) + 1]] <- data.frame(cs = cs, rate = rate, subset = ss, method = METH[[meth]],
      T1 = mean(p0 < 0.05), RawPw = mean(p < 0.05), AdjPw = mean(p < thr), na_t1 = na0, na_pw = na1)
  }
}
L <- do.call(rbind, rows)
write.csv(L, file.path(out_dir, "summary_S5_cs_curve_ind.csv"), row.names = FALSE)

w <- function(col) {
  x <- reshape(L[, c("cs", "rate", "subset", "method", col)], idvar = c("subset", "rate", "cs"),
               timevar = "method", direction = "wide")
  names(x) <- sub(paste0("^", col, "\\."), "", names(x))
  x[order(x$subset, x$rate, x$cs), ]
}
sink(file.path(out_dir, "summary_S5_cs_curve_ind.txt"), split = TRUE)
cat("43_summarize_S5_cs_curve_ind.R |", format(Sys.time()), "| S5, N = 1000; cs = share of liability variance due to the confounder\n")
cat("cs 0.1 = 08_Sim_v4_server.R (main S5); cs 0.2/0.3/0.5 = 36_Sim_v6_server.R. MC SE of T1: all ~0.0006, top 20 ~0.0011\n")
t1 <- w("T1"); t1$`spline - MatchOmics` <- t1$`LR-PSspline` - t1$`MatchOmics-0.3`
cat("\n==== T1 ====\n"); print(format(t1, digits = 3), row.names = FALSE)
ap <- w("AdjPw"); ap$`MatchOmics/spline` <- ap$`MatchOmics-0.3` / ap$`LR-PSspline`
cat("\n==== AdjPw (h2 = 0.01) ====\n"); print(format(ap, digits = 3), row.names = FALSE)
rp <- w("RawPw")
cat("\n==== RawPw ====\n"); print(format(rp, digits = 3), row.names = FALSE)
cat(sprintf("\nmax NA share: T1 %.3f, power %.3f\n", max(L$na_t1), max(L$na_pw)))
sink()
