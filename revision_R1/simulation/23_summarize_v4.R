## ============================================================
##  23_summarize_v4.R — Scenarios 1–3 and Scenario 4 (S5) in one table
##  Usage: Rscript 23_summarize_v4.R            (local, from code/)
##  Needs: results/v4_raw/ (server layout: results/{v3,v3b,v4},
##         data/psdifflist.RData), N = 1,000 only
##  Sources per scenario
##    S1–S3: v3 (v3 methods) + v3b (IPW_DR, OW_DR)
##    S5   : v4 (all methods in one file)
##  RawPw / T1 / AdjPw (definitions identical to 10_summarize_v3.R),
##  all taxa / top 20 taxa by psdifflist.
##  Output: results/v4_summary/summary_v4_long.csv,
##          summary_v4_key_{RawPw,T1,AdjPw}.csv, summary_v4.txt (console copy)
## ============================================================
base_dir <- "../results/v4_raw"
out_dir  <- "../results/v4_summary"
dir.create(out_dir, showWarnings = FALSE)
load(file.path(base_dir, "data", "psdifflist.RData"))
N <- 1000

# power files: v4 carries an h2 suffix (_b0.01), v3/v3b do not; REP50 test files ignored
pick_file <- function(src, mode, rate, sc, b = 0.01) {
  dir <- file.path(base_dir, "results", src, if (mode == "t1") "T1" else "Power")
  rep <- if (mode == "t1") 2000 else 1000
  sfx <- if (mode == "power" && src == "v4") sprintf("_b%g", b) else ""
  f <- file.path(dir, sprintf("NSAMP%d_REP%d_RATE%.1f_%s%s.RData", N, rep, rate, sc, sfx))
  if (file.exists(f)) f else NULL
}
load_mat <- function(f) { e <- new.env(); load(f, envir = e); e$pvalues[[length(e$pvalues)]] }

psd   <- psdifflist[[1]]                       # N = 1000
dimm  <- length(psd)
top20 <- order(psd, decreasing = TRUE)[1:20]
taxon_of <- function(m) (seq_len(nrow(m)) - 1) %% dimm + 1

summarise_src <- function(pw, t1, sc, rate, src) {
  rows <- list()
  for (s in grep("^sig_", colnames(pw), value = TRUE)) {
    meth <- sub("^sig_", "", s)
    p  <- pw[, s]; p[is.na(p)] <- 1
    p0 <- if (!is.null(t1) && s %in% colnames(t1)) { x <- t1[, s]; x[is.na(x)] <- 1; x } else NULL
    for (ss in c("all", "top20")) {
      keep  <- if (ss == "all") rep(TRUE, length(p)) else taxon_of(pw) %in% top20
      keep0 <- if (is.null(p0)) NULL else if (ss == "all") rep(TRUE, length(p0)) else taxon_of(t1) %in% top20
      thr   <- if (is.null(p0)) NA else quantile(p0[keep0], 0.05, names = FALSE)
      rows[[length(rows) + 1]] <- data.frame(
        N = N, scenario = sc, rate = rate, subset = ss, method = meth, source = src,
        RawPw = mean(p[keep] < 0.05),
        T1    = if (is.null(p0)) NA else mean(p0[keep0] < 0.05),
        AdjPw = if (is.na(thr)) NA else mean(p[keep] < thr),
        na_rate    = mean(is.na(pw[keep, sub("^sig_", "coef_", s)])),
        na_rate_t1 = if (is.null(p0)) NA else mean(is.na(t1[keep0, sub("^sig_", "coef_", s)])))
    }
  }
  do.call(rbind, rows)
}

rows <- list()
for (sc in c("S1", "S2", "S3", "S5")) for (rate in c(0.1, 0.2, 0.3)) {
  if (sc == "S5") {
    fp <- pick_file("v4", "power", rate, sc); ft <- pick_file("v4", "t1", rate, sc)
    if (is.null(fp)) { message("  [MISSING] v4 ", sc, " ", rate); next }
    rows[[length(rows) + 1]] <- summarise_src(load_mat(fp), if (is.null(ft)) NULL else load_mat(ft), sc, rate, "v4")
    next
  }
  pw  <- load_mat(pick_file("v3", "power", rate, sc)); t1 <- load_mat(pick_file("v3", "t1", rate, sc))
  rows[[length(rows) + 1]] <- summarise_src(pw, t1, sc, rate, "v3")

  pwb <- load_mat(pick_file("v3b", "power", rate, sc)); t1b <- load_mat(pick_file("v3b", "t1", rate, sc))
  pwb <- pwb[, grep("_(IPW_DR|OW_DR)$", colnames(pwb)), drop = FALSE]
  t1b <- t1b[, grep("_(IPW_DR|OW_DR)$", colnames(t1b)), drop = FALSE]
  rows[[length(rows) + 1]] <- summarise_src(pwb, t1b, sc, rate, "v3b")
  rm(pw, t1, pwb, t1b); gc()
}
long <- do.call(rbind, rows)
write.csv(long, file.path(out_dir, "summary_v4_long.csv"), row.names = FALSE)

key <- c("LR_unadj", "LR_PS", "LR_Combat", "LR_PSspline", "IPW", "OW", "IPW_DR", "OW_DR",
         "wrep_nocal_ind", "wrep_cal0.3_ind", "wrep_nocal_ex", "wrep_cal0.3_ex")
sink(file.path(out_dir, "summary_v4.txt"), split = TRUE)
cat("23_summarize_v4.R |", format(Sys.time()), "| N = 1000 | power h2 = 0.01\n")
for (val in c("RawPw", "T1", "AdjPw")) {
  d <- long[long$method %in% key, c("subset", "scenario", "N", "rate", "method", val)]
  w <- reshape(d, idvar = c("subset", "scenario", "N", "rate"), timevar = "method", direction = "wide")
  names(w) <- sub(paste0("^", val, "\\."), "", names(w))
  w <- w[, c("subset", "scenario", "N", "rate", intersect(key, names(w)))]
  w <- w[order(w$subset, w$scenario, w$rate), ]
  write.csv(w, file.path(out_dir, sprintf("summary_v4_key_%s.csv", val)), row.names = FALSE)
  cat(sprintf("\n==================== %s ====================\n", val))
  num <- sapply(w, is.numeric); w[num & !names(w) %in% c("N", "rate")] <- round(w[num & !names(w) %in% c("N", "rate")], 3)
  print(w[, names(w) != "N"], row.names = FALSE)
}
cat("max NA rate (power / T1) across methods:", round(max(long$na_rate), 4), "/",
    round(max(long$na_rate_t1, na.rm = TRUE), 4), "\n")
na_hi <- unique(long[(long$na_rate > 0.01 | (!is.na(long$na_rate_t1) & long$na_rate_t1 > 0.01)) & long$subset == "all",
                     c("scenario", "rate", "method", "na_rate", "na_rate_t1")])
if (nrow(na_hi)) { cat("methods with NA rate > 1%:\n"); print(na_hi, row.names = FALSE) }
sink()
