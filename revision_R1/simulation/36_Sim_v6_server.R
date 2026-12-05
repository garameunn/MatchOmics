## ============================================================
##  36_Sim_v6_server.R — Scenario 4 (S5) with stronger confounding
##  Engine: 02_generator_v4.R (sources 02_generator_v3.R, unchanged)
##
##  --cs sets conf_share, the share of the non-marker liability variance
##  explained by the confounder (0.1 = main Scenario 4 run of
##  08_Sim_v4_server.R); tag suffix _cs<cs> when != 0.1.
##  Same data as 08_Sim_v4_server.R: per (rep, taxon) the same seed,
##  x1/eps and b2 rule; every method incl. the MatchOmics GEE.
##
##  Output: results/v6/full/{T1,Power}/NSAMP<N>_REP<rep>_RATE<r>_S5_cs<cs>[_b<h2>].RData
##          (pvalues = list over b of matrix, row = (rep-1)*dimm + taxon)
##
##  Usage (from code/, R 4.4):
##    R=/usr/local/R-4.4/bin/Rscript
##    $R 36_Sim_v6_server.R --test
##    $R 36_Sim_v6_server.R --mode t1 --cs 0.2,0.3,0.5 --nsamp 1000,500,200 --cores 20
##  Options: --nsamp (1000) --rate (0.1,0.2,0.3) --rep (t1 2000 / power 1000)
##           --b (0.01) --cs (0.2,0.3,0.5) --cores (6)
## ============================================================

options(warn = -1)
args <- commandArgs(trailingOnly = TRUE)
TEST_MODE <- "--test" %in% args

get_arg <- function(name, default = NULL, num = FALSE) {
  i <- which(args == name)
  if (length(i) == 0 || length(args) <= i) return(default)
  v <- strsplit(args[i + 1], ",")[[1]]
  if (num) as.numeric(v) else v
}

mode       <- get_arg("--mode", "t1")
mc_cores   <- if (TEST_MODE) 1L else as.integer(get_arg("--cores", 6, num = TRUE))
scenarios  <- "S5"
nsamchar   <- get_arg("--nsamp", 1000, num = TRUE)
rates      <- get_arg("--rate", c(0.1, 0.2, 0.3), num = TRUE)
b_levels   <- if (mode == "t1") 0 else get_arg("--b", 0.01, num = TRUE)
rep_n      <- as.integer(get_arg("--rep", if (mode == "t1") 2000 else 1000, num = TRUE))
css        <- get_arg("--cs", c(0.2, 0.3, 0.5), num = TRUE)
dimm_max   <- NULL
cal_names  <- c("nocal", "cal0.3", "cal0.2", "cal0.1", "cal0.05")   # = v3 cache
cache_tag  <- paste(cal_names, collapse = "-")

if (TEST_MODE) {
  mode <- "power"; nsamchar <- 200; rates <- 0.2; b_levels <- c(0, 0.01)
  rep_n <- 2L; dimm_max <- 3L; css <- c(0.1, 0.3)
}

# ── paths ──────────────────────────────────────────
base_dir  <- "/path/to/Matching2026"
code_dir  <- file.path(base_dir, "code")
data_dir  <- file.path(base_dir, "data")
cache_dir <- file.path(base_dir, "results", "v3", "match_cache")

source(file.path(code_dir, "00_library_setup.R"))
source(file.path(code_dir, "02_generator_v4.R"))

stopifnot(mode %in% c("t1", "power"), all(css > 0 & css < 1))

res_dir <- file.path(base_dir, "results", "v6", "full", if (mode == "t1") "T1" else "Power")
if (TEST_MODE) res_dir <- file.path(base_dir, "results", "v6", "TEST")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

runs <- data.frame(scenario = "S5", cs = css,
                   tag = paste0("S5", ifelse(css != 0.1, sprintf("_cs%g", css), "")))

message(sprintf("v6 | mode=%s | N=%s | %s | rate=%s | b=%s | rep=%d | cores=%d",
                mode, paste(nsamchar, collapse = ","), paste(runs$tag, collapse = ","),
                paste(rates, collapse = ","), paste(b_levels, collapse = ","), rep_n, mc_cores))

load(file.path(data_dir, "otulist.RData"))
load(file.path(data_dir, "indiclist.RData"))
load(file.path(data_dir, "seed.RData"))
bat.dat <- read.csv(file.path(data_dir, "batchinfo_full.csv"), header = TRUE)
omics   <- "Metagenomics"

mc_apply <- function(X, FUN) {
  if (mc_cores == 1L) lapply(X, FUN)
  else parallel::mclapply(X, FUN, mc.cores = mc_cores, mc.preschedule = TRUE)
}

# ════════════════════════════════════════════════════════════
for (nsamp in nsamchar) {
  targetnum <- which(c(1000, 500, 200) == nsamp)
  otutable  <- otulist[[targetnum]]
  indicator <- indiclist[[targetnum]]
  lbs       <- otulist[[4]][seq_len(nsamp)]
  trsftable <- trnsf(dt = otutable, omics = omics, lb.size = lbs)
  ids       <- colnames(trsftable)
  dimm      <- if (!is.null(dimm_max)) min(dimm_max, nrow(otutable)) else nrow(otutable)

  if (is.null(rownames(indicator)) || all(rownames(indicator) == as.character(seq_len(nrow(indicator))))) {
    rownames(indicator) <- ids
  } else if (!identical(rownames(indicator), ids)) {
    indicator <- indicator[ids, , drop = FALSE]
  }
  if (length(seeds) < dimm * rep_n) stop("seed vector shorter than dimm * rep_n")

  batord    <- match(ids, bat.dat[, 1])
  cmbatable <- sva::ComBat(trsftable, batch = as.character(bat.dat[batord, ]$Batch),
                           par.prior = TRUE, prior.plots = FALSE)

  cache_file <- file.path(cache_dir, sprintf("match_N%d_%s.rds", nsamp, cache_tag))
  if (!file.exists(cache_file)) stop("matching cache not found: ", cache_file)
  mcache <- readRDS(cache_file)
  message(sprintf("  [CACHE] loaded %s", basename(cache_file)))

  b_runs <- if (mode == "t1" || TEST_MODE) list(b_levels) else as.list(b_levels)
  for (ri in seq_len(nrow(runs))) for (bl in b_runs) for (rate in rates) {
    scenario <- runs$scenario[ri]; cs <- runs$cs[ri]
    b_tag    <- if (mode == "t1" || TEST_MODE) "" else sprintf("_b%g", bl)
    tag      <- sprintf("NSAMP%d_REP%d_RATE%.1f_%s%s", nsamp, rep_n, rate, runs$tag[ri], b_tag)
    out_file <- file.path(res_dir, paste0(tag, ".RData"))
    if (file.exists(out_file) && !TEST_MODE) { message("  [SKIP] ", tag); next }
    message(sprintf("[RUN] %s", tag)); t0 <- Sys.time()

    res <- mc_apply(seq_len(rep_n), function(h) {
      if (h %% 100 == 1) message(sprintf("  [%s] rep %d/%d", tag, h, rep_n))
      lapply(seq_len(dimm), function(x) {
        if (is.null(mcache[[x]])) return(NULL)
        f(dimm * (h - 1) + x)
        tryCatch(analyse_one_v4(x, mcache[[x]], trsftable, indicator,
                                cmbt_row = as.numeric(cmbatable[x, ids]),
                                scenario = scenario, rate = rate, b_levels = bl,
                                conf_share = cs, cal_names = cal_names),
                 error = function(e) NULL)
      })
    })

    res <- lapply(res, function(h_res) if (is.list(h_res)) h_res else vector("list", dimm))
    template <- NULL
    for (h_res in res) { for (x_res in h_res) if (!is.null(x_res)) { template <- names(x_res[[1]]); break }
                         if (!is.null(template)) break }
    if (is.null(template)) { message("  [FAIL] all NULL: ", tag); next }

    pvalues <- lapply(seq_along(bl), function(bi) {
      mat <- do.call(rbind, lapply(res, function(h_res)
        do.call(rbind, lapply(seq_len(dimm), function(x) {
          v <- if (is.null(h_res[[x]])) NULL else h_res[[x]][[bi]]
          if (is.null(v) || length(v) != length(template)) rep(NA_real_, length(template))
          else as.numeric(v[template])
        }))))
      colnames(mat) <- template
      mat
    })
    names(pvalues) <- paste0("b", bl)
    meta <- list(mode = mode, nsamp = nsamp, scenario = scenario,
                 tag = runs$tag[ri], rate = rate, conf_share = cs, b_levels = bl, rep_n = rep_n,
                 dimm = dimm, calipers = cal_names,
                 code = "36_Sim_v6_server.R + 02_generator_v4.R", date = Sys.time())
    save(pvalues, meta, file = out_file)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    p1 <- pvalues[[1]]
    t1s <- sprintf(" | rej LR_PS %.3f spline %.3f", mean(p1[, "sig_LR_PS"] < 0.05, na.rm = TRUE),
                   mean(p1[, "sig_LR_PSspline"] < 0.05, na.rm = TRUE))
    m03 <- sprintf(" MatchOmics-0.3 %.3f", mean(p1[, "sig_wrep_cal0.3_ex"] < 0.05, na.rm = TRUE))
    message(sprintf("  [SAVED] %s | %.1f min (%.2f s per rep) | n_fail=%d%s%s",
                    tag, mins, 60 * mins / rep_n, sum(is.na(p1[, "prev"])), t1s, m03))
  }
}
message("36_Sim_v6_server.R complete.")
