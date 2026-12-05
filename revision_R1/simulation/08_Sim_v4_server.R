## ============================================================
##  08_Sim_v4_server.R — runner (T1 + power)
##  Engine: 02_generator_v4.R (sources 02_generator_v3.R unchanged)
##  Matching cache: results/v3/match_cache (read only, not recomputed)
##
##  Scenario 4 (S5): every v3 method + IPW_DR/OW_DR -> results/v4/{T1,Power}
##  File names and layout as v3 (NSAMP<N>_REP<rep>_RATE<r>_<S>.RData,
##  pvalues = list over b of matrix, row = (rep-1)*dimm + taxon).
##
##  Usage (from code/, R 4.4):
##    R=/usr/local/R-4.4/bin/Rscript
##    $R 08_Sim_v4_server.R --test
##    $R 08_Sim_v4_server.R --mode t1    --nsamp 1000,500,200 --cores 20
##    $R 08_Sim_v4_server.R --mode power --nsamp 1000,500,200 --cores 20
##    timing run (writes to results/v4/TEST): add --timing --rep 5 --rate 0.2
##
##  Options
##    --mode         t1 | power                       (default power)
##    --scenario     default S5
##    --nsamp        default 1000
##    --rate         default 0.1,0.2,0.3
##    --rep          default t1 2000 / power 1000
##    --b            default 0.01 (power files are per h2 level: ..._S5_b0.01.RData;
##                   later e.g. --b 0.005,0.002,0.001 adds the other levels, existing files skipped)
##    --cores        default 6
## ============================================================

options(warn = -1)
args <- commandArgs(trailingOnly = TRUE)
TEST_MODE   <- "--test" %in% args
TIMING_MODE <- "--timing" %in% args

get_arg <- function(name, default = NULL, num = FALSE) {
  i <- which(args == name)
  if (length(i) == 0 || length(args) <= i) return(default)
  v <- strsplit(args[i + 1], ",")[[1]]
  if (num) as.numeric(v) else v
}

mode       <- get_arg("--mode", "power")
mc_cores   <- if (TEST_MODE) 1L else as.integer(get_arg("--cores", 6, num = TRUE))
scenarios  <- get_arg("--scenario", "S5")
nsamchar   <- get_arg("--nsamp", 1000, num = TRUE)
rates      <- get_arg("--rate", c(0.1, 0.2, 0.3), num = TRUE)
b_levels   <- if (mode == "t1") 0 else get_arg("--b", 0.01, num = TRUE)   # add 0.001,0.002,0.005 later
rep_n      <- as.integer(get_arg("--rep", if (mode == "t1") 2000 else 1000, num = TRUE))
conf_share <- 0.1
dimm_max   <- NULL

cal_names <- c("nocal", "cal0.3", "cal0.2", "cal0.1", "cal0.05")   # = v3 cache
cache_tag <- paste(cal_names, collapse = "-")

if (TEST_MODE) {
  mode <- "power"; nsamchar <- 200; rates <- 0.2; b_levels <- c(0, 0.01)
  rep_n <- 3L; dimm_max <- 5L
  scenarios <- "S5"
}
stopifnot(mode %in% c("t1", "power"), all(scenarios == "S5"))

message(sprintf("v4 | mode=%s | N=%s | %s | rate=%s | b=%s | rep=%d | cores=%d",
                mode, paste(nsamchar, collapse = ","), paste(scenarios, collapse = ","),
                paste(rates, collapse = ","), paste(b_levels, collapse = ","), rep_n, mc_cores))

# ── paths ───────────────────────────────────────────────────
base_dir  <- "/path/to/Matching2026"
code_dir  <- file.path(base_dir, "code")
data_dir  <- file.path(base_dir, "data")
res_root  <- file.path(base_dir, "results", "v4")
res_dir   <- file.path(res_root, if (mode == "t1") "T1" else "Power")
cache_dir <- file.path(base_dir, "results", "v3", "match_cache")
if (TEST_MODE || TIMING_MODE) res_dir <- file.path(base_dir, "results", "v4", "TEST")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(code_dir, "00_library_setup.R"))
source(file.path(code_dir, "02_generator_v4.R"))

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

  # indicator alignment: identical to 08_Sim_v3_server.R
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

  # power: one file per h2 level (tag suffix _b<h2>), so further levels can be
  # added later; each (rep, taxon) uses the same seed, hence the same x1/eps,
  # whichever levels are run together.  T1: one file, no suffix (as v3).
  b_runs <- if (mode == "t1" || TEST_MODE) list(b_levels) else as.list(b_levels)
  for (scenario in scenarios) for (bl in b_runs) for (rate in rates) {
    b_tag    <- if (mode == "t1" || TEST_MODE) "" else sprintf("_b%g", bl)
    tag      <- sprintf("NSAMP%d_REP%d_RATE%.1f_%s%s", nsamp, rep_n, rate, scenario, b_tag)
    out_file <- file.path(res_dir, paste0(tag, ".RData"))
    if (file.exists(out_file) && !TEST_MODE && !TIMING_MODE) { message("  [SKIP] ", tag); next }
    message(sprintf("[RUN] %s", tag)); t0 <- Sys.time()

    res <- mc_apply(seq_len(rep_n), function(h) {
      if (h %% 50 == 1) message(sprintf("  [%s] rep %d/%d", tag, h, rep_n))
      lapply(seq_len(dimm), function(x) {
        if (is.null(mcache[[x]])) return(NULL)
        f(dimm * (h - 1) + x)
        tryCatch(analyse_one_v4(x, mcache[[x]], trsftable, indicator,
                                cmbt_row = as.numeric(cmbatable[x, ids]),
                                scenario = scenario, rate = rate, b_levels = bl,
                                conf_share = conf_share, cal_names = cal_names),
                 error = function(e) NULL)
      })
    })

    # ── combine: list over b of matrix, row = (h-1)*dimm + x (same layout as v3) ──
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
    meta <- list(mode = mode, nsamp = nsamp, scenario = scenario, rate = rate,
                 conf_share = conf_share, b_levels = bl, rep_n = rep_n, dimm = dimm,
                 calipers = cal_names, engine = "02_generator_v4.R", date = Sys.time())
    save(pvalues, meta, file = out_file)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("  [SAVED] %s | %.1f min (%.2f s per rep) | n_fail=%d | main RAM %.1f GB",
                    tag, mins, 60 * mins / rep_n, sum(is.na(pvalues[[1]][, "prev"])),
                    sum(gc()[, 2]) / 1024))
  }
}
message("08_Sim_v4_server.R complete.")
