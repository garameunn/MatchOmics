## ============================================================
##  02_generator_v4.R
##  Add-on to 02_generator_v3.R (sourced, not edited).
##
##  1. Scenario 4 (labelled S5 in the scripts): confounder = product of
##     the standardised Shannon and Simpson indices, z(h1) * z(h2)
##     (indicator columns 1, 2; z-scores over the N subjects of the
##     simulated sample). Same b3 rule as v3: the confounder explains
##     conf_share of the non-marker liability variance (default 0.1).
##  2. IPW_DR / OW_DR (as 08_Sim_v3b_full.R) for Scenario 4.
##
##  Same data as v3: analyse_one_v4() saves the RNG state, draws x1/eps
##  exactly as v3's analyse_one(), restores the state and calls v3's
##  analyse_one() unchanged, so every v3 method sees the identical outcome.
## ============================================================

source(file.path(code_dir, "02_generator_v3.R"))

# ── confounders: S1–S3 unchanged (v3), Scenario 4 (S5) new ───
make_confounder_v3 <- make_confounder
make_confounder <- function(scenario, ps, indicator, trsftable, x) {
  ids <- colnames(trsftable)
  if (scenario != "S5") return(make_confounder_v3(scenario, ps, indicator, trsftable, x))
  h1 <- indicator[ids, 1]; h2 <- indicator[ids, 2]
  setNames(as.numeric(scale(h1)) * as.numeric(scale(h2)), ids)
}

# ── weighted regression for IPW_DR / OW_DR (copied from 08_Sim_v3b_full.R) ──
wfit_marker <- function(case, X, w) {
  fit <- tryCatch(suppressWarnings(glm.fit(X, case, weights = w, family = quasibinomial())),
                  error = function(e) NULL)
  if (is.null(fit) || !fit$converged || anyNA(fit$coefficients)) return(NA3)
  mu <- fit$fitted.values; r <- case - mu
  bread <- tryCatch(solve(crossprod(X * (w * mu * (1 - mu)), X)), error = function(e) NULL)
  if (is.null(bread)) return(NA3)
  V <- bread %*% crossprod(X * (w * r)) %*% bread
  j <- which(colnames(X) == "marker"); b <- fit$coefficients[j]; se <- sqrt(V[j, j])
  c(2 * pnorm(-abs(b / se)), b, se)
}

SPL_COLS <- paste0("sp", 1:4)

# ═══════════════════════════════════════════════════════════
#  One (replicate, taxon)
# ═══════════════════════════════════════════════════════════
analyse_one_v4 <- function(x, mcache, trsftable, indicator, cmbt_row,
                           scenario, rate, b_levels, conf_share, cal_names) {
  ids    <- colnames(trsftable)
  marker <- setNames(as.numeric(trsftable[x, ]), ids)
  ps     <- mcache$ps[ids]
  conf   <- make_confounder(scenario, mcache$ps, indicator, trsftable, x)
  b3     <- get_b3(conf, conf_share)

  # identical draws to v3 analyse_one(); state restored so that v3 redraws the same values
  n    <- length(ids)
  seed <- get(".Random.seed", envir = .GlobalEnv)
  x1   <- rnorm(n, 1, 1)
  eps  <- rnorm(n, 0, 1)
  assign(".Random.seed", seed, envir = .GlobalEnv)

  base <- analyse_one(x, mcache, trsftable, indicator, cmbt_row, scenario, rate,
                      b_levels, conf_share, cal_names)

  trt   <- mcache$treat[ids]
  w_ipw <- ifelse(trt == 1, 1 / ps, 1 / (1 - ps))
  w_ow  <- ifelse(trt == 1, 1 - ps, ps)
  lps   <- qlogis(pmin(pmax(ps, 1e-6), 1 - 1e-6))
  spl   <- splines::ns(lps, df = 4)
  colnames(spl) <- SPL_COLS
  Xdr   <- cbind("(Intercept)" = 1, x1 = x1, spl, marker = marker)

  lapply(seq_along(b_levels), function(bi) {
    B    <- b_levels[bi]
    b2   <- get_b2(B, marker, conf, b3)
    case <- generate_case(marker, conf, x1, eps, b2, b3, rate)

    res <- list(IPW_DR = wfit_marker(case, Xdr, w_ipw),
                OW_DR  = wfit_marker(case, Xdr, w_ow))
    extra <- c(setNames(sapply(res, `[`, 1), paste0("sig_",  names(res))),
               setNames(sapply(res, `[`, 2), paste0("coef_", names(res))),
               setNames(sapply(res, `[`, 3), paste0("se_",   names(res))))
    c(base[[bi]], extra)
  })
}
