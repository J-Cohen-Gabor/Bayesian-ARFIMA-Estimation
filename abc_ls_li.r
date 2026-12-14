## =====================================================================
## ABC-PMC (Population Monte Carlo) fit for ARFIMA(p,d,q), p,q in {0,1},
## under MCAR missingness
##
## Samples (d, [phi], [theta])
## MODEL / SIGN CONVENTION (matches stats::arima AND nsarfima::arfima.sim):
##   (1 - phi B)(1 - B)^d y_t = (1 + theta B) eps_t,  eps_t ~ N(0, sigma2)
##
## SUMMARY STATISTICS: local Whittle estimates of d at bandwidths LW_M,
##   plus the lag-ACF_LAGS autocorrelations over observed pairs. The
##   periodogram for local Whittle is set with PERIODOGRAM below:
##     "LS": Lomb-Scargle periodogram of the observed values
##     "LI": classical periodogram of the series completed by linear
##           interpolation (gaps at the start/end take the first/last
##           observed value)
##   Every simulated series has the observed missingness pattern applied
##   before its summaries are computed.
## =====================================================================

suppressPackageStartupMessages({
  library(nsarfima)
})

## ---------------------------------------------------------------------
## CONFIGURATION
## ---------------------------------------------------------------------
ROOT_DIR    <- 'ROOT_DIR'
PERIODOGRAM <- "LS"   # "LS" (Lomb-Scargle) or "LI" (linear interpolation)

if (!PERIODOGRAM %in% c("LS", "LI"))
  stop("PERIODOGRAM must be \"LS\" or \"LI\"")

## ---------------------------------------------------------------------
## PRIOR / PARAMETER SUPPORT
## ---------------------------------------------------------------------
D_LOWER_BOUND <- 0     # d bounded BELOW at 0 (long-memory / d > 0 regime only)
D_UPPER_BOUND <- 0.5   # stationarity boundary
ARMA_BOUND    <- 1     # phi, theta ~ U(-ARMA_BOUND, ARMA_BOUND)

## ---------------------------------------------------------------------
## DISTANCE-CALIBRATION (PILOT) SETTINGS
## ---------------------------------------------------------------------
PILOT_R           <- 2000L   # prior-predictive pilot size
PILOT_SEED_OFFSET <- 1e6     # pilot seed = rep_id + offset (disjoint from
                             # the set.seed(rep_id) stream of the data)

## ---------------------------------------------------------------------
## SUMMARY STATISTICS
## ---------------------------------------------------------------------
LW_BOUNDS <- c(-0.25, 0.9)   # search interval for the local Whittle estimate
LW_M      <- c(50L, 100L)    # LW bandwidths, 2 <= m <= floor((T-1)/2)
ACF_LAGS  <- 1:3

S_NAMES <- c(paste0("d_lw", LW_M), paste0("rho", ACF_LAGS))
S_DIM   <- length(S_NAMES)

## Summary-set tag, used in the output file name so resume logic never
## picks up files from a different summary set.
VARIANT <- sprintf("%sLW%dACF%d", if (PERIODOGRAM == "LI") "LI" else "",
                   length(LW_M), length(ACF_LAGS))   # "LW2ACF3" / "LILW2ACF3"

## =====================================================================
## Model specification
## =====================================================================
make_model_spec <- function(p, q) {
  p <- as.integer(p); q <- as.integer(q)
  stopifnot(p %in% 0:1, q %in% 0:1)
  par_names <- c("d", if (p == 1L) "phi", if (q == 1L) "theta")
  list(p         = p,
       q         = q,
       par_names = par_names,
       dim       = length(par_names),
       i_phi     = if (p == 1L) 2L else NA_integer_,
       i_theta   = if (q == 1L) 2L + p else NA_integer_,
       label     = sprintf("ARFIMA(%d,d,%d)", p, q))
}

## =====================================================================
## Simulators
## =====================================================================
## nsarfima::arfima.sim follows the stats::arima convention for BOTH ar
## and ma. Its sig2 argument is used as the SD, hence sqrt(sigma2).

## ---- Observed series: same simulator as the MCMC code ----
sim_arfima_obs <- function(n, d, phi = NULL, theta = NULL, sigma2 = 1) {
  nsarfima::arfima.sim(n, d = d,
                       ar   = if (is.null(phi))   numeric() else phi,
                       ma   = if (is.null(theta)) numeric() else theta,
                       sig2 = sqrt(sigma2))
}

## ---- ABC proposals: parameter vector th laid out as in spec ----
sim_arfima <- function(n, th, spec) {
  args <- list(n, d = th[[1L]])
  if (spec$p == 1L) args$ar <- th[[spec$i_phi]]
  if (spec$q == 1L) args$ma <- th[[spec$i_theta]]
  do.call(nsarfima::arfima.sim, args)
}

## =====================================================================
## Summary statistics
## =====================================================================

## ---- Mask-dependent pieces, built once per replicate ----
make_summary_context <- function(present,
                                 lw_m      = LW_M,
                                 lags      = ACF_LAGS,
                                 lw_bounds = LW_BOUNDS) {
  T     <- length(present)
  t_idx <- which(present)
  n_obs <- length(t_idx)
  j_max <- floor((T - 1) / 2)

  lw_m <- as.integer(lw_m)
  if (any(lw_m < 2L) || any(lw_m > j_max)) {
    stop(sprintf("LW bandwidths must lie in [2, floor((T-1)/2) = %d] for T = %d; ",
                 j_max, T), "adjust LW_M.")
  }
  if (n_obs < 10L) stop("Fewer than 10 observed points.")

  J <- max(lw_m)   # number of Fourier frequencies needed

  ## Lomb-Scargle cos/sin terms at the observed times ("LS" only)
  cw <- sw <- Cc <- Ss <- NULL
  if (PERIODOGRAM == "LS") {
    freq <- 2 * pi * seq_len(J) / T
    arg2 <- outer(t_idx, 2 * freq)                              # n_obs x J
    tau  <- atan2(colSums(sin(arg2)), colSums(cos(arg2))) / (2 * freq)
    wt   <- outer(t_idx, freq) - rep(freq * tau, each = n_obs)  # w_k (t - tau_k)
    cw   <- cos(wt)
    sw   <- sin(wt)
    Cc   <- pmax(colSums(cw * cw), 1e-10)   # guard against degenerate masks
    Ss   <- pmax(colSums(sw * sw), 1e-10)
  }

  pos <- integer(T)
  pos[t_idx] <- seq_len(n_obs)
  pairs <- lapply(lags, function(k) {
    if (k >= T) stop("ACF lag ", k, " >= T.")
    tt <- which(present[seq_len(T - k)] & present[(k + 1):T])
    if (length(tt) == 0L) {
      stop("No observed pairs at lag ", k, " under this mask; ",
           "rho(", k, ") is undefined.")
    }
    list(a = pos[tt], b = pos[tt + k])
  })
  names(pairs) <- paste0("rho", lags)

  list(T = T, t_idx = t_idx, n_obs = n_obs, lw_m = lw_m, J = J,
       cw = cw, sw = sw, Cc = Cc, Ss = Ss,
       lags = lags, pairs = pairs,
       n_pairs = vapply(pairs, function(p) length(p$a), integer(1)),
       lw_bounds = lw_bounds)
}

## ---- Concentrated local Whittle objective (Robinson 1995, p.1633) ----
R.lw <- function(d, peri, m, T, l = 1) {
  lambda <- 2 * pi / T
  log(1 / (m - l + 1) * sum(peri[l:m] * (lambda * (l:m))^(2 * d))) -
    2 * d / (m - l + 1) * sum(log(lambda * (l:m)))
}

## ---- Periodograms at j = 1..max(LW_M); yc = centred observed values ----

## Classical Lomb-Scargle periodogram (Scargle 1982)
periodogram_ls <- function(yc, ctx) {
  Cy <- drop(crossprod(ctx$cw, yc))
  Sy <- drop(crossprod(ctx$sw, yc))
  0.5 * (Cy * Cy / ctx$Cc + Sy * Sy / ctx$Ss)
}

## Classical periodogram I(w_j) = |sum_t x_t exp(-i t w_j)|^2 / (2 pi T) of
## the series completed by linear interpolation on 1..T. rule = 2: gaps
## before the first / after the last observation take the first / last
## observed value. fft() element 1 is frequency 0, so j = 1..J are 2..J+1.
periodogram_li <- function(yc, ctx) {
  x_int <- approx(x = ctx$t_idx, y = yc, xout = seq_len(ctx$T),
                  method = "linear", rule = 2)$y
  (Mod(fft(x_int))^2 / (2 * pi * ctx$T))[1L + seq_len(ctx$J)]
}

## ---- Full summary vector ----
summary_arfima <- function(y_vals, ctx) {
  yc    <- y_vals - mean(y_vals)           # common observed mean
  v_hat <- mean(yc * yc)                   # n_obs^{-1} sum (X_t - Xbar)^2

  P <- if (PERIODOGRAM == "LS") periodogram_ls(yc, ctx) else periodogram_li(yc, ctx)

  ## Local Whittle at each bandwidth, all on the same periodogram
  d_lw <- vapply(ctx$lw_m, function(m) {
    optimize(f = R.lw, interval = ctx$lw_bounds,
             peri = P, m = m, T = ctx$T)$minimum
  }, numeric(1))

  rho <- vapply(ctx$pairs,
                function(p) mean(yc[p$a] * yc[p$b]),
                numeric(1)) / v_hat

  s <- c(d_lw, rho)
  names(s) <- S_NAMES
  s
}

## =====================================================================
## Prior on (d, [phi], [theta]): independent uniforms
## =====================================================================
rprior <- function(spec) {
  th <- c(runif(1, D_LOWER_BOUND, D_UPPER_BOUND),
          runif(spec$dim - 1L, -ARMA_BOUND, ARMA_BOUND))
  names(th) <- spec$par_names
  th
}

log_prior <- function(th) {
  if (th[1] <= D_LOWER_BOUND || th[1] >= D_UPPER_BOUND) return(-Inf)
  if (any(abs(th[-1]) >= ARMA_BOUND)) return(-Inf)
  0
}

## =====================================================================
## Distance calibration
## =====================================================================

## Run fun() under its own seed, then restore the caller's RNG state
run_with_seed <- function(seed, fun) {
  genv <- globalenv()
  had  <- exists(".Random.seed", envir = genv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = genv)
    } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      rm(".Random.seed", envir = genv)
    }
  })
  set.seed(seed)
  fun()
}

calibrate_scales <- function(ctx, spec, R = PILOT_R, seed) {
  n <- ctx$T

  pilot <- run_with_seed(seed, function() {
    S  <- matrix(NA_real_, R, S_DIM,    dimnames = list(NULL, S_NAMES))
    TH <- matrix(NA_real_, R, spec$dim, dimnames = list(NULL, spec$par_names))
    for (r in seq_len(R)) {
      th      <- rprior(spec)
      TH[r, ] <- th
      y       <- sim_arfima(n, th, spec)
      S[r, ]  <- tryCatch(summary_arfima(y[ctx$t_idx], ctx),
                          error = function(e) rep(NA_real_, S_DIM))
    }
    list(S = S, TH = TH)
  })

  ok    <- apply(pilot$S, 1L, function(r) all(is.finite(r)))
  n_bad <- sum(!ok)
  if (n_bad > 0L) {
    warning(sprintf("Pilot: %d of %d simulations gave non-finite summaries ",
                    n_bad, R), "and were excluded from the scale estimates.")
  }
  if (sum(ok) < 10L) stop("Pilot: too few finite simulations to estimate scales.")
  S_ok <- pilot$S[ok, , drop = FALSE]

  mad_j <- apply(S_ok, 2L, mad)
  sd_j  <- apply(S_ok, 2L, sd)

  scales     <- mad_j
  scale_type <- rep("mad", S_DIM)
  names(scale_type) <- S_NAMES

  zero_mad <- !(is.finite(mad_j) & mad_j > 0)
  scales[zero_mad]     <- sd_j[zero_mad]
  scale_type[zero_mad] <- "sd"

  omit <- !(is.finite(scales) & scales > 0)
  scales[omit]     <- NA_real_
  scale_type[omit] <- "omitted"

  if (any(zero_mad & !omit)) {
    warning("Pilot MAD is zero for: ",
            paste(S_NAMES[zero_mad & !omit], collapse = ", "),
            " -- using pilot SD instead.")
  }
  if (any(omit)) {
    warning("Pilot MAD and SD both zero for: ",
            paste(S_NAMES[omit], collapse = ", "),
            " -- coordinate(s) OMITTED from the distance for this run.")
  }
  if (all(omit)) stop("All summary coordinates omitted; cannot define a distance.")

  list(scales         = scales,        # NA for omitted coordinates
       scale_type     = scale_type,    # "mad" / "sd" / "omitted"
       use            = !omit,         # logical, names = S_NAMES
       omitted_coords = S_NAMES[omit],
       mad            = mad_j,
       sd             = sd_j,
       pilot_seed     = seed,
       pilot_R        = R,
       pilot_n_bad    = n_bad,
       pilot_S        = pilot$S,       # R x S_DIM (NA rows = failed sims)
       pilot_theta    = pilot$TH)      # R x spec$dim
}

## =====================================================================
## Kernel
## =====================================================================
logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

## Log MVN density of the single point x under N(mean = each row of
## `means`, Sigma), vectorised over rows. R_chol = chol(Sigma) (upper).
dmvnorm_log_rows <- function(x, means, R_chol) {
  D <- t(means) - x                                  # p x N
  Z <- forwardsolve(t(R_chol), D)                    # L^{-1} (mu_j - x)
  -0.5 * nrow(D) * log(2 * pi) - sum(log(diag(R_chol))) - 0.5 * colSums(Z^2)
}

## =====================================================================
## ABC-PMC
## =====================================================================

## ---- Single run for one replicate -----------------------------------
## y: series with NA at missing times. Model order set by p, q.
run_abc_one_rep <- function(y, p = 0L, q = 0L,
                            pilot_seed,
                            N = 500,                   # particles
                            max_rounds = 15,           # (c) hard cap
                            alpha = 0.5,               # tolerance quantile
                            lw_m = LW_M,               # local Whittle bandwidths
                            pilot_R = PILOT_R,
                            a_ig = 28, b_ig = 30,      # sigma2 prior (testing only)
                            acc_floor = 0.01,          # (a) min acceptance rate
                            eps_rel_tol = 0.01,        # (b) min relative eps gain
                            max_sims_per_round = 5e5,  # budget guard
                            jitter = 1e-8,
                            verbose = TRUE) {

  spec    <- make_model_spec(p, q)
  present <- !is.na(y)
  n       <- length(y)
  P_DIM   <- spec$dim
  if (verbose) cat("Fitting ", spec$label, ": parameters (",
                   paste(spec$par_names, collapse = ", "), ")\n", sep = "")

  ## Mask-dependent pieces, built once and shared by observed + all sims
  ctx   <- make_summary_context(present, lw_m = lw_m)
  t_idx <- ctx$t_idx

  ## Observed summaries: no imputation, original unfiltered series
  s_obs <- summary_arfima(y[t_idx], ctx)
  if (!all(is.finite(s_obs))) {
    stop("Non-finite observed summary: ",
         paste(names(s_obs)[!is.finite(s_obs)], collapse = ", "))
  }
  if (verbose) {
    cat("Observed summaries:\n"); print(round(s_obs, 4))
    cat("Observed pairs per lag:\n"); print(ctx$n_pairs)
  }

  ## Fixed distance scales from the prior-predictive pilot (same mask,
  ## same (p, q) prior)
  t_cal <- Sys.time()
  calib <- calibrate_scales(ctx, spec, R = pilot_R, seed = pilot_seed)
  calib_secs <- as.numeric(Sys.time() - t_cal, units = "secs")
  if (verbose) {
    cat(sprintf("Pilot (%d sims, seed %s): %.1fs\n",
                pilot_R, format(pilot_seed, scientific = FALSE), calib_secs))
    print(rbind(scale = round(calib$scales, 5)))
    print(calib$scale_type)
  }

  use   <- calib$use
  scl   <- calib$scales[use]
  s_ref <- s_obs[use]

  ## Scaled Euclidean distance on the retained coordinates. Every proposal
  ## simulates a COMPLETE series at sigma2 = 1, then is restricted to the
  ## observed times before the summaries are computed.
  distance <- function(th) {
    y_sim <- sim_arfima(n, th, spec)
    s_sim <- tryCatch(summary_arfima(y_sim[t_idx], ctx),
                      error = function(e) rep(NA_real_, S_DIM))
    dd <- sqrt(sum(((s_sim[use] - s_ref) / scl)^2))
    if (!is.finite(dd)) Inf else dd
  }

  ## ---- Round 1: prior pool, keep best alpha-fraction ----------------
  t0        <- Sys.time()
  pool_size <- ceiling(N / alpha)
  pool <- matrix(NA_real_, pool_size, P_DIM,
                 dimnames = list(NULL, spec$par_names))
  pd   <- numeric(pool_size)
  for (i in seq_len(pool_size)) {
    th        <- rprior(spec)
    pool[i, ] <- th
    pd[i]     <- distance(th)
  }
  keep     <- order(pd)[seq_len(N)]
  part     <- pool[keep, , drop = FALSE]   # N x P_DIM matrix
  dist_vec <- pd[keep]
  weights  <- rep(1 / N, N)
  eps      <- max(dist_vec)
  round    <- 1L
  secs     <- as.numeric(Sys.time() - t0, units = "secs")

  history <- data.frame(round = 1L, eps = eps, ess = N,
                        acc_rate = N / pool_size,
                        n_sim = pool_size, secs = secs)
  if (verbose)
    cat(sprintf("Round 1: eps=%.4g  ESS=%.1f  keep=%.1f%%  sims=%d  %.1fs\n",
                eps, N, 100 * N / pool_size, pool_size, secs))

  stop_reason <- sprintf("reached max_rounds (%d)", max_rounds)

  ## ---- Adaptive rounds ----------------------------------------------
  repeat {
    if (round >= max_rounds) break

    eps_new  <- as.numeric(quantile(dist_vec, alpha))
    rel_gain <- (eps - eps_new) / eps
    if (rel_gain < eps_rel_tol) {                        # (b) plateau
      stop_reason <- sprintf(
        "tolerance plateau (relative gain %.3g < %.3g)", rel_gain, eps_rel_tol)
      break
    }

    ## Proposal covariance: 2 x weighted particle covariance (full)
    Sigma_prop <- 2 * cov.wt(part, wt = weights, method = "unbiased")$cov +
      diag(jitter, P_DIM)
    R_chol <- chol(Sigma_prop)

    new_part <- matrix(NA_real_, N, P_DIM,
                       dimnames = list(NULL, spec$par_names))
    new_dist <- numeric(N)
    n_sim    <- 0L
    n_prop   <- 0L
    prop_cap <- as.integer(max_sims_per_round) * 100L
    budget_hit <- FALSE
    t0 <- Sys.time()

    for (i in seq_len(N)) {
      accepted <- FALSE
      while (!accepted) {
        n_prop <- n_prop + 1L
        j    <- sample.int(N, 1, prob = weights)
        prop <- part[j, ] + as.vector(crossprod(R_chol, rnorm(P_DIM)))
        if (is.finite(log_prior(prop))) {
          n_sim <- n_sim + 1L
          dd <- distance(prop)
          if (dd < eps_new) {
            accepted <- TRUE
            new_part[i, ] <- prop
            new_dist[i]   <- dd
          }
        }
        if (n_sim >= max_sims_per_round || n_prop >= prop_cap) {
          budget_hit <- TRUE; break
        }
      }
      if (budget_hit) break
    }

    if (budget_hit) {
      stop_reason <- sprintf(
        "sim budget hit in round %d (%d sims); keeping last complete round",
        round + 1L, n_sim)
      break
    }

    ## importance weights: w_i propto prior(i) / sum_j w_j K(i | j)
    logw <- numeric(N)
    for (i in seq_len(N)) {
      lp   <- log_prior(new_part[i, ])
      kern <- dmvnorm_log_rows(new_part[i, ], part, R_chol)
      logw[i] <- lp - logsumexp(log(weights) + kern)
    }
    weights <- exp(logw - logsumexp(logw)); weights <- weights / sum(weights)

    part <- new_part; dist_vec <- new_dist; eps <- eps_new
    round <- round + 1L
    ess      <- 1 / sum(weights^2)
    acc_rate <- N / n_sim
    secs     <- as.numeric(Sys.time() - t0, units = "secs")

    history <- rbind(history,
                     data.frame(round = round, eps = eps, ess = ess,
                                acc_rate = acc_rate, n_sim = n_sim, secs = secs))
    if (verbose)
      cat(sprintf("Round %d: eps=%.4g  ESS=%.1f  acc=%.2f%%  sims=%d  %.1fs\n",
                  round, eps, ess, 100 * acc_rate, n_sim, secs))

    if (acc_rate < acc_floor) {                          # (a) acceptance floor
      stop_reason <- sprintf("acceptance %.2f%% < floor %.2f%%",
                             100 * acc_rate, 100 * acc_floor)
      break
    }
  }

  if (verbose) cat("Stopped: ", stop_reason, "\n", sep = "")

  ## ---- Reattach sigma2 post hoc -------------------------------------
  ## Prior draws only (bugtesting), NOT ESTIMATES
  sigma2_col <- 1 / rgamma(nrow(part), shape = a_ig, rate = b_ig)
  particles  <- cbind(part, sigma2 = sigma2_col)  # d, [phi], [theta], sigma2

  calib$calib_secs <- calib_secs

  list(particles   = particles,       # columns: par_names, then sigma2
       weights     = weights,
       eps         = eps,
       distances   = dist_vec,
       history     = history,
       stop_reason = stop_reason,
       n_rounds    = round,
       s_obs       = s_obs,           # named S_DIM-vector
       calib       = calib,           # scales, scale_type, omitted_coords, pilot
       n_obs       = ctx$n_obs,
       acf_n_pairs = ctx$n_pairs,     # observed pairs per lag
       settings    = list(N = N, max_rounds = max_rounds, alpha = alpha,
                          pilot_R = pilot_R, a_ig = a_ig, b_ig = b_ig,
                          acc_floor = acc_floor, eps_rel_tol = eps_rel_tol,
                          max_sims_per_round = max_sims_per_round))
}

## =====================================================================
## CLI entry point:
##   rep_start rep_end d_true n miss_pct [phi_true] [theta_true]
## Omitted or "NA" phi_true/theta_true => that term is absent, so:
##   ...                -> ARFIMA(0,d,0)
##   ... 0.5            -> ARFIMA(1,d,0)
##   ... NA 0.3         -> ARFIMA(0,d,1)
##   ... 0.5 0.3        -> ARFIMA(1,d,1)
## =====================================================================
main <- function(args = commandArgs(trailingOnly = TRUE)) {
  usage <- paste0(
    "Usage: Rscript abc_ls.R rep_start rep_end d_true n miss_pct [phi_true] [theta_true]\n",
    "       (omit or pass NA for phi_true / theta_true to drop that term)")
  if (length(args) < 5) stop(usage)

  rep_start <- as.integer(args[1])
  rep_end   <- as.integer(args[2])
  d_true    <- as.numeric(args[3])
  n         <- as.integer(args[4])
  miss_pct  <- as.numeric(args[5])
  phi_true   <- if (length(args) >= 6) suppressWarnings(as.numeric(args[6])) else NA_real_
  theta_true <- if (length(args) >= 7) suppressWarnings(as.numeric(args[7])) else NA_real_
  p <- as.integer(!is.na(phi_true))
  q <- as.integer(!is.na(theta_true))
  if (p == 1 && abs(phi_true)   >= 1) stop("phi_true must satisfy |phi| < 1 (causality)")
  if (q == 1 && abs(theta_true) >= 1) stop("theta_true must satisfy |theta| < 1 (invertibility)")

  s2_true <- 1
  dir.create(ROOT_DIR, recursive = TRUE, showWarnings = FALSE)

  arma_tag <- paste0(if (p == 1) sprintf("_phi%.2f", phi_true) else "",
                     if (q == 1) sprintf("_theta%.2f", theta_true) else "")

  for (rep_id in rep_start:rep_end) {
    out_file <- file.path(ROOT_DIR, sprintf("abc_rep%04d_d%.2f%s_pctmis%.2f_%s.rds",
                                            rep_id, d_true, arma_tag, miss_pct, VARIANT))
    if (file.exists(out_file)) next   # resume-safe skip

    seed       <- rep_id
    pilot_seed <- rep_id + PILOT_SEED_OFFSET
    set.seed(seed)
    t.start <- Sys.time()

    ## simulate, then apply MCAR mask
    y_full  <- sim_arfima_obs(n, d = d_true,
                              phi   = if (p == 1) phi_true   else NULL,
                              theta = if (q == 1) theta_true else NULL,
                              sigma2 = s2_true)
    present <- rep(TRUE, n)
    present[sample.int(n, round(miss_pct * n))] <- FALSE
    y_obs   <- y_full
    y_obs[!present] <- NA

    ## the ABC run continues the set.seed(rep_id) stream (no re-seed), so
    ## results match earlier runs of this code for the same rep_id
    fit <- run_abc_one_rep(y_obs, p = p, q = q, pilot_seed = pilot_seed)
    fit$meta <- list(rep_id = rep_id, seed = seed, pilot_seed = pilot_seed,
                     p = p, q = q,
                     d_true = d_true,
                     phi_true   = if (p == 1) phi_true   else NA_real_,
                     theta_true = if (q == 1) theta_true else NA_real_,
                     sigma2_true = s2_true, n = n, miss_pct = miss_pct,
                     method = "ABC-PMC", variant = VARIANT,
                     periodogram = PERIODOGRAM, arma_bound = ARMA_BOUND,
                     lw_m = LW_M, lw_bounds = LW_BOUNDS, acf_lags = ACF_LAGS,
                     runtime_secs = as.numeric(Sys.time() - t.start, units = "secs"))

    ## atomic write: a killed job can't leave a truncated .rds that the
    ## resume-skip would later trust
    tmp_file <- paste0(out_file, ".tmp", Sys.getpid())
    saveRDS(fit, tmp_file)
    file.rename(tmp_file, out_file)

    cat(fit$meta$runtime_secs, "seconds\n")
  }
}

## Run only via Rscript, so the file can be source()'d for testing.
if (sys.nframe() == 0) main()