# =====================================================================
# Posterior predictive checks for the Richards HSSM gray whale model
# v2 -- works with mod4, mod5 and mod6 output.
#
# Everything is detected from the FIT's variable names, not from the data
# list, so the same code handles:
#   likelihood : Poisson / NB
#   variance   : NB2 (phi)  /  NB1 (omega, size = kappa/omega)
#   dispersion : one value  /  one per era
#   zero-infl  : off / constant pi / pi depending on expected count
#
# Usage:
#   res <- ppc_richards(fit, stan.data$stan.data, n_draws = 500)
#   res$pvalues; res$autocorr; res$resid_sd; res$plots$resid_day
# =====================================================================

library(posterior); library(ggplot2); library(dplyr); library(tidyr)

# ---------------------------------------------------------------------
# 1. Rebuild kappa, the NB size argument, the ZI probability, and draw
#    replicate datasets. All matrices are n_draws x N_flat.
# ---------------------------------------------------------------------
ppc_setup <- function(fit, sd, n_draws = 500, seed = 1) {
  set.seed(seed)
  N   <- sd$N_flat
  dm  <- fit$draws(format = "draws_matrix")
  idx <- sort(sample(nrow(dm), min(n_draws, nrow(dm))))
  nd  <- length(idx)
  
  cols_N <- sprintf("log_N_latent[%d,%d]", sd$day_idx, sd$year_idx)
  cols_a <- sprintf("alpha[%d]", sd$observer_idx)
  stopifnot(all(cols_N %in% colnames(dm)), all(unique(cols_a) %in% colnames(dm)))
  
  logN  <- dm[idx, cols_N, drop = FALSE]
  alpha <- dm[idx, cols_a, drop = FALSE]
  BF    <- as.numeric(dm[idx, "BF_Fixed"])
  VS    <- as.numeric(dm[idx, "VS_Fixed"])
  
  eta       <- alpha + outer(BF, sd$bf) + outer(VS, sd$vs)
  log_p     <- -log1p(exp(-eta))                       # log inv_logit, stable
  log_kappa <- logN + log_p +
    matrix(log(sd$watch_length), nrow = nd, ncol = N, byrow = TRUE)
  kappa     <- exp(log_kappa)
  
  # ---- dispersion -> NB size argument, mirroring the Stan model --------
  era_obs <- if (!is.null(sd$era_of_year)) sd$era_of_year[sd$year_idx]
  else rep(1L, N)
  
  pick <- function(prefix) {
    cols <- grep(paste0("^", prefix, "\\["), colnames(dm), value = TRUE)
    if (length(cols) == 0) return(NULL)
    if (length(cols) == 1)
      return(matrix(as.numeric(dm[idx, cols]), nrow = nd, ncol = N))
    if (max(era_obs) != length(cols))
      stop(sprintf("%s has %d elements but era_of_year implies %d",
                   prefix, length(cols), max(era_obs)))
    as.matrix(dm[idx, cols, drop = FALSE])[, era_obs, drop = FALSE]
  }
  
  phi_m   <- pick("phi")       # NB2: size = phi
  omega_m <- pick("omega")     # NB1: size = kappa / omega
  if (!is.null(phi_m) && !is.null(omega_m))
    stop("fit has both phi and omega; only one dispersion parameter expected")
  
  is_nb   <- !is.null(phi_m) || !is.null(omega_m)
  nb_size <- if (!is.null(phi_m)) phi_m
  else if (!is.null(omega_m)) kappa / omega_m
  else NULL
  
  # ---- zero inflation ---------------------------------------------------
  za <- if ("zi_a[1]" %in% colnames(dm)) as.numeric(dm[idx, "zi_a[1]"]) else NULL
  zb <- if ("zi_b[1]" %in% colnames(dm)) as.numeric(dm[idx, "zi_b[1]"]) else NULL
  
  pi_m <- NULL
  if (!is.null(za)) {
    lpi <- matrix(za, nrow = nd, ncol = N)
    if (!is.null(zb)) lpi <- lpi + zb * (log_kappa - rowMeans(log_kappa))
    pi_m <- plogis(lpi)
  }
  
  # ---- replicate datasets ----------------------------------------------
  y_rep <- matrix(NA_integer_, nrow = nd, ncol = N)
  for (d in seq_len(nd)) {
    y <- if (is_nb) rnbinom(N, mu = kappa[d, ], size = nb_size[d, ])
    else       rpois(N, lambda = kappa[d, ])
    if (!is.null(pi_m)) y[runif(N) < pi_m[d, ]] <- 0L   # structural zeros
    y_rep[d, ] <- y
  }
  
  list(y = sd$n, y_rep = y_rep, kappa = kappa, nb_size = nb_size,
       pi = pi_m, is_nb = is_nb, draw_idx = idx, sd = sd)
}

# ---------------------------------------------------------------------
# 2. Randomised quantile (Dunn-Smyth) residuals.
#    Exactly standard normal under a correct model, so their SD should be
#    1 in every season -- that is the calibration check.
# ---------------------------------------------------------------------
ds_cdf <- function(y, ps, draw) {
  k <- ps$kappa[draw, ]
  if (ps$is_nb) {
    lo <- pnbinom(y - 1, mu = k, size = ps$nb_size[draw, ])
    hi <- pnbinom(y,     mu = k, size = ps$nb_size[draw, ])
  } else {
    lo <- ppois(y - 1, lambda = k); hi <- ppois(y, lambda = k)
  }
  if (!is.null(ps$pi)) {                       # zero-inflated mixture
    p <- ps$pi[draw, ]
    lo <- ifelse(y == 0, 0, p + (1 - p) * lo)
    hi <- p + (1 - p) * hi
  }
  list(lo = lo, hi = hi)
}

ds_residuals <- function(ps, draw = 1, y = NULL) {
  if (is.null(y)) y <- ps$y
  b <- ds_cdf(y, ps, draw)
  qnorm(pmin(pmax(runif(length(y), b$lo, b$hi), 1e-10), 1 - 1e-10))
}

# ---------------------------------------------------------------------
# 3. Per-season residual SD -- the calibration diagnostic.
#    Averaged over draws, because one draw is noisy.
# ---------------------------------------------------------------------
resid_sd_by_season <- function(ps, n_rep = 50) {
  yr <- ps$sd$year_idx
  m <- sapply(sample(nrow(ps$y_rep), min(n_rep, nrow(ps$y_rep))), function(d)
    tapply(ds_residuals(ps, draw = d), yr, sd))
  rowMeans(m)
}

# ---------------------------------------------------------------------
# 4. Discrepancy statistics and Bayesian p-values
# ---------------------------------------------------------------------
ppc_pvalues <- function(ps) {
  stats <- list(prop_zero = function(v) mean(v == 0), maximum = max,
                sd_counts = sd, mean_count = mean,
                q95 = function(v) as.numeric(quantile(v, .95)),
                n_over_100 = function(v) sum(v > 100))
  res <- do.call(rbind, lapply(names(stats), function(nm) {
    f <- stats[[nm]]; T_obs <- f(ps$y); T_rep <- apply(ps$y_rep, 1, f)
    data.frame(statistic = nm, observed = T_obs, rep_median = median(T_rep),
               rep_lo = quantile(T_rep, .025), rep_hi = quantile(T_rep, .975),
               p_value = mean(T_rep >= T_obs))
  }))
  rownames(res) <- NULL
  res$flag <- ifelse(res$p_value < 0.025 | res$p_value > 0.975, "**", "")
  res
}

# ---------------------------------------------------------------------
# 5. Zero rate by day-of-season block -- the structural zeros check
# ---------------------------------------------------------------------
ppc_zero_by_day <- function(ps, nbin = 5) {
  b <- cut(ps$sd$day_idx, nbin)
  data.frame(bin = levels(b),
             observed  = as.numeric(tapply(ps$y == 0, b, mean)),
             predicted = as.numeric(tapply(colMeans(ps$y_rep == 0), b, mean))) |>
    transform(deficit_pp = 100 * (observed - predicted))
}

# ---------------------------------------------------------------------
# 6. Within-season residual autocorrelation
# ---------------------------------------------------------------------
ppc_autocorr <- function(ps, n_rep = 200, n_obs_draws = 20) {
  sdat <- ps$sd
  acf1 <- function(r) {
    df <- data.frame(y = sdat$year_idx, d = sdat$day_idx, r = r) |>
      group_by(y, d) |> summarise(r = mean(r), .groups = "drop") |> arrange(y, d)
    vals <- df |> group_by(y) |>
      summarise(a = if (n() > 5) cor(r[-n()], r[-1]) else NA_real_, .groups = "drop")
    mean(vals$a, na.rm = TRUE)
  }
  obs <- mean(sapply(sample(nrow(ps$y_rep), n_obs_draws), function(d) acf1(ds_residuals(ps, d))))
  rep <- sapply(seq_len(min(n_rep, nrow(ps$y_rep))), function(d)
    acf1(ds_residuals(ps, draw = d, y = ps$y_rep[d, ])))
  list(observed = obs, rep_median = median(rep),
       rep_interval = quantile(rep, c(.025, .975)), p_value = mean(rep >= obs))
}

# ---------------------------------------------------------------------
# 7. Plots
# ---------------------------------------------------------------------
ppc_plots <- function(ps) {
  sdat <- ps$sd
  p_lo <- apply(ps$y_rep, 2, quantile, .025)
  p_hi <- apply(ps$y_rep, 2, quantile, .975)
  p_md <- apply(ps$y_rep, 2, median)
  cover <- mean(sdat$n >= p_lo & sdat$n <= p_hi)
  df <- data.frame(obs = sdat$n, med = p_md, lo = p_lo, hi = p_hi,
                   day = sdat$day_idx, year = factor(sdat$year_idx),
                   resid = ds_residuals(ps, 1))
  list(
    coverage = cover,
    obs_pred = ggplot(df, aes(med, obs)) +
      geom_linerange(aes(xmin = lo, xmax = hi), colour = "grey75", alpha = .4) +
      geom_point(size = .6, alpha = .5) +
      geom_abline(slope = 1, intercept = 0, colour = "red") +
      labs(x = "Posterior predictive median", y = "Observed count",
           subtitle = sprintf("95%% predictive coverage = %.1f%% (nominal 95%%)",
                              100 * cover)) + theme_bw(),
    resid_day = ggplot(df, aes(day, resid)) +
      geom_hline(yintercept = 0, colour = "red") +
      geom_point(size = .5, alpha = .3) +
      geom_smooth(method = "loess", se = TRUE, span = .4) +
      labs(x = "Day of season", y = "Randomised quantile residual") + theme_bw(),
    resid_season = ggplot(df, aes(sample = resid)) +
      stat_qq(size = .4) + stat_qq_line(colour = "red") +
      geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
      facet_wrap(~ year, scales = "free") +
      labs(subtitle = "Per-season QQ; dashed line is 1:1") + theme_bw(base_size = 7)
  )
}

# ---------------------------------------------------------------------
# 8. Wrapper
# ---------------------------------------------------------------------
ppc_richards <- function(fit, sd, n_draws = 500, seed = 1) {
  ps <- ppc_setup(fit, sd, n_draws, seed)
  list(setup = ps, pvalues = ppc_pvalues(ps), autocorr = ppc_autocorr(ps),
       resid_sd = resid_sd_by_season(ps), zero_by_day = ppc_zero_by_day(ps),
       plots = ppc_plots(ps))
}