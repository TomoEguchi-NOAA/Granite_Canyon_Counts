#ppc_Stan_out.R
#
# Conducts posterior predictive checks on Stan models

rm(list = ls())
library(tidyverse)
library(posterior)
library(bayesplot)

source("Granite_Canyon_Counts_fcns.R")
source("ppc_richards_hssm.R")

# The following was needed to avoid filling up the hard drive of the laptop:
RData.dir <- "M://R//Granite_Canyon_Counts//RData//"

models <- c("M1a2_1gamma_mod5_ZI2",
            "M1a2_1gamma_mod6_NB1_ZI2",
            "M1a2_1gamma_mod6_NB2_ZI2_2eras")
            
# --- Posterior Predictive Simulation Loop ---
# res$autocorr is the key one. Within-season lag-1 autocorrelation of daily-averaged 
# residuals, compared against the same statistic computed on replicate datasets. 
# If the Richards curve were too rigid to track the migration, residuals would 
# come in same-signed runs along the season and the observed autocorrelation 
# would exceed the replicate distribution. If the observed value sits inside 
# the replicate interval, it is a direct evidence the curve is flexible enough.

# plots$resid_day is the same thing visually. A flat loess through residuals 
# against day-of-season says the curve captures the shape; systematic 
# curvature — a dip at the peak, say — would say it doesn't.

# pvalues covers proportion of zeros, maximum, SD, mean, and the upper tail. 
# The flag column marks anything outside [0.025, 0.975].

# plots$coverage gives the empirical coverage of 95% predictive intervals. 
# This is the cleanest single number for the Results — if it lands near 95%, 
# the observation model is calibrated. It also detects Poisson vs NB 
# automatically by looking for phi[1], so run it unchanged across all 
# eight models. Worth doing: comparing coverage and the zeros p-value between 
# M1a1 and M1a2 is a much more direct justification for the negative binomial 
# than ΔLOOIC is.

# plots$resid_season faceted QQ plots will show whether any particular season 
# fits badly. Worth checking against the ones with sparse effort, and 
# especially 2025/2026.

# I increase the n_draws to 1500. Results seem to change if not enough samples
# are drawn. 1500 seems to be in a good place.

ppc.res <- corrected.N <- list()
for (k in 1:length(models)){
  stan.file <- paste0("Richards_HSSM_", models[k], "_stan")
  
  #mod <- cmdstan_model(file)
  fit_stan <- readRDS(paste0(RData.dir, stan.file, ".rds"))
  stan.info <- readRDS(paste0(RData.dir, stan.file, "_info.rds"))
  stan.data <- stan.info$stan.input$stan.data
  
  ppc.res[[k]] <- ppc_richards(fit_stan, stan.data, n_draws = 1500)
  corrected.N[[k]] <- fit_stan$summary("Corrected_Est")$mean
}

all.pvalues.list <- lapply(ppc.res, FUN = function(x) x$pvalues)
all.pvalues <- do.call("rbind", 
                       all.pvalues.list) %>%
  mutate(Model = rep(models, each = nrow(ppc.res[[1]]$pvalues)))

all.pvalues.col <- do.call("cbind", 
                           lapply(all.pvalues.list, 
                                  FUN = function(x) x$rep_median)) %>%
  as.data.frame() %>%
  mutate(observed = all.pvalues.list[[1]]$observed)

# Following Claude's recommendations:
# Examining the residual per season for the best model
idx <- 1
ppc.res[[idx]]$plots$resid_season
ppc.res[[idx]]$setup->ps
sd <- ps$sd
p_lo <- apply(ps$y_rep, 2, quantile, .025)
p_hi <- apply(ps$y_rep, 2, quantile, .975)
p_md <- apply(ps$y_rep, 2, median)
cover <- mean(sd$n >= p_lo & sd$n <= p_hi)
 
df <- data.frame(obs = sd$n, 
                 med = p_md, 
                 lo = p_lo, 
                 hi = p_hi,
                 day = sd$day_idx, 
                 year = factor(sd$year_idx),
                 resid = ds_residuals(ps, 1))

tapply(df$resid, df$year, sd)

wl   <- tapply(sd$watch_length, sd$year_idx, mean)
kbar <- tapply(ps$kappa[1, ],   sd$year_idx, mean)
rsd  <- tapply(df$resid, df$year, sd)
cor(rsd, wl); 
cor(rsd, kbar); 
since.1987 <- stan.info$stan.input$start.years >= 1987
cor(rsd, as.numeric(since.1987))
summary(lm(rsd ~ log(kbar) + I(since.1987)))
