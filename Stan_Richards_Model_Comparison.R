# Comparing all models in STAN
# 
#  Collects Stan runs and compares results. Do posterior predictive checks on
#  all models. 
#  
# To summarize sensitivity analyses, use Summary_Stan_Sensitivity.R
# 
# This script was converted from Stan_Richards_AllData.R
# 

rm(list = ls())
library(tidyverse)
library(posterior)
library(bayesplot)

source("Granite_Canyon_Counts_fcns.R")
#source("ppc_richards_hssm.R")

#min.dur <- 60 #10 #85 #
#Run.date <- Sys.Date()

# The following was needed to avoid filling up the hard drive of the laptop:
#RData.dir <- "M://R//Granite_Canyon_Counts//RData//"

RData.dir <- "D://R//Granite_Canyon_Counts//RData//"
# These are the ending year of each season - for example, 2022 in the following vector indicates
# for the 2021/2022 season. These data were extracted using Extract_Data_All_v2.Rmd
# Data prior to the 2009/2010 season are in Laake's ERAnalayis package. 
#years <- c(2008, 2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024, 2025, 2026)
#data.dir <- "RData//V2.1_May2026"
#max.day <- 100
# 
# 
# stan.input <- make.stan.input(min.dur = min.dur, 
#                               years = years, 
#                               data.dir = "RData//V2.1_May2026",
#                               laake.data.path = "Data//",
#                               max.day = max.day, 
#                               N.obs = 10, 
#                               laake.cache.dir = "RData//",
#                               raw = FALSE, 
#                               raw.dir = "Data//", 
#                               max.dur = 95,
#                               double.obs.years = c(2010, 2011),
#                               S1_by_season = S1_by_season,
#                               S2_by_season = S2_by_season,
#                               zi_mode = zi_mode,
#                               estimate_gamma = estimate_gamma)

# Jags is not used any longer
# jags.input <- NoBUGS_Jags_input(min.dur = min.dur, 
#                                 years = years, 
#                                 data.dir = data.dir, 
#                                 max.day = max.day, 
#                                 obs.n.min = 10, N.obs = 10)
# 
# jags.data <- jags.input$jags.data
#start.years <- stan.input$start.years

#stan.data <- create.stan.data(jags.data = jags.data)

# // ---- MODEL STRUCTURE (Table 1) ---------------------------------------
#   //   S1_by_season  S2_by_season  likelihood_NB      model
# //        1             1              0/1          M1a1 / M1a2
# //        0             0              0/1          M2a1 / M2a2
# //        1             0              0/1          M3a1 / M3a2
# //        0             1              0/1          M4a1 / M4a2

# ZI0 and ZI1 indicate without or with constant probability zero-inflation model

model.version <- "mod6"
# Model comparison is done with zero and one gamma parameter. 
# Zero inflated models with a linear function (ZI2) are use as a 
# refinement given the excessive zeros found in the best model
models <- c("M1a1_0gamma_ZI0", "M2a1_0gamma_ZI0",
            "M3a1_0gamma_ZI0", "M4a1_0gamma_ZI0",
            "M1a2_0gamma_ZI0", "M2a2_0gamma_ZI0",
            "M3a2_0gamma_ZI0", "M4a2_0gamma_ZI0",
            "M1a1_1gamma_ZI0", "M2a1_1gamma_ZI0",
            "M3a1_1gamma_ZI0", "M4a1_1gamma_ZI0",
            "M1a2_1gamma_ZI0", "M2a2_1gamma_ZI0",
            "M3a2_1gamma_ZI0", "M4a2_1gamma_ZI0",
            "M1a1_0gamma_ZI1", "M2a1_0gamma_ZI1",
            "M3a1_0gamma_ZI1", "M4a1_0gamma_ZI1",
            "M1a2_0gamma_ZI1", "M2a2_0gamma_ZI1",
            "M3a2_0gamma_ZI1", "M4a2_0gamma_ZI1",
            "M1a1_1gamma_ZI1", "M2a1_1gamma_ZI1",
            "M3a1_1gamma_ZI1", "M4a1_1gamma_ZI1",
            "M1a2_1gamma_ZI1", "M2a2_1gamma_ZI1",
            "M3a2_1gamma_ZI1", "M4a2_1gamma_ZI1")
#models <- c("M1a2_0gamma_mod6_ZI0", "M1a2_1gamma_mod6_ZI0",
#             "M1a2_0gamma_mod6_ZI1", "M1a2_1gamma_mod6_ZI1",
#             "M1a2_1gamma_mod6_ZI2", "M1a2_2gamma_mod6_ZI2")
# #            "M1a2_1gamma_mod5_ZI1", "M1a2_1gamma_mod5_ZI2")

for (k in 1:length(models)) {
  stan.file <- paste0("Richards_HSSM_", model.version, "_",
                      models[k], "_stan")
  if (!file.exists(paste0(RData.dir, stan.file, ".rds")))
    stop(paste0("File ", stan.file, " does not exist"))
}
# Parameters to monitor for Poisson models:
params.a1.stan <- c("S1", "S2", "P",
                    "sigma_proc_P", "Corrected_Est",
                    "Max", "log_N_latent",
                    "peak_day_decade", "beta1_P")

# Negative Binomial model has the over dispersion parameter
params.a2.stan <- c(params.a1.stan, "phi")

diag.summary <- LOO.out  <- list()
#zi_mode <- 1
#<- stan.global.summary <- ppc.res
k <- 9
out.file.name <- paste0(RData.dir, "Stan_Richards_Model_Comparison.rds")
if (!file.exists(out.file.name)){

  for (k in 1:length(models)) {
    stan.file <- paste0("Richards_HSSM_", model.version, "_",
                        models[k], "_stan")
    
    #mod <- cmdstan_model(file)
    fit_stan <- readRDS(paste0(RData.dir, stan.file, ".rds"))
    
    # if (length(grep("a1", models[k])) > 0) params <- params.a1.stan
    # if (length(grep("a2", models[k])) > 0) params <- params.a2.stan
    # 
    # # If zero-inflated, may have one or two extra parameters:
    # if (length(grep("ZI1", models[k])) > 0) 
    #   params <- c(params, "zi_a")
    # if (length(grep("ZI2", models[k])) > 0) 
    #   params <- c(params, "zi_a", "zi_b")
    # if (length(grep("1gamma", models[k])) > 0) 
    #   params <- c(params, "gamma_free")
    
    # The default zi_mode = 1. So, mod4 runs have to set zi_mode = 0
    #if (length(grep("ZI0", models[k])) == 0) zi_mode = 0
    
    #stan.info <- readRDS(paste0(RData.dir, out.file, "_info.rds"))
    #stan.data <- stan.info$stan.input$stan.data
    #stan.data$zi_mode <- zi_mode
    
    LOO.out[[k]] <- fit_stan$loo()
    # stan.global.summary[[k]] <- fit_stan$summary(
    #   variables = params,
    #   default_summary_measures(), 
    #   default_convergence_measures(),
    #   extra_quantiles = ~quantile2(., probs = c(0.025, 0.975)))
    
    diag.summary[[k]] <- fit_stan$diagnostic_summary()
    
    # res$pvalues
    # res$autocorr
    # res$plots$resid_day
  }
  
  models.out <- list(models = models,
                     #ppc = ppc.res,
                     LOO = LOO.out,
                     diag = diag.summary)
  
  saveRDS(models.out, file = out.file.name) 
} else {
  models.out <- readRDS(file = out.file.name)
}

diag.summary <- models.out$diag
LOO.out <- models.out$LOO
# ppc.res <- models.out$ppc
# stan.global.summary <- models.out$summary
# 
rm(list = "models.out")
# 
# ### find the best model:
# 
diag.n_divergent.df <- do.call(rbind,
                               lapply(diag.summary,
                                      FUN = function(x) x$num_divergent)) %>%
  as.data.frame()

# if any of the entries in the above dataframe is >>0, uncomment the following chunk:
# diag.n_divergent.df$Model <- as.vector(models)
# 
diag.n_max_treedepth.df <- do.call(rbind,
                               lapply(diag.summary, FUN = function(x) x$num_max_treedepth)) %>%
  as.data.frame()
diag.n_max_treedepth.df$Model <- as.vector(models)

diag.ebfmi.df <- do.call(rbind,
                         lapply(diag.summary, FUN = function(x) x$ebfmi)) %>%
  as.data.frame()
diag.ebfmi.df$Model <- as.vector(models)
##################################################################################

LOOIC.df <- do.call(rbind, lapply(LOO.out, FUN = function(x) x$estimates["looic",])) %>%
  as.data.frame()
LOOIC.df$Model <- as.vector(models)

LOOIC.df %>%
  select(Model, Estimate, SE) %>%
  mutate(dLOOIC = Estimate- min(Estimate),
         rownames_to_column(.,var = "ID")) %>% #-> tmp
  arrange(by = dLOOIC) -> LOOIC.df
 
Top.3 <- LOOIC.df[1:3, "ID"] %>%
  as.numeric()

loo::loo_compare(LOO.out[Top.3]) %>%
  data.frame() %>%
  mutate(Model = LOOIC.df[1:3, "Model"],
         dLOOIC = looic - min(looic))-> loo.comp.df
# 
# # Convergence statistics for the top 4 models
# top.4.global.summary <- stan.global.summary[Top.4]
# top.4.global.summary <- Map(cbind, top.4.global.summary, model = Top.4)
# 
# top.4.pareto.k <- lapply(LOO.out[Top.4], 
#                    FUN = function(x) x$diagnostics$pareto_k)
# 
# top.4.big.pareto.k <- do.call(cbind, top.4.pareto.k) %>%
#   apply(MARGIN = 2, FUN = function(x) length(which(x > 0.7)))
# 
# top.4.global.summary.df <- do.call(rbind, top.4.global.summary) 
# 
# top.4.global.summary.df %>%
#   group_by(model) %>%
#   summarize(n.big.rhat = length(which(rhat > 1.01)),
#             min.ESS.bulk = min(ess_bulk, na.rm = T), 
#             min.ESS.tail = min(ess_tail, na.rm = T)) %>%
#   mutate(n.big.Pareto = top.4.big.pareto.k,
#          Model = models[Top.4]) -> summary.conv
# 
# loo.comp.df %>%
#   left_join(summary.conv, by = "Model") -> conv.stats
# 
# if (!file.exists(paste0(RData.dir, "LOO_compare.rds")))
#   saveRDS(conv.stats, paste0(RData.dir, "LOO_compare.rds"))
# 
# 
# best.model <- Top.4[1]    
# best.model.name <- models[best.model]
# 


# 
# # Bring in the data for the best fit model - some switches in the data list 
# # are different among models:
# # fit.info <- readRDS(paste0("RData//Richards_HSSM_", best.model.name, "_stan_info.rds"))
# # stan.data <- fit.info$stan.data
# 
# which(pk > 0.7)
# if (length(which(pk>0.7)) > 0){
#   sd <- stan.data
#   data.frame(day = sd$day_idx, 
#              year = sd$year_idx, 
#              n = sd$n)[which(pk > 0.7), ]
#   
# }

