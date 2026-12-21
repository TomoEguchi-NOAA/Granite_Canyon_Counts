# Running one or all models in STAN
# 
# In this version (v2), data are converted to the Stan input format
# without going through JAGS input. Several functions were created
# by Claude to make this possible. Those functions are in 
# Granite_Canyon_Counts_fcns.R. 2026-12-09
# 
# Translation of the JAGS Richards model to Stan is possible because 
# if N ~ Poisson(A) and n | N ~ Binomial(N, p), then n ~ Poisson(Ap);
# 
# The manuscript's whole argument for single-observer estimation rests on anchoring 
# baseline detection at 0.80 via an informative prior — but this code doesn't do that. 
# With N and p both free and only single-observer counts, the ridge is essentially 
# flat, and the sampler will wander along it forever. This alone could account for 
# the failure independently of the clamp. Corrected to a normal prior centered at 
# logit(0.80) = 1.3863, with the SD passed as data - can do sensitivity analysis. 
# SD of the detection probability was set at 0.1622 as the default.
# 
# 
rm(list = ls())
library(tidyverse)
library(posterior)

# Need to install cmdnstanr from the Stan package repo:
# # Tell R to look at the Stan repository instead of CRAN
#install.packages("cmdstanr", repos = c("https://mc-stan.org/r-packages/", getOption("repos")))
library(cmdstanr)

# This downloads and builds the C++ toolchain Stan needs to run fast
#check_cmdstan_toolchain(fix = TRUE) # Verifies you have a C++ compiler
#install_cmdstan(cores = 4)          # Downloads and installs CmdStan

source("Granite_Canyon_Counts_fcns.R")

# Create data input for JAGS - this will have to be changed later:
# Minimum length of observation periods in minutes
# This was changed in December 2026. Now stan input is created 
# without using Jags input
min.dur <- 60 #10 #85 #
Run.date <- Sys.Date()

# These are the ending year of each season - for example, 2022 in the following vector indicates
# for the 2021/2022 season. These data were extracted using Extract_Data_All_v2.Rmd
# Data prior to the 2009/2010 season are in Laake's ERAnalayis package. 
years <- c(2008, 2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024, 2025, 2026)
data.dir <- "RData//V2.1_May2026"
max.day <- 100

# // ---- MODEL STRUCTURE (Table 1) ---------------------------------------
#   //   S1_by_season  S2_by_season  likelihood_NB      model
# //        1             1              0/1          M1a1 / M1a2
# //        0             0              0/1          M2a1 / M2a2
# //        1             0              0/1          M3a1 / M3a2
# //        0             1              0/1          M4a1 / M4a2

# To run all models, keep the following three lines:
S1.vec <- c(1, 0)
S2.vec <- c(1, 0)
lkhd.NB.vec <- 0 # c(1,0)

# The following was needed to avoid filling up the hard drive of the laptop:
RData.dir <- "M://R//Granite_Canyon_Counts//RData//"

# all models were fit into one file (mod5_ZI) with various switches:
model.version <- "mod5_ZI"

zi <- c(0, 1, 2) # 0, 1, or 2
# zi = 0: No zero-inflation added
# zi = 1: logit(psi) = alpha_0. Constant probability of structural zeros
# zi = 2: logit(psi) = alpha_0 + alpha_1 * (kappa - mean(kappa)). Structural zeros
# is a function of the centered expected counts.

gammas <- c(0, 1)  # 0, 1 or 2 (2 does not do well - tested in sensitivity)
# gammas = 0: the gamma parameter of the Richards function is fixed at 1.0
# gammas = 1: One gamma parameter for both sides of the Richards function
# gammas = 2: Two independent gamma parameters for C1 and C2.

file <- file.path(paste0("models//model_Richards_HSSM_", model.version, ".stan"))

for (k_zi in 1:length(zi)){
  zi_mode <- zi[k_zi]
  for (k_gammas in 1:length(gammas)){
    
    if (gammas[k_gammas] == 0){
      estimate_gamma <- 0
      separate_gamma <- 0
    } else if (gammas[k_gammas] == 1){
      estimate_gamma <- 1
      separate_gamma <- 0
    } else if (gammas[k_gammas] == 2){
      estimate_gamma <- 1
      separate_gamma <- 1
    }

    for (S1 in 1:length(S1.vec)){
      S1_by_season <- ifelse(S1.vec[S1] == 1, 1, 0)
      for (S2 in 1:length(S2.vec)){
        S2_by_season <- ifelse(S2.vec[S2] == 1, 1, 0)
        for (lkhd in 1:length(lkhd.NB.vec)){
          likelihood_NB <- ifelse(lkhd.NB.vec[lkhd] == 1, 1, 0)
          model.lkhd <- ifelse(lkhd.NB.vec[lkhd] == 1, "a2", "a1")      
          if (S1_by_season == 1 & S2_by_season == 1){
            model.M <- "M1"
          } else if (S1_by_season == 1 & S2_by_season == 0){
            model.M <- "M3"
          } else if (S1_by_season == 0 & S2_by_season == 1){
            model.M <- "M4"
          } else {
            model.M <- "M2"
          }
          
          model <- paste0(model.M, model.lkhd)
          out.file <- paste0("Richards_HSSM_", model, "_", gammas[k_gammas], 
                             "gamma_", model.version, zi_mode, "_stan")
          
          #m <- m + 1
          # Compile with aggressive C++ optimization flags
          mod <- cmdstan_model(file, 
                               cpp_options = list(stan_threads = TRUE, 
                                                  O = 3))
          
          stan.input <- make.stan.input(min.dur = min.dur, 
                                        years = years, 
                                        data.dir = "RData//V2.1_May2026",
                                        laake.data.path = "Data//",
                                        max.day = max.day, 
                                        N.obs = 10, 
                                        laake.cache.dir = "RData//",
                                        raw = FALSE, 
                                        raw.dir = "Data//", 
                                        max.dur = 95,
                                        double.obs.years = c(2010, 2011),
                                        likelihood_NB = likelihood_NB,
                                        S1_by_season = S1_by_season,
                                        S2_by_season = S2_by_season,
                                        zi_mode = zi_mode,
                                        estimate_gamma = estimate_gamma,
                                        separate_gamma = separate_gamma)
          
          n_year <- stan.input$stan.data$n_year
          n_observer <- stan.input$stan.data$n_observer
          sd <- stan.input$stan.data
          
          #mod <- cmdstan_model(file)
          if (!file.exists(paste0(RData.dir, out.file, ".rds"))){
            tic <- Sys.time()
            fit_stan <- mod$sample(
              data            = sd,
              init            = stan_init_fn,
              chains          = 4,
              parallel_chains = 4,
              threads_per_chain = 2,
              iter_warmup     = 1500,
              iter_sampling   = 2000,
              adapt_delta     = 0.90  
            )
            
            toc <- Sys.time() - tic
            
            fit_stan$save_object(file = paste0(RData.dir, out.file, ".rds"))
            
            saveRDS(list(model.file = file,
                         stan.input = stan.input,
                         #jags.data = stan.input$jags.data,
                         init_fn = stan_init_fn(),
                         System = Sys.getenv(),
                         Run.date = Sys.Date(),
                         Run.time = toc),
                    file = paste0(RData.dir, out.file, "_info.rds"))
            
          } 
        }
      }
    }
    
  }
}




