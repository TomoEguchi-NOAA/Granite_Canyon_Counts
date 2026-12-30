# Running one or all models in STAN
# 
# Translation of the JAGS Richards model to Stan is possible because 
# if N ~ Poisson(A) and n | N ~ Binomial(N, p), then n ~ Poisson(Ap) exactly;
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
min.dur <- 60 #10 #85 #
Run.date <- Sys.Date()

# These are the ending year of each season - for example, 2022 in the following vector indicates
# for the 2021/2022 season. These data were extracted using Extract_Data_All_v2.Rmd
# Data prior to the 2009/2010 season are in Laake's ERAnalayis package. 
years <- c(2008, 2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024, 2025, 2026)

data.version <- "v3"
data.dir <- paste0("RData//", toupper(data.version), "_Dec2026")
max.day <- 100

# As of late December 2026, we don't need to go through JAGS input to create
# a Stan data structure
# jags.input <- NoBUGS_Jags_input(min.dur = min.dur, 
#                                 years = years, 
#                                 data.dir = data.dir, 
#                                 max.day = max.day, 
#                                 obs.n.min = 10, N.obs = 10)
# 
# jags.data <- jags.input$jags.data

# // ---- MODEL STRUCTURE (Table 1) ---------------------------------------
#   //   S1_by_season  S2_by_season  likelihood_NB      model
# //        1             1              0/1          M1a1 / M1a2
# //        0             0              0/1          M2a1 / M2a2
# //        1             0  
#             0/1          M3a1 / M3a2
# //        0             1              0/1          M4a1 / M4a2

# To run all models, keep the following three lines:
S1.vec <- c(1, 0)
S2.vec <- c(1, 0)
lkhd.NB.vec <- c(1,0)
# zi_mode 0: No Zero inflation, 1: Constant zero inflation, 2: linear model wrt mean expected counts
zi_mode <- c(0, 1, 2)

# To run a specific model, USE Run_StanRichards_OneModel.R

# all models were fit into one file (mod5_ZI) with various switches:
#model.version <- "mod5_ZI"
# Now we have mod6, which includes all mod5 plus NB-1 as well as NB phi by era
model.version <- "mod6"

estimate_gamma <- 0  # 0: fixed at 1.0 or 1: estimated
separate_gamma <- 0  # 0: one gamma, 1: two gammas
if (estimate_gamma == 0){
  gamma.n <- "0gamma"
} else if (estimate_gamma == 1){
  if (separate_gamma == 0){
    gamma.n <- "1gamma"
  } else {
    gamman.n <- "2gamma"
  }
}

# This input is not used here - use the OneModel version. 
era_of_year <- rep(1, 23 + length(years))
                   
file <- file.path(paste0("models//model_Richards_HSSM_", model.version, ".stan"))
#model <- list()
#m <- 1

for (S1 in 1:length(S1.vec)){
  S1_by_season <- ifelse(S1.vec[S1] == 1, 1, 0)
  for (S2 in 1:length(S2.vec)){
    S2_by_season <- ifelse(S2.vec[S2] == 1, 1, 0)
    for (lkhd in 1:length(lkhd.NB.vec)){
      for (zi in 1:length(zi_mode)){
        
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
        out.file <- paste0("Richards_HSSM_", model.version, "_", 
                           model, "_", 
                           gamma.n, "_", 
                           "ZI", zi_mode[zi], "_stan")
        
        print(paste0("Running ", out.file))
        
        #m <- m + 1
        # Compile with aggressive C++ optimization flags
        mod <- cmdstan_model(file, 
                             cpp_options = list(stan_threads = TRUE, 
                                                O = 3))
        
        stan.input <- make.stan.input(min.dur = min.dur, 
                                      years = years, 
                                      data.dir = data.dir,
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
                                      zi_mode = zi_mode[zi],
                                      estimate_gamma = estimate_gamma,
                                      era_of_year = era_of_year,
                                      version = data.version)
        
        n_year <- stan.input$stan.data$n_year
        n_observer <- stan.input$stan.data$n_observer
        sd <- stan.input$stan.data
        
        #mod <- cmdstan_model(file)
        if (!file.exists(paste0("RData//", out.file, ".rds"))){
          tic <- Sys.time()
          fit_stan <- mod$sample(
            data            = sd,
            init            = stan_init_fn,
            chains          = 4,
            parallel_chains = 4,
            threads_per_chain = 2,
            iter_warmup     = 1500,
            iter_sampling   = 2000,
            adapt_delta     = 0.95,
            max_treedepth = 12  
          )
          
          toc <- Sys.time() - tic
          check_fit(fit_stan, sd, 
                    paste0(model, "_", 
                           gamma.n, "_", 
                           "_ZI", zi_mode[zi]))
          
          fit_stan$save_object(file = paste0("RData//", out.file, ".rds"))
          saveRDS(list(model.file = file,
                       stan.input = stan.input,
                       init_fn = stan_init_fn(),
                       System = Sys.getenv(),
                       Run.date = Sys.Date(),
                       Run.time = toc),
                  file = paste0("RData//", out.file, "_info.rds"))
        }
      } 
    }
  }
}


