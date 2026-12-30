# Running one model in STAN
# 
# This was changed to run mod6. 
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
data.dir <- "RData//V3_Dec2026"
max.day <- 100

RData.dir <- "D://R//Granite_Canyon_Counts//RData//"
model.version <- "mod6"

# Bring in one stan data 
stan.info <- readRDS(paste0(RData.dir,
                            "Richards_HSSM_mod6_M1a2_2gamma_NB1_ZI2_2era_stan_info.rds"))

start.years <- stan.info$stan.input$start.years
# // ---- MODEL STRUCTURE (Table 1) ---------------------------------------
#   //   S1_by_season  S2_by_season  likelihood_NB      model
# //        1             1              0/1          M1a1 / M1a2
# //        0             0              0/1          M2a1 / M2a2
# //        1             0              0/1          M3a1 / M3a2
# //        0             1              0/1          M4a1 / M4a2
likelihood_NB <- 1  # 0: Poisson, 1: Negative Binomial
S1_by_season <- 1
S2_by_season <- 1

# zi_mode 0: No Zero inflation, 1: Constant zero inflation, 2: linear model wrt mean expected counts
zi_mode <- 2  
estimate_gamma <- 1  # Whether or not to estimate gamma
separate_gamma <- 0  # whether of not to have two independent gammas on two sides of Richards function
if (estimate_gamma == 0){
  gamma.n <- "0gamma"
} else if (estimate_gamma == 1){
  if (separate_gamma == 0){
    gamma.n <- "1gamma"
  } else {
    gamman.n <- "2gamma"
  }
}

var_fun     <-  1     # 0 = NB2 (current), 1 = NB1 (linear variance)
NB.model <- ifelse(var_fun == 0, "NB2", "NB1")

omega_max   <-  20    # For NB1 model. 
phi_by_era  <-  0     # 0 or 1 = one dispersion value per era

# when phi_by_era == 0, the following two do not matter
n_era       <-  1    # Define the number of era
era_of_year <-  rep(1, 23 + length(years))  # set index for n_era.
#era_of_year = as.integer(start.years >= 1987) + 1L # 1L to keep the vector as integers
era.n <- paste0(n_era, "era")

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
                              zi_mode = zi_mode,
                              estimate_gamma = estimate_gamma,
                              separate_gamma = separate_gamma,
                              var_fun = var_fun,
                              omega_max = omega_max,
                              phi_by_era = phi_by_era,
                              n_era = n_era,
                              era_of_year = era_of_year)

# all models were fit into one file with various switches:
model.file <- file.path("models//model_Richards_HSSM_mod6.stan")
#model <- paste0("M1a2_1gamma_mod6_NB2_ZI2_2eras")
model.lkhd <- ifelse(likelihood_NB == 1, "a2", "a1")      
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
                   NB.model, 
                   "_ZI", zi_mode, "_",
                   era.n, "_stan")

# Compile with aggressive C++ optimization flags
mod <- cmdstan_model(model.file, 
                     cpp_options = list(stan_threads = TRUE, 
                                        O = 3))

n_year <- stan.input$stan.data$n_year
n_observer <- stan.input$stan.data$n_observer
sd <- stan.input$stan.data

#mod <- cmdstan_model(file)
if (!file.exists(paste0(RData.dir, out.file, ".rds"))){
  tic <- Sys.time()
  fit_stan <- mod$sample(
    data            = stan.input$stan.data,
    init            = stan_init_fn,
    chains          = 4,
    parallel_chains = 4,
    threads_per_chain = 2,
    iter_warmup     = 1500,
    iter_sampling   = 2000,
    adapt_delta     = 0.97,
    max_treedepth = 12
  )
  
  toc <- Sys.time() -  tic
  check_fit(fit_stan, sd, 
            paste0(model, "_", estimate_gamma, 
                   "gamma_", model.version, "_ZI", zi_mode))
  
  fit_stan$save_object(file = paste0(RData.dir, out.file, ".rds"))
  
  saveRDS(list(model.file = file,
               stan.input = stan.input,
               init_fn = stan_init_fn(),
               System = Sys.getenv(),
               Run.date = Sys.Date(),
               Run.time = toc),
          file = paste0(RData.dir, out.file, "_info.rds"))
  
} else {
  fit_stan <- readRDS(paste0(RData.dir, out.file, ".rds"))
}


