#WinBUGS_ver3.R
# Changed Rmd file to a simple script


rm(list=ls())
#library(R2jags)
library(abind)
library(R2WinBUGS)
library(tidyverse)

source("Granite_Canyon_Counts_fcns.R")

## check to see if observer IDs are correct:
# source("observers_by_season.R")
# r <- observers_by_season(c(2008, 2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024, 2025, 2026),
#                          in.dir = "Data/", 
#                          obs.list.file = "Data/ObserverList2026.csv")
# #r$summary    # every observer and season: watches, days, first and last day
# 
# source("check_observers.R")
# check_observers("RData/V3_Dec2026", 
#                 years = c(2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024, 2025, 2026),
#                 min.dur = 60, version = "v3", 
#                 obs.list.file = "Data/ObserverList2026.csv")

## Observer check end

WinBUGS.dir <- paste0(Sys.getenv("HOME"), "/WinBUGS14")

#source("GrayWhaleAbundace_fcns.R")

# data.dir refers to the output directory of Extract_Data_All_v2.Rmd
# years in this function refers to the years for which raw data were available
# and Extract_Data_All_v2.Rmd was run. The 2006/2007 and 2007/2008 data were not
# available. 
# min.dur is the minimum duration of a observation period - this is in the
# file names in data.dir, e.g., min85, min30. 
# 2026-12-21: data extracted with extract_data_v3.R (files out_<year>_min<dur>_Tomo_v3.rds)
WinBUGS.input <- data2WinBUGS_input(data.dir = "RData/V3_Dec2026",
                                    years = c(2010, 2011, 2015, 2016, 2020, 
                                              2022, 2023, 2024, 2025, 2026),
                                    min.dur = 60, # one of 10, 30, 85 or any other that was used in extract_data_v3.R
                                    version = "v3")

# WinBUGS.input <- data2WinBUGS_input(data.dir = "RData/V2.1_Nov2024",
#                                     years = c(2010, 2011, 2015, 2016, 2020, 2022, 2023, 2024),
#                                     min.dur = 30)

# Good to run with 10k/6k as a practice run to see if WinBUGS completes computation.
# Then, increase iterations/burnin to 100k/60k. Sometimes... 100k returns unknown errors.
# 85k seems to have no problems. 

# MCMCparams <- list(n.iter = 85000, 
#                    n.thin = 50, 
#                    n.burnin = 50000, 
#                    n.chains = 5)

MCMCparams <- list(n.iter = 200, #100000, #
                   n.thin = 2, #50,  #80
                   n.burnin = 50, #60000, #
                   n.chains = 5)
# 
# This set runs quickly. Good to use this set to see if data and model are correct.
# MCMCparams <- list(n.iter = 200,
#                    n.thin = 2,
#                    n.burnin = 50,
#                    n.chains = 5)

n.samples <- ((MCMCparams$n.iter - MCMCparams$n.burnin)/MCMCparams$n.thin)*MCMCparams$n.chains

Run_Date <- Sys.Date()  
options(scipen = 999)  # to avoid having 1e+05 for 100000
out.file.name <- paste0("RData/WinBUGS_", min(WinBUGS.input$all.years), "to",
                        max(WinBUGS.input$all.years), "_v3_min", WinBUGS.input$min.dur,
                        "_", MCMCparams$n.iter, "_", Run_Date, ".rds")


parameters <- c("lambda","OBS.RF","OBS.Switch",
                "BF.Switch","BF.Fixed","VS.Switch",
                "VS.Fixed","mean.prob", 
                "Corrected.Est","Raw.Est","z",
                "com","sp","Daily.Est","mean.beta",
                "beta.sigma","beta","beta.sp","b.sp","sd.b.sp",
                "obs.prob")

if (!file.exists(out.file.name)){
  
  #Run time: 
  Start_Time<-Sys.time()
  
  BUGS_out <- bugs(data = WinBUGS.input$data,
                   inits = WinBUGS.input$inits,
                   parameters.to.save = parameters,
                   model.file="GW_Nmix_Orig.bugs",
                   n.chains = MCMCparams$n.chains,
                   n.iter = MCMCparams$n.iter, 
                   n.burnin = MCMCparams$n.burnin, 
                   n.thin = MCMCparams$n.thin,
                   debug = F,
                   bugs.directory = WinBUGS.dir,
                   DIC = FALSE)
  
  # 2023-03-03 (problem solved but leave the comments below for future reference)
  # ERROR: NIL dereference (read). According to the user manual, this error may
  # happen "at compilation in some circumstances when an inappropriate
  # transformation is made, for example an array into a scalar." 
  # (https://www.mrc-bsu.cam.ac.uk/wp-content/uploads/manual14.pdf)
  
  # DIC problems: Surprisingly, sometimes when getting a trap (including one with the very
  # informative title “NIL dereference (read)”), setting the argument DIC = FALSE in the bugs()
  # function has helped. (https://www.mbr-pwrc.usgs.gov/software/kerybook/AppendixA_list_of_WinBUGS_tricks.pdf)
  
  # I only changed the effort (Watch.Length) for this analysis using 30 minutes as the 
  # minimum observation duration. That changed the size of data arrays, which shouldn't be an issue. 
  
  # It turned out a new observer (JSD) was introduced when a shorter minimum was used to filter
  # observation period. "JSD" was only found in 2020 (200109_080043). Looking at data files for that week,
  # I suspect "JSD" was a typographic error of "JDS." I changed the data file.  
  # A strange thing happened for that day.
  # During the 0800 shift, JSD/JWG changed to SJC/JDS on 0900, then the shift continued until 0930. The new
  # cutoff time (30 min) picked up the first (1 hr) and the second (30 min) as separate observation periods.
  
  # 2024-12-13 Running with 10-min minimum watch duration. Undefined real results error. 
  
  Run_Time <- Sys.time() - Start_Time
  Ver2.results <-list(BUGS.input = WinBUGS.input,
                      BUGS.out = BUGS_out,
                      MCMCparams = MCMCparams,
                      Run_Time = Run_Time,
                      Run_Date = Run_Date,
                      Sys.info = Sys.info())
  
  saveRDS(Ver2.results, file = out.file.name)
  
} else {
  Ver2.results <- readRDS(out.file.name)
}


# Extract estimated counts
Daily.Est <- Ver2.results$BUGS.out$sims.list$Daily.Est
sp <- Ver2.results$BUGS.out$sims.list$sp
com <- Ver2.results$BUGS.out$sims.list$com
Corrected.Est <- Ver2.results$BUGS.out$sims.list$Corrected.Est

# Each one of them is (# samples) x (90 days) x (# years)
# To plot them using ggplot's facet, I need to convert
# these into 2D dataframes of statistics (upper and lower 
# CIs, median, etc.)
# Daily.Est.list <- sp.list <- com.list <- vector(mode = "list", 
#                                                 length = dim(Daily.Est)[3])
# 
# Daily.Est.UCIs <- Daily.Est.LCIs <- vector(mode = "list",
#                                            length = dim(Daily.Est)[3])

stats.list <- vector(mode = "list",
                     length = dim(Daily.Est)[3])

for (k in 1:dim(Daily.Est)[3]){
  # Daily.Est.list[[k]] <- Daily.Est[,,k]
  # Daily.Est.UCIs[[k]] <- apply(Daily.Est[,,k],2,quantile,0.975)
  # Daily.Est.LCIs[[k]] <- apply(Daily.Est[,,k],2,quantile,0.275)
  # 
  # sp.list[[k]] <- sp[,,k]
  # com.list[[k]] <- com[,,k]
  
  stats.list[[k]] <- data.frame(Daily.Est.median = apply(Daily.Est[,,k], 2,
                                                         median),
                                # FIXED 2026-12-21: 0.025 (was 0.275)
                                Daily.Est.LCL = apply(Daily.Est[,,k], 2,
                                                      quantile,0.025),
                                Daily.Est.UCL = apply(Daily.Est[,,k], 2,
                                                      quantile,0.975),
                                sp.median = apply(exp(sp[,,k]), 2,
                                                  median),
                                sp.LCL = apply(exp(sp[,,k]), 2,
                                               quantile,0.025),
                                sp.UCL = apply(exp(sp[,,k]), 2,
                                               quantile,0.975),
                                com.median = apply(exp(com[,,k]), 2,
                                                   median),
                                com.LCL = apply(exp(com[,,k]), 2,
                                                quantile,0.025),
                                com.UCL = apply(exp(com[,,k]), 2,
                                                quantile,0.975),
                                #total.median = apply(exp(sp[,,k]), 1, sum),
                                days = 1:dim(Daily.Est)[2],
                                year = WinBUGS.input$seasons[k])
}

all.stats <- do.call("rbind", stats.list) %>% group_by(year)


obs.day <- WinBUGS.input$data$day
n.obs.primary <- WinBUGS.input$data$n.com[,1,]
Nhats <- list()
k <- 1
for (k in 1:ncol(obs.day)){
  tmp.day <-  WinBUGS.input$data$day[,k] %>% 
    na.omit() 
  tmp.n <- n.obs.primary[1:(length(tmp.day)-2),k]
  tmp.watch <- WinBUGS.input$data$Watch.Length[1:(length(tmp.day)-2),k] %>% na.omit()
  # FIXED 2026-12-21: drop the two anchors (always the last two days) by
  # position; filtering on day > 1 & day < 90 also dropped a real watch on
  # day 90, and the columns then had different lengths.
  Nhats[[k]] <- data.frame(day = tmp.day[1:(length(tmp.day)-2)],
                           n = tmp.n,
                           watch = tmp.watch) %>%
    group_by(day) %>%
    summarize(day = first(day),
              n = sum(n),
              watch = sum(watch),
              Nhat = n/watch,
              year = WinBUGS.input$seasons[k])
  
}

Nhats.df <- do.call("rbind", Nhats) %>% group_by(year)

ggplot(data = all.stats) + 
  geom_line(aes(x = days, y = sp.median),
            color = "darkorange") + 
  geom_ribbon(aes(x = days, 
                  ymin = sp.LCL, 
                  ymax = sp.UCL),
              fill = "orange", 
              alpha = 0.5) +
  geom_line(aes(x = days, y = com.median),
            color = "darkred") +
  geom_ribbon(aes(x = days, 
                  ymin = com.LCL, 
                  ymax = com.UCL),
              fill = "red", 
              alpha = 0.5) +
  geom_point(aes(x = days, y = Daily.Est.median),
             shape = 16, fill = "blue", alpha = 0.3) +
  geom_point(data = Nhats.df,
             aes(x = day, y = Nhat),
             shape = 4, color = "darkgreen", alpha = 0.5) +
  facet_wrap(vars(year)) +
  xlab("Days since December 1") + 
  ylab("Whales per day")



#Com vs Sp
ggplot(data = all.stats) +
  geom_line(aes(x = days, y = sp.median)) +
  geom_ribbon(aes(x = days, 
                  ymin = sp.LCL, 
                  ymax = sp.UCL),
              fill = "orange", alpha = 0.5) + 
  facet_wrap(vars(year))+
  xlab("Days since December 1") + 
  ylab("Whales per day (spline)")


ggplot(data = all.stats) +
  geom_line(aes(x = days, y = com.median)) +
  geom_ribbon(aes(x = days, 
                  ymin = com.LCL, 
                  ymax = com.UCL),
              fill = "orange", alpha = 0.5) + 
  facet_wrap(vars(year))+
  xlab("Days since December 1") + 
  ylab("Whales per day (Normal)")

ggplot(data = all.stats) +
  geom_line(aes(x = days, y = Daily.Est.median)) +
  geom_ribbon(aes(x = days, 
                  ymin = Daily.Est.LCL, 
                  ymax = Daily.Est.UCL),
              fill = "orange", 
              alpha = 0.5) + 
  facet_wrap(vars(year))+
  xlab("Days since December 1") + 
  ylab("Whales per day")

abundance.df <- data.frame(Season = WinBUGS.input$seasons,
                           total.mean = apply(Corrected.Est,
                                              FUN = mean,
                                              MARGIN = 2),
                           total.CV = apply(Corrected.Est,
                                            FUN = function(x) 100*sqrt(var(x))/mean(x),
                                            MARGIN = 2),
                           total.median = apply(Corrected.Est, 
                                                FUN = median, 
                                                MARGIN = 2),
                           total.LCL = apply(Corrected.Est, 
                                             MARGIN = 2, 
                                             FUN = quantile, 0.025),
                           total.UCL = apply(Corrected.Est, 
                                             MARGIN = 2, 
                                             FUN = quantile, 0.975))


write.csv(abundance.df,
          file = paste0("Data/WinBUGS_abundance_", min(WinBUGS.input$all.years), "to",
                        max(WinBUGS.input$all.years), "_v3_min", WinBUGS.input$min.dur,
                        "_", MCMCparams$n.iter, "_", Run_Date, ".csv"))

ggplot(data = abundance.df) + 
  geom_point(aes(x = Season, y = total.median)) + 
  geom_errorbar(aes(x = Season, ymin = total.LCL, ymax = total.UCL))

#median(apply(exp(sp[,,4]),1,sum))

#write_csv(abundance.df, file = Nhats.filename)
options(scipen = 0)
ggplot(data = abundance.df) + 
  geom_point(aes(x = Season, y = total.mean)) + 
  geom_errorbar(aes(x = Season, ymin = total.LCL, ymax = total.UCL))