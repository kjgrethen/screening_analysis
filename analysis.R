
library(data.table)
library(mgcv)
library(ggplot2)
library(corrgram)
library(tidyverse)
library(glmmTMB) 
library(gratia) #model diagnostics
library(DHARMa) #model diagnostics
library(mgcViz) #for diagnostics with DHARMa
library(suncalc) #sunrise/set hours
library(viridis) #plotting colors
library(ranger) #for random forest
library(nlme) # for autcorrelation gamm
library(patchwork) #for plotting
library(effects) #for plotting partial effects

set.seed(42)

#clear workspace
rm(list = ls())

#load data
load("dat_model 6.RData")
dat_model = as.data.table(dat_model)

dat_model[, unique_deployment := as.factor(unique_deployment)]
dat_model[, station:= as.factor(station)]
dat_model[, location:= as.factor(location)]
dat_model[, station_type := as.factor(station_type)]
# Add Julian date as continuous and year as integer
dat_model[, date := as.IDate(night, tz = "UTC")]
dat_model[, julian_day := yday(date)+1] #plus one because starts counting at 0
#dat_model[, bat_year := factor(ifelse(str_detect(night, '2022'), 1,
#                                       ifelse(str_detect(night, '2023'), 2, 
#                                              ifelse(str_detect(night, '2024'), 3, 
#                                                     4))), ordered = TRUE)]

dat_model[, fac_date := as.factor(date)]
dat_model[,area := as.factor(area)]

dat_model[, season := factor(ifelse((julian_day >= 60 & julian_day <= 135), "spring", #01.03 - 15.05.
                                  ifelse((julian_day >= 136 & julian_day <= 227), "summer", #16.05. - 15.08.
                                    ifelse((julian_day >= 228 & julian_day <= 304), "fall", "winter"))), 
                             ordered = TRUE, levels = c("spring", "summer", "fall", "winter"))] # 16.08.-31.10.

#remove season and year from location
dat_model[, location_full := location]
dat_model[, location := factor(sub("_.*", "", location))]

#preallocate interactions for memory problems
dat_model[, station_full := interaction(location, station, sep = "/")]
dat_model[, deployment_full := interaction(station_full, unique_deployment, sep = "/")]

#for plotting
dat_model[, plot_bins := ifelse(bats_present == 1, 1.01, -0.041)]

summary(dat_model)

# for now:
# Remove all deployments with any NAs
#dat_model <- dat_model[!is.na(deployment),]
#remove winter
dat_model = dat_model[season != "winter",]

ggplot(data = dat_model, aes(julian_day, bats_present))+
  geom_point()+
  geom_smooth()+
  facet_grid(.~area)

ggplot(data = dat_model, aes(julian_day, bats_present))+
  geom_point()+
  geom_smooth()+
  facet_wrap(.~location)

# only data from fall available for Ferner Bælt
#dat_model = dat_model[area != "Ferner Bælt",]

#correlations
#num_predictors = dat_model[, c("julian_day", "distance_to_coast", 
#                                , "wind_speed","wind_direction", "precip"  
#                                )]#,
# "lat", "long","distance_to_coast")]
#corr_res = corrgram(num_predictors)
#filtered_matrix <- ifelse(corr_res > 0.15 | corr_res < -0.15, corr_res, NA) #look only at correlation values above 0.3 or below -0.3 
#filtered_matrix 
#### spatial analysis ############

##### across days and species ##########

hist(dat_model$bats_present) #way more zeros
#make sure model is not overdispersed or zero-inflated

formula <- bats_present ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast:area +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #potential effect of station type
  s(station_type, by = area, bs = "re") +
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin <- bam(formula,
               family = binomial, 
               data = dat_model, 
               #method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren"t helping to zero
              )

#appraisal:
sim_res = simulateResiduals(gam_bin)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")


par(mfrow = c(1,2))
acf(resid(gam_bin), lag.max = 36, main = "ACF") #cross correlation
pacf(resid(gam_bin), lag.max = 36, main = "pACF") #partial correlation
#looks good < 0.15

#Concurvity (analogous to co-linearity): how well one smooth term or predictor can be approximated by one or more of the others
# 0 (no concurvity) and 1 (complete concurvity, i.e., perfect predictability from other terms)
#If estimate < ~0.6, the model likely isn't suffering from strong concurvity even if worst = 1.
concFull = concurvity(gam_bin) #between each therm and "rest of model"

#check temp_month_cent and wind_speed_cent and scaled_hour*species
conc = concurvity(gam_bin, full =FALSE) #pairwise concurvity

#model inspection
summary(gam_bin)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin)

###### plots ####

#plotting partial effects (effects of one predictor without influence of the others)
draw(parametric_effects(gam_bin))
draw(gam_bin)

# Define a consistent palette
area_colors <- c(
  "Ferner Bælt" = "#1b9e77",
  "Nordlig Kattegat" = "#d95f02",
  "Nordsø" = "#7570b3",
  "Østlig Østersø" = "#e7298a",
  "Sydlig Kattegat" = "#66a61e",
  "Vestlig Østersø" = "#e6ab02"
)

# Seasons and julian days for distance-to-coast plots
season_info <- list(
  spring = 100,
  summer = 180,
  fall   = 265
)


#Day
ds <- data_slice(gam_bin, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", 
                                "s(station_type):areaFerner Bælt","s(station_type):areaNordlig Kattegat",
                                "s(station_type):areaNordsø","s(station_type):areaØstlig Østersø",
                                "s(station_type):areaSydlig Kattegat", "s(station_type):areaVestlig Østersø",  
                                "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels = c("Nordsø", "Nordlig Kattegat", "Sydlig Kattegat", 
                                     "Østlig Østersø", "Vestlig Østersø", "Ferner Bælt"))]

range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]

p1 = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line() +
  ylim(-0.1, 1.1) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = julian_day, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Observed \n occurence", 
                       #limits = c(0, global_max),
                       breaks = scales::pretty_breaks(n = 5),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()



##### across seasons and species ##########

formula_s <- bats_present ~ 
  
  #main effects of area and season
  area +
  season +
  
  #linear effect of distance to coast
  distance_to_coast:area +
  
  #time variables 
  season:area +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #potential effect of station type
  s(station_type, by = area, bs = "re") +
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin_s <- bam(formula_s,
               family = binomial, 
               data = dat_model, 
               #method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_s)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_s, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_s, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_s)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_s)

###### plots ####


#Day
ds <- data_slice(gam_bin_s, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_s, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFerner Bælt","s(station_type):areaNordlig Kattegat",
                                              "s(station_type):areaNordsø","s(station_type):areaØstlig Østersø",
                                              "s(station_type):areaSydlig Kattegat", "s(station_type):areaVestlig Østersø", 
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels = c("Nordsø", "Nordlig Kattegat", "Sydlig Kattegat", 
                                     "Østlig Østersø", "Vestlig Østersø", "Ferner Bælt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]


p1_s = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  ylim(-0.1, 1.1) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Observed \n occurence", 
                       #limits = c(0, global_max),
                       breaks = scales::pretty_breaks(n = 5),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "season")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_s,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 season = levels(season))
fv <- fitted_values(gam_bin_s, data = ds, scale = "response", 
                    exclude = c("s(fac_date)",
                                "s(station_type):areaFerner Bælt","s(station_type):areaNordlig Kattegat",
                                "s(station_type):areaNordsø","s(station_type):areaØstlig Østersø",
                                "s(station_type):areaSydlig Kattegat", "s(station_type):areaVestlig Østersø",  
                                "s(location)", "s(station_full)", "s(deployment_full)")) 

range_dat <- dat_model[, .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), 
                       by = area]

# Merge the range info into your prediction data
fv <- as.data.table(merge(fv, range_dat, by = "area", all.x = TRUE))
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels = c("Nordsø", "Nordlig Kattegat", "Sydlig Kattegat", 
                                     "Østlig Østersø", "Vestlig Østersø", "Ferner Bælt"))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]
# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv_trimmed[paste(area, season) %in% range_dat$p_us,]


p2_s = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line() +
  facet_grid(area~season)+
  ylim(0, 1) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

#TODO
#models for ENV and Pnat
# weather models for ?which areas
##### models for different seasons ##########




###### spring ###########
gam_bin_spring <- bam(formula,
               family = binomial, 
               data = dat_model[season == "spring",], 
               #method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_spring)
plot(sim_res)

appraise(
  gam_bin_spring, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model[season == "spring",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_spring, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_spring)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_spring)

#Day
ds <- data_slice(gam_bin_spring, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_spring, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p1_spring = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_spring,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = 100)
fv <- fitted_values(gam_bin_spring, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p2_spring = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

###### summer ###########
gam_bin_summer <- bam(formula,
                      family = binomial, 
                      data = dat_model[season == "summer",], 
                      #method = "fREML",
                      discrete = T, # Uses a fast approximation method (good for large data)
                      control = gam.control(trace = T), #for console output
                      #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_summer)
plot(sim_res)

appraise(
  gam_bin_summer, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model[season == "summer",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_summer, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_summer)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_summer)

#Day
ds <- data_slice(gam_bin_summer, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_summer, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p1_summer = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_summer,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = 180)
fv <- fitted_values(gam_bin_summer, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p2_summer = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

###### fall ###########
gam_bin_fall <- bam(formula,
                      family = binomial, 
                      data = dat_model[season == "fall",], 
                      #method = "fREML",
                      discrete = T, # Uses a fast approximation method (good for large data)
                      control = gam.control(trace = T), #for console output
                      #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_fall)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1

appraise(
  gam_bin_fall, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model[season == "fall",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_fall, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_fall)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_fall)

#Day
ds <- data_slice(gam_bin_fall, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_fall, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p1_fall = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_fall,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = 265)
fv <- fitted_values(gam_bin_fall, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$area <- factor(fv$area, levels = levels(dat_model$area))

p2_fall = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  scale_colour_manual(values = area_colors, drop = FALSE) +
  scale_fill_manual(values = area_colors, drop = FALSE)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

##### combined plots ##########

#days plot
final_plot_days <- (p1 / (p1_spring | p1_summer| p1_fall)) +
  #plot_layout( guides = "collect") +
  plot_annotation(
    title = "Seasonal effects on bat activity",
    theme = theme(plot.title = element_text(size = 16, face = "bold"))
  ) &
  theme(legend.position = "top")


#distance plot
final_plot_distance <- (p2 / (p2_spring | p2_summer| p2_fall)) +
  plot_layout( guides = "collect") +
  plot_annotation(
    title = "Effect of distance to coast on bat activity",
    theme = theme(plot.title = element_text(size = 16, face = "bold"))
  ) &
  theme(legend.position = "top")


##### models for different species complexes ##########

species = c("ENV", "Pnat", "Ppyg", "Ppip")

###### ENV ###########
formula_ENV <- ENV ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast*area +
  
  #weather variables
  #s(mean_temp, by = location) +
  #wind_speed*location +
  #s(wind_direction, by = location, bs = "cc") +
  #precip*location +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")


gam_bin_ENV <- bam(formula_ENV,
                      family = binomial, 
                      data = dat_model, 
                      #method = "fREML",
                      discrete = T, # Uses a fast approximation method (good for large data)
                      control = gam.control(trace = T), #for console output
                      #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_ENV)
plot(sim_res)

appraise(
  gam_bin_ENV, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_ENV, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, ENV)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_ENV)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_ENV)

#Day
ds <- data_slice(gam_bin_ENV, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_ENV, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 

p1_ENV = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_ENV,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = unlist(season_info))
fv <- fitted_values(gam_bin_ENV, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$season <- factor(names(season_info)[match(fv$julian_day, unlist(season_info))], 
                    levels = c("spring", "summer", "fall"))

p2_ENV = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  facet_grid(.~season)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

###### Pnat ###########
formula_Pnat <- Pnat ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast*area +
  
  #weather variables
  #s(mean_temp, by = location) +
  #wind_speed*location +
  #s(wind_direction, by = location, bs = "cc") +
  #precip*location +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")


gam_bin_Pnat <- bam(formula_Pnat,
                   family = binomial, 
                   data = dat_model, 
                   #method = "fREML",
                   discrete = T, # Uses a fast approximation method (good for large data)
                   control = gam.control(trace = T), #for console output
                   #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Pnat)
plot(sim_res)

appraise(
  gam_bin_Pnat, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Pnat, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Pnat)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_Pnat)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Pnat)

#Day
ds <- data_slice(gam_bin_Pnat, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_Pnat, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)"))

p1_Pnat = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_Pnat,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = unlist(season_info))
fv <- fitted_values(gam_bin_Pnat, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$season <- factor(names(season_info)[match(fv$julian_day, unlist(season_info))], 
                    levels = c("spring", "summer", "fall"))

p2_Pnat = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  facet_grid(.~season)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()


###### Ppyg ###########
formula_Ppyg <- Ppyg ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast*area +
  
  #weather variables
  #s(mean_temp, by = location) +
  #wind_speed*location +
  #s(wind_direction, by = location, bs = "cc") +
  #precip*location +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")


gam_bin_Ppyg <- bam(formula_Ppyg,
                   family = binomial, 
                   data = dat_model, 
                   #method = "fREML",
                   discrete = T, # Uses a fast approximation method (good for large data)
                   control = gam.control(trace = T), #for console output
                   #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppyg)
plot(sim_res)

appraise(
  gam_bin_Ppyg, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Ppyg, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Ppyg)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_Ppyg)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Ppyg)

#Day
ds <- data_slice(gam_bin_Ppyg, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_Ppyg, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 


p1_Ppyg = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_Ppyg,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = unlist(season_info))
fv <- fitted_values(gam_bin_Ppyg, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$season <- factor(names(season_info)[match(fv$julian_day, unlist(season_info))], 
                    levels = c("spring", "summer", "fall"))

p2_Ppyg = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  facet_grid(.~season)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

###### Ppip ###########
formula_Ppip <- Ppip ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast*area +
  
  #weather variables
  #s(mean_temp, by = location) +
  #wind_speed*location +
  #s(wind_direction, by = location, bs = "cc") +
  #precip*location +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")


gam_bin_Ppip <- bam(formula_Ppip,
                    family = binomial, 
                    data = dat_model, 
                    #method = "fREML",
                    discrete = T, # Uses a fast approximation method (good for large data)
                    control = gam.control(trace = T), #for console output
                    #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppip)
plot(sim_res)

appraise(
  gam_bin_Ppip, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Ppip, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Ppip)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_Ppip)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Ppip)

#Day
ds <- data_slice(gam_bin_Ppip, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 20)
fv <- fitted_values(gam_bin_Ppip, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(location), s(station_full), s(deployment_full)")) 


p1_Ppip = ggplot(fv, aes(x = julian_day, y = .fitted, group = area)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Julian calendar day")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin_Ppip,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = unlist(season_info))
fv <- fitted_values(gam_bin_Ppip, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$season <- factor(names(season_info)[match(fv$julian_day, unlist(season_info))], 
                    levels = c("spring", "summer", "fall"))

p2_Ppip = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  facet_grid(.~season)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

#### weather analysis ############

#develop for northsea
# apply kattegat south
# (and westerly baltic)

dat_model_NS = dat_model[area == "Nordsø",]

##### overall model across seasons and species ##########

formula_w <- bats_present ~ 
  
  #linear effect of distance to coast
  distance_to_coast+
  
  station_type +
  
  #weather variables
  s(mean_temp, by = location) +
  wind_speed*location +
  s(wind_direction, by = location, bs = "cc") +
  precip*location +
  
  #time variables 
  #s(julian_day, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin_NS_w <- bam(formula_w,
               family = binomial, 
               data = dat_model_NS, 
               #method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_NS_w)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_NS_w, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_NS %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_NS_w, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_NS_w)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_NS_w)

###### plots ####

#Temp
ds <- data_slice(gam_bin_NS_w, mean_temp = evenly(mean_temp), location = levels(location),
                 distance_to_coast = 10, wind_speed = 3, precipitation = 0, wind_direction = 0)
fv <- fitted_values(gam_bin_NS_w, data = ds, scale = "response", 
                    exclude = c("s(wind_direction)", "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)")) 

p1_NS_w = ggplot(fv, aes(x = mean_temp, y = .fitted, group = location)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  ylim(0, 1) +
  facet_wrap(.~location)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     limits = c(0, 304),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Temperature [°C]")+
  theme_bw()


#distance to coast
ds <- data_slice(gam_bin,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 julian_day = unlist(season_info))
fv <- fitted_values(gam_bin, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 
fv$season <- factor(names(season_info)[match(fv$julian_day, unlist(season_info))], 
                    levels = c("spring", "summer", "fall"))

p2 = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2) +
  geom_line(aes(colour = area)) +
  facet_grid(.~season)+
  ylim(0, 1) +
  scale_colour_manual(values = area_colors) +
  scale_fill_manual(values = area_colors)+
  #stat_bin2d(
  #  data = dat_model,
  #  aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
  #  alpha = 0.6,
  #  inherit.aes = FALSE
  #) +
  #scale_fill_viridis_c(name = "Observed \n occurence", 
  #                     #limits = c(0, global_max),
  #                     breaks = scales::pretty_breaks(n = 5),
  #                     option = "viridis",
  #                     oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()
