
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
load("dat_model 1.RData")
dat_model = as.data.table(dat_model)

dat_model[, unique_deployment := as.factor(unique_deployment)]
dat_model[, station:= as.factor(station)]
dat_model[, location:= as.factor(location)]
dat_model[, station_type := as.factor(station_type)]
# Add Julian date as continuous and year as integer
dat_model[, date := as.IDate(night, tz = "UTC")]
dat_model[, julian_day := yday(date)+1] #plus one because starts counting at 0
dat_model[, bat_year := factor(ifelse(str_detect(night, '2022'), 1,
                                       ifelse(str_detect(night, '2023'), 2, 
                                              ifelse(str_detect(night, '2024'), 3, 
                                                     4))), ordered = TRUE)]
dat_model[, fac_date := as.factor(date)]
dat_model[,area := as.factor(ifelse((location == "KFI" |location == "KFII"), "A","B"))]

dat_model[, season := factor(ifelse((julian_day >= 60 & julian_day <= 135), "spring", #01.03 - 15.05.
                                  ifelse((julian_day >= 136 & julian_day <= 227), "summer", #16.05. - 15.08.
                                    ifelse((julian_day >= 228 & julian_day <= 304), "fall", "winter"))), ordered = TRUE)] # 16.08.-31.10.

summary(dat_model)

#exclude winter
dat_model = dat_model[season != "winter",]

#correlations
#num_predictors = dat_model[, c("julian_day", "distance_to_coast", 
#                                , "wind_speed","wind_direction", "precip"  
#                                )]#,
# "lat", "long","distance_to_coast")]
#corr_res = corrgram(num_predictors)
#filtered_matrix <- ifelse(corr_res > 0.15 | corr_res < -0.15, corr_res, NA) #look only at correlation values above 0.3 or below -0.3 
#filtered_matrix 

formula <- bats_present ~ 
  
  #linear effect of distance to coast
  distance_to_coast +
  
  #main effect of area
  area +
  
  #weather variables
  #s(mean_temp, by = location) +
  #wind_speed*location +
  #s(wind_direction, by = location, bs = "cc") +
  #precip*location +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re")+  
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(location, station, bs = "re")+ 
  s(location, station,unique_deployment, bs = "re")


hist(dat_model$bats_present) #way more zeros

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


## model inspection ####

summary(gam_bin)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin)

model = gam_bin

summary(model)$s.table

### partial effects ####

#plotting partial effects (effects of one predictor without influence of the others)
draw(parametric_effects(model))
draw(gam_bin)

dat_model[, plot_bins := ifelse(bats_present == 1, 1.01, -0.021)]

#TEMPERATURE
ds <- data_slice(gam_bin, mean_temp = evenly(mean_temp), location = levels(location),
                 wind_speed = 3, wind_direction = 0, julian_day = 250, distance_to_coast = 20)
fv <- fitted_values(gam_bin, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 

p1 = ggplot(fv, aes(x = mean_temp, y = .fitted, group = location)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(aes(linetype = location)) +
  stat_bin2d(
    data = dat_model,
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Observed \n occurence", 
                       #limits = c(0, global_max),
                       breaks = scales::pretty_breaks(n = 5),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Temperature [°C]")+
  theme_bw()

#distance to coast
ds <- data_slice(gam_bin,  distance_to_coast = evenly(distance_to_coast))
fv <- fitted_values(gam_bin, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", "s(station), s(unique_deployment)")) 

p1 = ggplot(fv, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line() +
  stat_bin2d(
    data = dat_model,
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Observed \n occurence", 
                       #limits = c(0, global_max),
                       breaks = scales::pretty_breaks(n = 5),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Probability for bat activity", x = "Distance to coast")+
  theme_bw()

