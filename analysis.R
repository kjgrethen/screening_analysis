#### POST-PUBLICATION CORRECTIONS ################################################
# This script supports DCE Scientific Report No. 691: Smeele SQ, Grethen KJ, Brinkløv SMM,
# Fjederholt ET, Elmeros M (2026) Modelling offshore bat activity over Danish waters.
# The fixes below were made on 2026-12-17, after publication. Each is marked in the code
# with '>>> POST-PUBLICATION FIX n'; the original lines are kept as comments.
# Search for 'POST-PUBLICATION FIX' to find them.
#
#  n  What                                              Affects the report?
#  1  Year-model labels KFII/KGO swapped                YES - Section 3.7 location names
#  2  julian_day off by one -> season boundaries        Minor - 1.8 % of nights change season
#  3  Fig 3.11 squares showed all bats, not ENV         Figure only (Fig. 3.11)
#  4  Fig 3.9 WB fall wind-direction colour scale       Figure only (Fig. 3.9)
#  5  CIs set to zero where .se > 50                    Figure only (Fig. 3.6 ENV, Ppyg)
#  6  Map baseline restored to minimum (report method)  No - report is correct
#  7  Ppyg distance plot used the Pnat model            No
#  8  Ppip plots labelled 'Ppyg'                        No
#  9  mean_dist undefined                               No
# 10  Station-type pairs() on the year model            No
# 11  Precipitation predictions did not fix wind speed  No
#
# Because of fixes 2 and 5, re-running this script will not reproduce the published
# figures and numbers exactly.
####################################################################################

#clear workspace
rm(list = ls())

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
library(ggpubr) #for combining plots 
library(emmeans) # for post-hoc contrasts

set.seed(42)

#load data
load("dat_model 12.RData")
dat_model = as.data.table(dat_model)

dat_model[, unique_deployment := as.factor(unique_deployment)]
dat_model[, station:= as.factor(station)]
dat_model[, location:= as.factor(location)]
dat_model[, station_type := as.factor(station_type)]
# Add Julian date as continuous and year as integer
dat_model[, date := as.IDate(night, tz = "UTC")]
# >>> POST-PUBLICATION FIX 2 (2026-12-17): day of year was off by one, shifting all season boundaries
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   julian_day was yday(date) + 1, but data.table::yday() already starts at 1 (1 Jan = 1).
#   All season limits were therefore one day early (two days in the leap year 2024): 15 May was
#   counted as summer, 15 Aug as fall, 31 Oct was dropped and 28 Feb was included as spring.
#   Seasons are now set from the calendar date exactly as defined in report Section 2.5.
# Effect on the published report:
#   490 of 27,486 station-nights (1.8 %) changed season, 38 of them with bats (incl. 15 Western
#   Baltic and 9 Fehmarn Belt bat-nights that were counted as fall instead of summer).
#   Figs 3.2-3.5: x-axis shifted by one day. Figs 3.6, 3.7, 3.9, 3.10, 3.11, Sections 3.4-3.7:
#   slightly different data subsets. Re-fitting the sensitivity-map model with correct seasons gives
#   21.7 km [4.2, 41.7] and 67.9 km [47.3, 109.0] vs published 21 [3, 40] and 67 [47, 108].
#   The other models were not re-fitted; no change in conclusions is expected.
# Original code is kept below as comments marked '[FIX 2] original:'.
# [FIX 2] original: dat_model[, julian_day := yday(date)+1] #plus one because starts counting at 0
dat_model[, julian_day := yday(date)] # data.table::yday() starts at 1 (1 Jan = 1)
dat_model[, year := factor(year(date), ordered = TRUE)]

dat_model[, fac_date := as.factor(date)]
dat_model[,area := factor(area, levels = c("Nordsø", "Nordlig Kattegat", "Sydlig Kattegat", 
                                          "Østlig Østersø", "Vestlig Østersø", "Ferner Bælt"),
                         labels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                    "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# [FIX 2] seasons from the calendar date (see header above)
# [FIX 2] original: dat_model[, season := factor(ifelse((julian_day >= 60 & julian_day <= 135), "spring", #01.03 - 15.05.
# [FIX 2] original:                                   ifelse((julian_day >= 136 & julian_day <= 227), "summer", #16.05. - 15.08.
# [FIX 2] original:                                     ifelse((julian_day >= 228 & julian_day <= 304), "fall", "winter"))), # 16.08.-31.10.
# [FIX 2] original:                                      levels = c("spring", "summer", "fall", "winter"))] 
dat_model[, season := {
  md <- month(date) * 100L + mday(date)   # e.g. 1 March = 301, 15 May = 515
  factor(ifelse(md >= 301 & md <= 515, "spring",              # 01.03. - 15.05.
         ifelse(md >= 516 & md <= 815, "summer",              # 16.05. - 15.08.
         ifelse(md >= 816 & md <= 1031, "fall", "winter"))),  # 16.08. - 31.10.
         levels = c("spring", "summer", "fall", "winter"))
}]

#remove season and year from location
dat_model[, location_full := location]
dat_model[, location := factor(sub("_.*", "", location))]

#preallocate interactions for memory problems
dat_model[, station_full := interaction(location, station, sep = "/")]
dat_model[, deployment_full := interaction(station_full, unique_deployment, sep = "/")]

#for plotting
dat_model[, plot_bins := ifelse(bats_present == 1, 1.01, -0.01)]
dat_model[, plot_bins_ENV := ifelse(ENV == 1, 1.01, -0.01)]
dat_model[, plot_bins_Pnat := ifelse(Pnat == 1, 1.01, -0.01)]
dat_model[, plot_bins_Ppip := ifelse(Ppip == 1, 1.01, -0.01)]
dat_model[, plot_bins_Ppyg := ifelse(Ppyg == 1, 1.01, -0.01)]


summary(dat_model)

# for now:
# Remove all deployments with any NAs
#dat_model <- dat_model[!is.na(deployment),]
#remove winter
dat_model = dat_model[season != "winter",]

ggplot(data = dat_model, aes(julian_day, bats_present))+
  geom_point()+
  geom_smooth(method = "gam", formula = y ~ s(x), method.args = list(family = binomial))+
  facet_grid(area~.)

ggplot(data = dat_model, aes(julian_day, bats_present))+
  geom_point()+
  geom_smooth()+
  facet_wrap(.~location)


#### Descriptives ############

dat_model[, any(bats_present == 1), by = .(date)][, sum(V1)]
dat_model[, length(unique(date))]

dat_model[, any(ENV == 1), by = .(date)][, sum(V1)]
dat_model[, any(Pnat == 1), by = .(date)][, sum(V1)]
dat_model[, any(Ppyg == 1), by = .(date)][, sum(V1)]
dat_model[, any(Ppip == 1), by = .(date)][, sum(V1)]


area_tot = dat_model[, .(all_days = length(unique(date))), by = area][order(area),]
area_tot[, bat_pos := dat_model[bats_present ==1, length(unique(date)), by = area][order(area),V1]]
area_tot[, perc := bat_pos/all_days]

area_tot_season = dat_model[, .(all_days = length(unique(date))), by = .(area, season)][order(area, season),]
area_tot_season[, bat_pos := dat_model[bats_present ==1, length(unique(date)), by = .(area, season)][order(area, season),V1]]
area_tot_season[, perc := bat_pos/all_days]



aggr = dat_model[bats_present == 1, .(all_bats = .N), by = (area)][order(area),]

aggr[, ENV := dat_model[ENV == 1, .N, by = (area)][order(area),N]]
aggr[, Pnat := dat_model[Pnat == 1, .N, by = (area)][order(area),N]]
aggr[, Ppyg := dat_model[Ppyg == 1, .N, by = (area)][order(area),N]]
aggr[, Ppip := dat_model[, .(N = sum(Ppip == 1)), by = (area)][order(area),N]]
aggr

aggr_s = dat_model[, .(tot_days = length(unique(date))), by = .(area, season)][order(area, season),]

aggr_s[, all_bats := dat_model[, .(N = sum(bats_present == 1)), by = .(area, season)][order(area, season),N]]
aggr_s[, ENV := dat_model[, .(N = sum(ENV == 1)), by = .(area, season)][order(area, season),N]]
aggr_s[, Pnat := dat_model[,.(N = sum(Pnat == 1)), by = .(area, season)][order(area, season),N]]
aggr_s[, Ppyg := dat_model[,.(N = sum(Ppyg == 1)), by = .(area, season)][order(area, season),N]]
aggr_s[, Ppip := dat_model[, .(N = sum(Ppip == 1)), by = .(area, season)][order(area, season),N]]
aggr_s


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
  s(julian_day, by = area, bs = "cc", k =12) +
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
               method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren't helping to zero
               knots = list(julian_day = c(1, 366))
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

#model inspection
summary(gam_bin)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin)

###### plots ####

#plotting partial effects (effects of one predictor without influence of the others)
draw(parametric_effects(gam_bin))
draw(gam_bin)

#Day
ds <- data_slice(gam_bin, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)

fv <- as.data.table(fitted_values(gam_bin, data = ds, scale = "response", 
                    exclude = c("s(fac_date)", 
                                "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]

All_days = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  # ADD VERTICAL DASHED LINES:
  geom_vline(
    xintercept = c(135.5, 227.5),  
    linetype = "dashed",
    color = "grey",
    size = 0.5
  )+
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d( # default bins = 30 
    data = dat_model,
    aes(x = julian_day, y = plot_bins, fill = after_stat(count)),
    #bins = dat_model[, length(unique(julian_day))]/5, 
    binwidth = c(5,0.05),
    drop = TRUE, 
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       #breaks = c(1, 10, 100, 500),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of bat activity", x = "Julian calendar day")+
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
  )
  

ggsave(
  filename = "plots/All_days.png",   
  plot = All_days,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 20,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)


### investigation of high NS effect

#extracting something like effect sizes for all terms
# returns estimated contribution of each model term to the predictor (on logit scale)
# columns = model terms, rows = data points, values = contribution of each term to the linear predictor
td <- predict.gam(gam_bin, dat_model, type='terms') %>% 
  as_tibble

td %>% 
  mutate(
    area = dat_model$area # add area column to each row
  ) %>% 
  summarize(
    across(everything(), ~sum(.x)), # sum the contributions of each term across rows by area
    .by = area
  ) %>% 
  pivot_longer(!area, names_to="term", values_to="size")  %>% # into long format
  mutate(
    grp = str_remove(term, ":area\\w+(\\s\\w+)*$") # create grouping variable by stripping area suffix 
  ) %>% 
  summarize(
    size = sum(size), # summarise contributions by term by group and area
    .by = c(area, grp)
  ) %>% 
  ggplot(aes(size, grp)) +
  geom_col() +
  facet_wrap(~area)


# assess day effect by area with distance fix on mean per area
ds <- data_slice(gam_bin, 
                   julian_day = evenly(dat_model$julian_day), 
                   area = levels(dat_model$area))
# >>> POST-PUBLICATION FIX 9 (2026-12-17): mean_dist was never defined
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   This exploratory step stopped with an error.
# Effect on the published report:
#   None: exploratory section, not used in the report.
# Original code is kept below as comments marked '[FIX 9] original:'.
# [FIX 9] original: # Merge mean distance into ds by area
# [FIX 9] original: ds <- merge(ds, mean_dist, by = "area", all.x = TRUE)
# [FIX 9] original: # Replace distance_to_coast with the area-specific mean
# [FIX 9] original: ds[, distance_to_coast := mean_dist]
mean_dist <- dat_model[, .(mean_dist = mean(distance_to_coast)), by = area]
ds <- merge(as.data.table(ds), mean_dist, by = "area", all.x = TRUE)
ds[, distance_to_coast := mean_dist][, mean_dist := NULL]
# <<< END POST-PUBLICATION FIX 9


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
               method = "fREML",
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


###### plots ####


#Day
ds <- data_slice(gam_bin_s, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_s, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]


All_season = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of bat activity", x = "season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/All_season_test.pdf",   
  plot = All_season,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)


# test within WB whether AHO higher than other locations

ds <- data_slice(gam_bin_s, season = levels(season), area = "Western Baltic Sea", location = levels(location),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_s, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, location := factor(location)]

fv[, .SD[order(-.fitted)][1:3], by = season][,c(1,4,10)]

ggplot(fv, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_wrap(location ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of bat activity", x = "season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )




#distance to coast
ds <- data_slice(gam_bin_s,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 season = levels(season))
fv <- as.data.table(fitted_values(gam_bin_s, data = ds, scale = "response", 
                    exclude = c("s(fac_date)",
                                "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]
range_dat <- dat_model[, .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), 
                       by = .(area, season)]

# Merge the range info into your prediction data
fv <- as.data.table(merge(fv, range_dat, by = c("area", "season"), all.x = TRUE))

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]
# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv_trimmed[paste(area, season) %in% range_dat$p_us,]


All_season_distance = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  facet_grid(area~season)+
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model,
    aes(x = distance_to_coast, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05), #1 bin = 1 m/s
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of bat activity", x = "Distance to coast (km)")+
  theme_bw()+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/All_season_distance.png",   
  plot = All_season_distance,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 25,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

###### extra extractions ----------------------------

#extract station wise prediction for KFI

dat_model_KFI = dat_model[location == "KFI",]
fac_cols <- names(dat_model_KFI)[sapply(dat_model_KFI, is.factor)]

dat_model_KFI[, (fac_cols) := lapply(.SD, droplevels), .SDcols = fac_cols]

dat_model_KFI[, .(n_days = .N, early = min(date), late = max(date)), by = .(station, year)]

ggplot(dat_model_KFI, aes(x = julian_day, y = bats_present))+
  geom_point()+
  geom_smooth(method = "gam")+
  facet_grid(year~station)+
  ylim(0, 1)

observed_combos <- dat_model_KFI |>
  distinct(area, location, station_type, distance_to_coast, station_full) |>
  mutate(fac_date = dat_model_KFI$fac_date[1],
         deployment_full = dat_model_KFI$deployment_full[1],
         season = "fall")

fv <- fitted_values(gam_bin_s, data =  observed_combos, scale = "response", 
                    exclude = c("s(fac_date)",  "s(deployment_full)")) |>
  arrange(desc(.fitted))|>
  select(station_full, station_type, distance_to_coast, .fitted, .lower_ci, .upper_ci)

fwrite(fv, "KFI_fall_per_station.csv")


#extract station wise prediction for NO

dat_model_NO = dat_model[location == "NO",]
fac_cols <- names(dat_model_NO)[sapply(dat_model_NO, is.factor)]

dat_model_NO[, (fac_cols) := lapply(.SD, droplevels), .SDcols = fac_cols]

dat_model_NO[, .(n_days = .N, early = min(date), late = max(date)), by = .(station, year)]

ggplot(dat_model_NO, aes(x = julian_day, y = bats_present))+
  geom_point()+
  geom_smooth(method = "gam")+
  facet_wrap(.~station)+
  ylim(0, 1)+
  xlim(0, 365)

observed_combos <- dat_model_NO |>
  distinct(area, location, station_type, distance_to_coast, station_full) |>
  mutate(fac_date = dat_model_NO$fac_date[1],
         deployment_full = dat_model_NO$deployment_full[1],
         season = "fall")

fv <- fitted_values(gam_bin_s, data =  observed_combos, scale = "response", 
                    exclude = c("s(fac_date)",  "s(deployment_full)")) |>
  arrange(desc(.fitted))|>
  select(station_full, station_type, distance_to_coast, .fitted, .lower_ci, .upper_ci)

fwrite(fv, "NO_fall_per_station.csv")



##### across years and species ##########

#inspect distribution
dat_model[, .(dates = length(unique(date)), calls = sum(bats_present == 1)), by = .(year, season)][order(year),]
dat_model[, .N, by = .(year, area)][order(year),]

dat_model_year = dat_model[location %in% c("NSI", "KGO", "KFII", "HOO") & year != "2025",]
# >>> POST-PUBLICATION FIX 1 (2026-12-17): location labels in the yearly-variation model were swapped
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   KFII was labelled 'Kattegat II' and KGO 'Kriegers Flak II'. In dat_model, KFII lies in the
#   Western Baltic Sea (Kriegers Flak) and KGO in the Southern Kattegat; KGO's 1,727 nights match
#   the 'Kattegat' row of report Table 3.1. Labels are now KFII = Kriegers Flak II, KGO = Kattegat.
# Effect on the published report:
#   Section 3.7 (and the location list in 2.5.5): the odds ratios of these two locations are
#   attached to the wrong names, assuming they were taken from the labelled emmeans output
#   (the year model was not re-run for this check). Corrected reading:
#     Kattegat:         OR = 2.8,  CI = [1.40, 5.59], p = 0.004
#     Kriegers Flak II: OR = 1.47, CI = [1.04, 2.07], p = 0.03
#   'especially for Kriegers Flak II' should read 'especially for Kattegat'.
#   North Sea I and southern Hesselø are unaffected. The model itself is unchanged.
# Original code is kept below as comments marked '[FIX 1] original:'.
# [FIX 1] original: dat_model_year[, location := factor(location, levels = c("NSI", "KFII", "KGO", "HOO"),
# [FIX 1] original:                         labels = c("North Sea I", "Kattegat II","Kriegers Flak II", "Southern Hesselhø"))]
dat_model_year[, location := factor(location, levels = c("NSI", "KFII", "KGO", "HOO"),
                        labels = c("North Sea I", "Kriegers Flak II", "Kattegat", "Southern Hesselhø"))]
# <<< END POST-PUBLICATION FIX 1

formula_y <- bats_present ~ 
  
  #main effects of location and year
  location +
  year +
  
  location:year +
  
  #linear effect of distance to coast
  distance_to_coast:location +
  
  #time variables 
  s(julian_day, by = location, bs = "fs") +
  
  #potential effect of station type
  #s(station_type, by = location, bs = "re") +
  
  #random effect of deployment nested within station
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin_y <- bam(formula_y,
                 family = binomial, 
                 data = dat_model_year, 
                 method = "fREML",
                 discrete = T, # Uses a fast approximation method (good for large data)
                 control = gam.control(trace = T), #for console output
                 #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_y)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_y, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_year %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_y, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_y)

emm_loc_year <- emmeans(gam_bin_y, ~ location * year, 
                        at = list(distance_to_coast = 10),  
                        exclude = "s(julian_day,by=location)", 
                        type = "response")
emm_pairs <- pairs(emm_loc_year, by = "location", type = "response")

# Get confidence intervals
confint(emm_pairs, level = 0.95) 
###### plots ####


#Day
ds <- data_slice(gam_bin_y, year = levels(year), location = levels(location),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_y, data = ds, scale = "response", 
# [FIX 1] smooth names follow the corrected labels (otherwise the smooth is silently not excluded)
# [FIX 1] original:                                   exclude = c("s(julian_day):locationNorth Sea I","s(julian_day):locationKattegat II",
                                  exclude = c("s(julian_day):locationNorth Sea I","s(julian_day):locationKattegat",
                                              "s(julian_day):locationKriegers Flak II","s(julian_day):locationSouthern Hesselhø",
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, year := as.factor(year)]
# [FIX 1] plotting order follows the corrected labels
# [FIX 1] original: fv[, location := factor(location, levels = c("North Sea I", "Kattegat II","Kriegers Flak II", "Southern Hesselhø"))]
fv[, location := factor(location, levels = c("North Sea I", "Kriegers Flak II", "Kattegat", "Southern Hesselhø"))]

# Compute the years for each area in the observed data
range_dat <- dat_model_year[, .(u_y = (unique(year))), 
                       by = location][,p_uy := paste(location, u_y)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(location, year) %in% range_dat$p_uy,]


All_years = ggplot(fv_trimmed, aes(x = year, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(location ~.)+
  stat_bin2d(
    data = dat_model_year,
    aes(x = year, y = plot_bins, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of bat activity", x = "Year")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/All_years.png",   
  plot = All_years,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 25,
  unit = "cm",
  dpi = 300                    
)



##### ENV ###########


formula_E <- ENV ~ 
  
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
gam_bin_ENV <- bam(formula_E,
               family = binomial, 
               data = dat_model, 
               method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren't helping to zero
               knots = list(julian_day = c(1, 366))
)

#appraisal:
sim_res = simulateResiduals(gam_bin_ENV)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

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


#model inspection
summary(gam_bin_ENV)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_ENV)

###### plots ####

#Day
ds <- data_slice(gam_bin_ENV, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_ENV, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]


range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]



ENV_days = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  # ADD VERTICAL DASHED LINES:
  geom_vline(
    xintercept = c(135.5, 227.5),  
    linetype = "dashed",
    color = "grey",
    size = 0.5
  )+
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d( # default bins = 30 
    data = dat_model,
    aes(x = julian_day, y = plot_bins_ENV, fill = after_stat(count)),
    #bins = dat_model[, length(unique(julian_day))]/5, 
    binwidth = c(5,0.05),
    drop = TRUE, 
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       #breaks = c(1, 10, 100, 500),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of ENV activity", x = "Julian calendar day")+
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
  )

ggsave(
  filename = "plots/ENV_days.png",   
  plot = ENV_days,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 20,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)


###### across seasons ##########

formula_Es <- ENV ~ 
  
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
gam_bin_ENVs <- bam(formula_Es,
                 family = binomial, 
                 data = dat_model, 
                 method = "fREML",
                 discrete = T, # Uses a fast approximation method (good for large data)
                 control = gam.control(trace = T), #for console output
                 #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_ENVs)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_ENVs, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_ENVs, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, ENV)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_ENVs)


###### plots ####


#Season
ds <- data_slice(gam_bin_ENVs, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_ENVs, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]

# >>> POST-PUBLICATION FIX 5 (2026-12-17): confidence intervals were set to zero where the standard error was very large
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   Predictions with .se > 50 (logit scale) had their CI replaced by [0, 0]. These are
#   area-season cells with (almost) no detections, where the true CI is uninformative (about 0-1).
#   Showing [0, 0] suggests a precise zero. The CI is now shown as estimated.
# Effect on the published report:
#   Fig. 3.6, ENV and Ppyg columns: likely the cells without detections, i.e. North Sea spring
#   (ENV, Ppyg) and Eastern Baltic Sea spring (Ppyg), drawn without their wide CI.
#   Point estimates and conclusions are not affected. Same change also made for the
#   ENV distance plot and the Ppip plots, which are not in the report.
# Original code is kept below as comments marked '[FIX 5] original:'.
# [FIX 5] (ENV by season; Fig. 3.6, ENV column)
# [FIX 5] original: fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]
# <<< END POST-PUBLICATION FIX 5

ENV_season = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins_ENV, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of ENV activity", x = "Season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/ENV_season.pdf",   
  plot = ENV_season,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

#distance to coast
ds <- data_slice(gam_bin_ENVs,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 season = levels(season))
fv <- as.data.table(fitted_values(gam_bin_ENVs, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)",
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]
range_dat <- dat_model[, .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), 
                       by = .(area, season)]

# Merge the range info into your prediction data
fv <- as.data.table(merge(fv, range_dat, by = c("area", "season"), all.x = TRUE))

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]
# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv_trimmed[paste(area, season) %in% range_dat$p_us,]

# [FIX 5] see FIX 5 header above (ENV by season): CI no longer set to zero
# [FIX 5] (ENV distance to coast; not shown in the report)
# [FIX 5] original: fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]

ENV_season_distance = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  facet_grid(area~season)+
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model,
    aes(x = distance_to_coast, y = plot_bins_ENV, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of ENV activity", x = "Distance to coast")+
  theme_bw()+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/ENV_season_distance.pdf",   
  plot = ENV_season_distance,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 25,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

##### Pnat ###########

formula_P <- Pnat ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast:area +
  
  #time variables 
  s(julian_day, by = area, bs = "cc", k =12) +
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
gam_bin_Pnat <- bam(formula_P,
               family = binomial, 
               data = dat_model, 
               method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren't helping to zero
               knots = list(julian_day = c(1, 366))
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Pnat)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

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


#model inspection
summary(gam_bin_Pnat)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Pnat)

###### plots ####


#Day
ds <- data_slice(gam_bin_Pnat, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Pnat, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]


range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]


Pnat_days = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  # ADD VERTICAL DASHED LINES:
  geom_vline(
    xintercept = c(135.5, 227.5),  
    linetype = "dashed",
    color = "grey",
    size = 0.5
  )+
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d( # default bins = 30 
    data = dat_model,
    aes(x = julian_day, y = plot_bins_Pnat, fill = after_stat(count)),
    #bins = dat_model[, length(unique(julian_day))]/5, 
    binwidth = c(5,0.05),
    drop = TRUE, 
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       #breaks = c(1, 10, 100, 500),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of Pnat activity", x = "Julian calendar day")+
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
  )

ggsave(
  filename = "plots/Pnat_days.pdf",   
  plot = Pnat_days,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 20,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)



###### across seasons and species ##########

formula_Ps <- Pnat ~ 
  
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
gam_bin_Pnats <- bam(formula_Ps,
                 family = binomial, 
                 data = dat_model, 
                 method = "fREML",
                 discrete = T, # Uses a fast approximation method (good for large data)
                 control = gam.control(trace = T), #for console output
                 #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Pnats)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_Pnats, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Pnats, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Pnat)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_Pnats)


###### plots ####


#Season
ds <- data_slice(gam_bin_Pnats, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Pnats, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]
#fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]

Pnat_season = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins_Pnat, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of Pnat activity", x = "Season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/Pnat_season.pdf",   
  plot = Pnat_season,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

#distance to coast
ds <- data_slice(gam_bin_Pnats,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
                 season = levels(season))
fv <- as.data.table(fitted_values(gam_bin_Pnats, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)",
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                               "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]
range_dat <- dat_model[, .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), 
                       by = .(area, season)]

# Merge the range info into your prediction data
fv <- as.data.table(merge(fv, range_dat, by = c("area", "season"), all.x = TRUE))

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]
# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv_trimmed[paste(area, season) %in% range_dat$p_us,]


Pnat_season_distance = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  facet_grid(area~season)+
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model,
    aes(x = distance_to_coast, y = plot_bins_Pnat, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of Pnat activity", x = "Distance to coast")+
  theme_bw()+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/Pnat_season_distance.pdf",   
  plot = Pnat_season_distance,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 25,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

##### Ppyg ###########

formula_Py <- Ppyg ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast:area +
  
  #time variables 
  s(julian_day, by = area, bs = "cc", k = 20) +
  #random effect of exact date
  s(fac_date, bs = "re") + 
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
gam_bin_Ppyg <- bam(formula_Py,
                    family = binomial, 
                    data = dat_model, 
                    method = "fREML",
                    discrete = T, # Uses a fast approximation method (good for large data)
                    control = gam.control(trace = T), #for console output
                    #select = TRUE # to shrink terms that aren't helping to zero
                    knots = list(julian_day = c(1, 366))
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppyg)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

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


#model inspection
summary(gam_bin_Ppyg)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Ppyg)

###### plots ####


#Day
ds <- data_slice(gam_bin_Ppyg, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Ppyg, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                     "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]


Ppyg_days = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  # ADD VERTICAL DASHED LINES:
  geom_vline(
    xintercept = c(135.5, 227.5),  
    linetype = "dashed",
    color = "grey",
    size = 0.5
  )+
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d( # default bins = 30 
    data = dat_model,
    aes(x = julian_day, y = plot_bins_Ppyg, fill = after_stat(count)),
    #bins = dat_model[, length(unique(julian_day))]/5, 
    binwidth = c(5,0.05),
    drop = TRUE, 
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       #breaks = c(1, 10, 100, 500),
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of Ppyg activity", x = "Julian calendar day")+
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
  )

ggsave(
  filename = "plots/Ppyg_days.png",   
  plot = Ppyg_days,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 20,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)



###### across seasons and species ##########

formula_Pys <- Ppyg ~ 
  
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
gam_bin_Ppygs <- bam(formula_Pys,
                     family = binomial, 
                     data = dat_model, 
                     method = "fREML",
                     discrete = T, # Uses a fast approximation method (good for large data)
                     control = gam.control(trace = T), #for console output
                     #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppygs)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_Ppygs, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Ppygs, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Ppyg)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_Ppygs)

###### plots ####


#Season
ds <- data_slice(gam_bin_Ppygs, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Ppygs, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                      "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]
# [FIX 5] see FIX 5 header above (ENV by season): CI no longer set to zero
# [FIX 5] (Ppyg by season; Fig. 3.6, Ppyg column)
# [FIX 5] original: fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]

Ppyg_season = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins_Ppyg, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of Ppyg activity", x = "Season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/Ppyg_season.pdf",   
  plot = Ppyg_season,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

#distance to coast
# >>> POST-PUBLICATION FIX 7 (2026-12-17): Ppyg distance-to-coast plot was made from the Pnat model
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   This block (copied from Pnat) used gam_bin_Pnats, Pnat observations and the Pnat label,
#   and overwrote the Pnat_season_distance object.
# Effect on the published report:
#   None: plots/Ppyg_season_distance.pdf is not used in the report.
# Original code is kept below as comments marked '[FIX 7] original:'.
# [FIX 7] original: ds <- data_slice(gam_bin_Pnats,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
ds <- data_slice(gam_bin_Ppygs,  distance_to_coast = evenly(distance_to_coast), area = levels(area),
# <<< END POST-PUBLICATION FIX 7
                 season = levels(season))
# [FIX 7]
# [FIX 7] original: fv <- as.data.table(fitted_values(gam_bin_Pnats, data = ds, scale = "response", 
fv <- as.data.table(fitted_values(gam_bin_Ppygs, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)",
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                    "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]
range_dat <- dat_model[, .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), 
                       by = .(area, season)]

# Merge the range info into your prediction data
fv <- as.data.table(merge(fv, range_dat, by = c("area", "season"), all.x = TRUE))

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]
# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv_trimmed[paste(area, season) %in% range_dat$p_us,]

# [FIX 7]
# [FIX 7] original: Pnat_season_distance = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
Ppyg_season_distance = ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  facet_grid(area~season)+
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model,
# [FIX 7]
# [FIX 7] original:     aes(x = distance_to_coast, y = plot_bins_Pnat, fill = after_stat(count)),
    aes(x = distance_to_coast, y = plot_bins_Ppyg, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
# [FIX 7]
# [FIX 7] original:   labs(y = "Modelled probability of Pnat activity", x = "Distance to coast")+
  labs(y = "Modelled probability of Ppyg activity", x = "Distance to coast")+
  theme_bw()+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/Ppyg_season_distance.pdf",   
# [FIX 7]
# [FIX 7] original:   plot = Pnat_season_distance,             
  plot = Ppyg_season_distance,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 35,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

##### Ppip ###########

formula_Pi <- Ppip ~ 
  
  #main effect of area
  area +
  
  #linear effect of distance to coast
  distance_to_coast:area +
  
  #time variables 
  s(julian_day, by = area, bs = "cc") +
  #random effect of exact date
  s(fac_date, bs = "re") + 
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
gam_bin_Ppip <- bam(formula_Pi,
                    family = binomial, 
                    data = dat_model, 
                    method = "fREML",
                    discrete = T, # Uses a fast approximation method (good for large data)
                    control = gam.control(trace = T), #for console output
                    #select = TRUE # to shrink terms that aren't helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppip)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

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


#model inspection
summary(gam_bin_Ppip)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_Ppip)

###### plots ####


#Day
ds <- data_slice(gam_bin_Ppip, julian_day = evenly(julian_day), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Ppip, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", "s(station_full)", "s(deployment_full)"))) 
fv[, area := factor(area, levels = c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                     "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

range_dat <- dat_model[, .(min_day = min(julian_day),
                           max_day = max(julian_day)), 
                       by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[julian_day >= min_day & julian_day <= max_day]
# [FIX 5] see FIX 5 header above (ENV by season): CI no longer set to zero
# [FIX 5] (Ppip day of year; not shown in the report)
# [FIX 5] original: fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]

Ppip_days = ggplot(fv_trimmed, aes(x = julian_day, y = .fitted)) +
  # ADD VERTICAL DASHED LINES:
  geom_vline(
    xintercept = c(135.5, 227.5),  
    linetype = "dashed",
    color = "grey",
    size = 0.5
  )+
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d( # default bins = 30 
    data = dat_model,
    aes(x = julian_day, y = plot_bins_Ppip, fill = after_stat(count)),
    #bins = dat_model[, length(unique(julian_day))]/5, 
    binwidth = c(5,0.05),
    drop = TRUE, 
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       #breaks = c(1, 10, 100, 500),
                       option = "viridis",
                       oob = scales::squish) +
# >>> POST-PUBLICATION FIX 8 (2026-12-17): Ppip plots were labelled 'Ppyg'
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   Copy-paste label in the Ppip plots.
# Effect on the published report:
#   None: the Ppip plots are not in the report.
# Original code is kept below as comments marked '[FIX 8] original:'.
# [FIX 8] original:   labs(y = "Modelled probability of Ppyg activity", x = "Julian calendar day")+
  labs(y = "Modelled probability of Ppip activity", x = "Julian calendar day")+
# <<< END POST-PUBLICATION FIX 8
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
  )

ggsave(
  filename = "plots/Ppip_days.pdf",   
  plot = Ppip_days,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 20,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)



###### across seasons and species ##########

formula_Pis <- Ppip ~ 
  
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
gam_bin_Ppips <- bam(formula_Pis,
                     family = binomial, 
                     data = dat_model, 
                     method = "fREML",
                     discrete = T, # Uses a fast approximation method (good for large data)
                     control = gam.control(trace = T), #for console output
                     #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_Ppips)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_Ppips, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_Ppips, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, Ppip)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_Ppips)

###### plots ####


#Season
ds <- data_slice(gam_bin_Ppips, season = levels(season), area = levels(area),
                 distance_to_coast = 10)
fv <- as.data.table(fitted_values(gam_bin_Ppips, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_type):areaFehmarn Belt","s(station_type):areaNorthern Kattegat",
                                              "s(station_type):areaNorth Sea","s(station_type):areaEastern Baltic Sea",
                                              "s(station_type):areaSouthern Kattegat", "s(station_type):areaWestern Baltic Sea",  
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels =  c("North Sea", "Northern Kattegat", "Southern Kattegat", 
                                      "Eastern Baltic Sea", "Western Baltic Sea", "Fehmarn Belt"))]

# Compute the season for each area in the observed data
range_dat <- dat_model[, .(u_s = (unique(season))), 
                       by = area][,p_us := paste(area, u_s)]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[paste(area, season) %in% range_dat$p_us,]
# [FIX 5] see FIX 5 header above (ENV by season): CI no longer set to zero
# [FIX 5] (Ppip by season; not shown in the report)
# [FIX 5] original: fv_trimmed[.se >50, c(".lower_ci", ".upper_ci") := 0]

Ppip_season = ggplot(fv_trimmed, aes(x = season, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  facet_grid(area ~.)+
  stat_bin2d(
    data = dat_model,
    aes(x = season, y = plot_bins_Ppip, fill = after_stat(count), width = after_stat(0.1)),
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
# [FIX 8] see FIX 8 above
# [FIX 8] original:   labs(y = "Modelled probability of Ppyg activity", x = "Season")+
  labs(y = "Modelled probability of Ppip activity", x = "Season")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/Ppip_season.pdf",   
  plot = Ppip_season,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

##### combined plots ##########

#season

All_season  <- All_season  + ggtitle( "Across species")
ENV_season <- ENV_season + ggtitle("ENV")
Pnat_season  <- Pnat_season  + ggtitle( "Pnat")
Ppyg_season <- Ppyg_season + ggtitle("Ppyg")


plots_season <- list(
  All_season, ENV_season, Pnat_season, Ppyg_season
)

plots_season <- lapply(plots_season, function(p) p + labs(x = NULL, y = NULL)+
                         theme(axis.text.x = element_text(angle = 45, hjust = 1))) 
plots_season[2:4] <- lapply(plots_season[2:4], function(p) p + theme(axis.text.y = element_blank()))
plots_season[1:3] <- lapply(plots_season[1:3], function(p) p + theme(strip.text = element_blank()))

Plots_season <- ggarrange(
  plotlist = plots_season, 
  ncol = 4, nrow = 1,
  widths = c(1.2,1,1,1.2),
  common.legend = TRUE,
  legend = "right"
)

Plots_season = annotate_figure(Plots_season, 
                                 left = text_grob("Modelled probability of bat activity", rot = 90, size = 16),
                               bottom = text_grob("Season", size = 16, hjust = 1.2))


ggsave(
  filename = "plots/Plots_season.png",   
  plot = Plots_season,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 26,                  
  height = 29,
  unit = "cm",
  dpi = 300,
  bg = "white"
)

#### weather analysis ############

#develop for northsea
# apply kattegat south
# (and westerly baltic)



##### NS ##########
dat_model_NS = dat_model[area == "North Sea" & location != "NSEI",]

formula_w <- bats_present ~ 
  
  #linear effect of distance to coast
  distance_to_coast+
  
  station_type +
  
  #weather variables
  s(mean_temp) +
  wind_speed +
  s(wind_direction, bs = "cc") +
  precip +
  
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

#spring model
#!! DOES NOT MAKE SENSE ONLY TWO DETECTIONS

#fall model
gam_bin_NS_w_fall <- bam(formula_w,
                           family = binomial, 
                           data = dat_model_NS[season == "fall",], 
                           method = "fREML",
                           discrete = T, # Uses a fast approximation method (good for large data)
                           control = gam.control(trace = T), #for console output
                           #select = TRUE # to shrink terms that aren"t helping to zero
)



#appraisal:
sim_res = simulateResiduals(gam_bin_NS_w_fall)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_NS_w_fall, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_NS[season == "fall",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_NS_w_fall, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_NS_w_fall)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_NS_w_fall)

###### plots ####

#Temp
ds <- data_slice(gam_bin_NS_w_fall, mean_temp = evenly(mean_temp),
                 distance_to_coast = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_NS_w_fall, data = ds, scale = "response", 
                    exclude = c("s(wind_direction)",
                                "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_NS[season == "fall", .(min_temp = min(mean_temp),
                           max_temp = max(mean_temp)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[mean_temp >= range_dat$min_temp & mean_temp <= range_dat$max_temp]

NS_fall_temp = ggplot(fv_trimmed, aes(x = mean_temp, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 25)
  ) +
  stat_bin2d(
    data = dat_model_NS[season == "fall",],
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),   # 1°C per bin on x-axis, 0.05 units on y-axis
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Temperature [C°]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind speed
ds <- data_slice(gam_bin_NS_w_fall, wind_speed = evenly(wind_speed),
                 distance_to_coast = 10, mean_temp = 18, precip = 0, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_NS_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_NS[season == "fall", .(min_wind = min(wind_speed),
                              max_wind = max(wind_speed))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[wind_speed >= range_dat$min_wind & wind_speed <= range_dat$max_wind]

NS_fall_wind_speed = ggplot(fv_trimmed, aes(x = wind_speed, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 20)
  ) +
  stat_bin2d(
    data = dat_model_NS[season == "fall",],
    aes(x = wind_speed, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish, 
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind speed [m/s]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind direction
ds <- data_slice(gam_bin_NS_w_fall, wind_direction = evenly(wind_direction), location = levels(location),
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_NS_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 
#to plot full bins
fv[,wind_direction_shifted := (wind_direction + 22.5) %% 360]
dat_model_NS[, wind_direction_shifted := (wind_direction + 22.5) %% 360]

NS_fall_wind_direction = ggplot(fv, aes(x = wind_direction_shifted, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_NS[season == "fall",],
    aes(x = wind_direction_shifted, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(45, 0.05),
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5),
                     labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind direction")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Precipitation
ds <- data_slice(gam_bin_NS_w_fall, precip = evenly(precip), 
# >>> POST-PUBLICATION FIX 11 (2026-12-17): precipitation predictions did not fix wind speed
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   Report Section 2.5.3 fixes wind speed at 3 m/s; the precipitation slices left it at the
#   data_slice() default.
# Effect on the published report:
#   None: precipitation effects are not shown in the report.
# Original code is kept below as comments marked '[FIX 11] original:'.
# [FIX 11] original:                  distance_to_coast = 10, mean_temp = 18, wind_direction = 0)
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, wind_direction = 0)
# <<< END POST-PUBLICATION FIX 11
fv <- as.data.table(fitted_values(gam_bin_NS_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_NS[season == "fall", .(min_precip = min(precip),
                                              max_precip = max(precip)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[precip >= range_dat$min_precip & precip <= range_dat$max_precip]

NS_fall_precip = ggplot(fv_trimmed, aes(x = precip, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 4)
  ) +
  stat_bin2d(
    data = dat_model_NS[season == "fall",],
    aes(x = precip, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(0.25, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 1200)) +
  labs(y = "Modelled probability of bat activity", x = "Precipitation [mm]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#weather plot
NS_fall_weather <- ggarrange(NS_fall_temp, 
                             NS_fall_wind_speed, NS_fall_wind_direction, 
                             labels = c("A", "B", "C"),
                             ncol = 1, nrow = 3
                             )
NS_fall_weather = annotate_figure(NS_fall_weather, 
                                  top = text_grob("North sea, fall", 
                                  face = "bold", size = 19, x = 0, hjust = 0, y = 1.05, vjust = 1))

ggsave(
  filename = "plots/NS_fall_weather_test.pdf",   
  plot = NS_fall_weather,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 25,                  
  height = 30,
  unit = "cm",
  dpi = 300                    
)

##### Southern Kattegat ##########

dat_model_SK = dat_model[area =="Southern Kattegat",]

#spring model
gam_bin_SK_w_spring <- bam(formula_w,
                         family = binomial, 
                         data = dat_model_SK[season == "spring",], 
                         #method = "fREML",
                         discrete = T, # Uses a fast approximation method (good for large data)
                         control = gam.control(trace = T), #for console output
                         #select = TRUE # to shrink terms that aren"t helping to zero
)


#fall model
gam_bin_SK_w_fall <- bam(formula_w,
                         family = binomial, 
                         data = dat_model_SK[season == "fall",], 
                         #method = "fREML",
                         discrete = T, # Uses a fast approximation method (good for large data)
                         control = gam.control(trace = T), #for console output
                         #select = TRUE # to shrink terms that aren"t helping to zero
)



#appraisal:
sim_res = simulateResiduals(gam_bin_SK_w_spring)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_SK_w_spring, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_SK[season == "spring",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_SK_w_spring, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_SK_w_spring)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_SK_w_spring)

###### Spring ####

#Temp
ds <- data_slice(gam_bin_SK_w_spring, mean_temp = evenly(mean_temp),
                 distance_to_coast = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "spring", .(min_temp = min(mean_temp),
                                              max_temp = max(mean_temp)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[mean_temp >= range_dat$min_temp & mean_temp <= range_dat$max_temp]

SK_spring_temp = ggplot(fv_trimmed, aes(x = mean_temp, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 25)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "spring",],
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),   # 1°C per bin on x-axis, 0.05 units on y-axis
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Temperature [C°]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind speed
ds <- data_slice(gam_bin_SK_w_spring, wind_speed = evenly(wind_speed),
                 distance_to_coast = 10, mean_temp = 10, precip = 0, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "spring", .(min_wind = min(wind_speed),
                                              max_wind = max(wind_speed))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[wind_speed >= range_dat$min_wind & wind_speed <= range_dat$max_wind]

SK_spring_wind_speed = ggplot(fv_trimmed, aes(x = wind_speed, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 20)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "spring",],
    aes(x = wind_speed, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind speed [m/s]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind direction
ds <- data_slice(gam_bin_SK_w_spring, wind_direction = evenly(wind_direction), location = levels(location),
                 distance_to_coast = 10, mean_temp = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 
#to plot full bins
fv[,wind_direction_shifted := (wind_direction + 22.5) %% 360]
dat_model_SK[, wind_direction_shifted := (wind_direction + 22.5) %% 360]

SK_spring_wind_direction = ggplot(fv, aes(x = wind_direction_shifted, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "spring",],
    aes(x = wind_direction_shifted, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(45, 0.05),
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5),
                     labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind direction")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Precipitation
ds <- data_slice(gam_bin_SK_w_spring, precip = evenly(precip), 
# [FIX 11]
# [FIX 11] original:                  distance_to_coast = 10, mean_temp = 10, wind_direction = 0)
                 distance_to_coast = 10, mean_temp = 10, wind_speed = 3, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "spring", .(min_precip = min(precip),
                                              max_precip = max(precip)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[precip >= range_dat$min_precip & precip <= range_dat$max_precip]

SK_spring_precip = ggplot(fv_trimmed, aes(x = precip, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 4)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "spring",],
    aes(x = precip, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(0.25, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 1200)) +
  labs(y = "Modelled probability of bat activity", x = "Precipitation [mm]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )



#weather plot
SK_spring_weather <- ggarrange(SK_spring_temp, SK_spring_precip, 
                             SK_spring_wind_speed, SK_spring_wind_direction, 
                             labels = c("A", "B", "C", "D"),
                             ncol = 2, nrow = 2
)
SK_spring_weather = annotate_figure(SK_spring_weather, 
                                  top = text_grob("Southern Kattegat, spring", 
                                                  face = "bold", size = 19, x = 0, hjust = 0, y = 1.05, vjust = 1))

ggsave(
  filename = "plots/SK_spring_weather.pdf",   
  plot = SK_spring_weather,             
  device = cairo_pdf,          # high-quality PDF rendering
  width = 35,                  
  height = 25,
  unit = "cm",
  dpi = 300                    
)

###### Fall ####

#Temp
ds <- data_slice(gam_bin_SK_w_fall, mean_temp = evenly(mean_temp),
                 distance_to_coast = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "fall", .(min_temp = min(mean_temp),
                                                max_temp = max(mean_temp)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[mean_temp >= range_dat$min_temp & mean_temp <= range_dat$max_temp]

SK_fall_temp = ggplot(fv_trimmed, aes(x = mean_temp, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 25)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "fall",],
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),   # 1°C per bin on x-axis, 0.05 units on y-axis
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Temperature [C°]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind speed
ds <- data_slice(gam_bin_SK_w_fall, wind_speed = evenly(wind_speed),
                 distance_to_coast = 10, mean_temp = 18, precip = 0, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "fall", .(min_wind = min(wind_speed),
                                                max_wind = max(wind_speed))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[wind_speed >= range_dat$min_wind & wind_speed <= range_dat$max_wind]

SK_fall_wind_speed = ggplot(fv_trimmed, aes(x = wind_speed, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 20)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "fall",],
    aes(x = wind_speed, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind speed [m/s]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind direction
ds <- data_slice(gam_bin_SK_w_fall, wind_direction = evenly(wind_direction), location = levels(location),
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 
#to plot full bins
fv[,wind_direction_shifted := (wind_direction + 22.5) %% 360]

SK_fall_wind_direction = ggplot(fv, aes(x = wind_direction_shifted, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "fall",],
    aes(x = wind_direction_shifted, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(45, 0.05),
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5),
                     labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind direction")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Precipitation
ds <- data_slice(gam_bin_SK_w_fall, precip = evenly(precip), 
# [FIX 11]
# [FIX 11] original:                  distance_to_coast = 10, mean_temp = 18, wind_direction = 0)
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_SK_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_SK[season == "fall", .(min_precip = min(precip),
                                                max_precip = max(precip)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[precip >= range_dat$min_precip & precip <= range_dat$max_precip]

SK_fall_precip = ggplot(fv_trimmed, aes(x = precip, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 4)
  ) +
  stat_bin2d(
    data = dat_model_SK[season == "fall",],
    aes(x = precip, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(0.25, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 1200)) +
  labs(y = "Modelled probability of bat activity", x = "Precipitation [mm]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )



#weather plot
SK_fall_weather <- ggarrange(SK_fall_temp, SK_fall_precip, 
                               SK_fall_wind_speed, SK_fall_wind_direction, 
                               labels = c("A", "B", "C", "D"),
                               ncol = 2, nrow = 2
)
SK_fall_weather = annotate_figure(SK_fall_weather, 
                                    top = text_grob("Southern Kattegat, fall", 
                                                    face = "bold", size = 19, x = 0, hjust = 0, y = 1.05, vjust = 1))
##### Western Baltic #####

dat_model_WB = dat_model[area =="Western Baltic Sea",]

#spring model
gam_bin_WB_w_spring <- bam(formula_w,
                           family = binomial, 
                           data = dat_model_WB[season == "spring",], 
                           #method = "fREML",
                           discrete = T, # Uses a fast approximation method (good for large data)
                           control = gam.control(trace = T), #for console output
                           #select = TRUE # to shrink terms that aren"t helping to zero
)


#fall model
gam_bin_WB_w_fall <- bam(formula_w,
                         family = binomial, 
                         data = dat_model_WB[season == "fall",], 
                         #method = "fREML",
                         discrete = T, # Uses a fast approximation method (good for large data)
                         control = gam.control(trace = T), #for console output
                         #select = TRUE # to shrink terms that aren"t helping to zero
)



#appraisal:
sim_res = simulateResiduals(gam_bin_WB_w_spring)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_WB_w_spring, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_WB[season == "spring",] %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_WB_w_spring, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

summary(gam_bin_WB_w_spring)

#If the diagnostic "k' index" is near 1 or p-value < 0.05, your k may be too small.
#If the effective degrees of freedom (edf) is close to k-1, consider increasing k.
k.check(gam_bin_WB_w_spring)

###### Spring ####

#Temp
ds <- data_slice(gam_bin_WB_w_spring, mean_temp = evenly(mean_temp),
                 distance_to_coast = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "spring", .(min_temp = min(mean_temp),
                                                max_temp = max(mean_temp)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[mean_temp >= range_dat$min_temp & mean_temp <= range_dat$max_temp]

WB_spring_temp = ggplot(fv_trimmed, aes(x = mean_temp, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 25)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "spring",],
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),   # 1°C per bin on x-axis, 0.05 units on y-axis
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Temperature [C°]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind speed
ds <- data_slice(gam_bin_WB_w_spring, wind_speed = evenly(wind_speed),
                 distance_to_coast = 10, mean_temp = 10, precip = 0, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "spring", .(min_wind = min(wind_speed),
                                                max_wind = max(wind_speed))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[wind_speed >= range_dat$min_wind & wind_speed <= range_dat$max_wind]

WB_spring_wind_speed = ggplot(fv_trimmed, aes(x = wind_speed, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 20)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "spring",],
    aes(x = wind_speed, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)) +
  labs(y = "Modelled probability of bat activity", x = "Wind speed [m/s]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind direction
ds <- data_slice(gam_bin_WB_w_spring, wind_direction = evenly(wind_direction), location = levels(location),
                 distance_to_coast = 10, mean_temp = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 
#to plot full bins
fv[,wind_direction_shifted := (wind_direction + 22.5) %% 360]
dat_model_WB[, wind_direction_shifted := (wind_direction + 22.5) %% 360]

WB_spring_wind_direction = ggplot(fv, aes(x = wind_direction_shifted, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "spring",],
    aes(x = wind_direction_shifted, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(45, 0.05),
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5),
                     labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Wind direction")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Precipitation
ds <- data_slice(gam_bin_WB_w_spring, precip = evenly(precip), 
                 distance_to_coast = 10, mean_temp = 10, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_spring, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "spring", .(min_precip = min(precip),
                                                max_precip = max(precip)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[precip >= range_dat$min_precip & precip <= range_dat$max_precip]

WB_spring_precip = ggplot(fv_trimmed, aes(x = precip, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 4)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "spring",],
    aes(x = precip, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(0.25, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 1200)) +
  labs(y = "Modelled probability of bat activity", x = "Precipitation [mm]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


###### Fall ####

#Temp
ds <- data_slice(gam_bin_WB_w_fall, mean_temp = evenly(mean_temp),
                 distance_to_coast = 10, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "fall", .(min_temp = min(mean_temp),
                                              max_temp = max(mean_temp)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[mean_temp >= range_dat$min_temp & mean_temp <= range_dat$max_temp]

WB_fall_temp = ggplot(fv_trimmed, aes(x = mean_temp, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 25)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "fall",],
    aes(x = mean_temp, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),   # 1°C per bin on x-axis, 0.05 units on y-axis
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Temperature [C°]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind speed
ds <- data_slice(gam_bin_WB_w_fall, wind_speed = evenly(wind_speed),
                 distance_to_coast = 10, mean_temp = 18, precip = 0, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "fall", .(min_wind = min(wind_speed),
                                              max_wind = max(wind_speed))]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[wind_speed >= range_dat$min_wind & wind_speed <= range_dat$max_wind]

WB_fall_wind_speed = ggplot(fv_trimmed, aes(x = wind_speed, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 20)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "fall",],
    aes(x = wind_speed, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(1, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 450)
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Wind speed [m/s]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Wind direction
ds <- data_slice(gam_bin_WB_w_fall, wind_direction = evenly(wind_direction), location = levels(location),
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, precip = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 
#to plot full bins
fv[,wind_direction_shifted := (wind_direction + 22.5) %% 360]

WB_fall_wind_direction = ggplot(fv, aes(x = wind_direction_shifted, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "fall",],
    aes(x = wind_direction_shifted, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(45, 0.05),
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5),
                     labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
# >>> POST-PUBLICATION FIX 4 (2026-12-17): colour scale of the Western Baltic fall wind-direction panel
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   The fill limits were commented out for this panel only, so its colours were scaled to its own
#   counts (up to 835) while the combined figure shows one shared legend (1-450).
# Effect on the published report:
#   Fig. 3.9, bottom-right panel: colours of the observed-value squares did not match the legend.
#   Model results are not affected.
# Original code is kept below as comments marked '[FIX 4] original:'.
# [FIX 4] original:                        #limits = c(1, 450)
                       limits = c(1, 450)
# <<< END POST-PUBLICATION FIX 4
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Wind direction")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )


#Precipitation
ds <- data_slice(gam_bin_WB_w_fall, precip = evenly(precip), 
# [FIX 11]
# [FIX 11] original:                  distance_to_coast = 10, mean_temp = 18, wind_direction = 0)
                 distance_to_coast = 10, mean_temp = 18, wind_speed = 3, wind_direction = 0)
fv <- as.data.table(fitted_values(gam_bin_WB_w_fall, data = ds, scale = "response", 
                                  exclude = c("s(wind_direction)",
                                              "s(fac_date)", "s(location)", "s(station_full)", "s(deployment_full)"))) 

range_dat <- dat_model_WB[season == "fall", .(min_precip = min(precip),
                                              max_precip = max(precip)),]

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[precip >= range_dat$min_precip & precip <= range_dat$max_precip]

WB_fall_precip = ggplot(fv_trimmed, aes(x = precip, y = .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2) +
  geom_line(size = 0.7) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  scale_x_continuous(
    limits = c(-0.1, 4)
  ) +
  stat_bin2d(
    data = dat_model_WB[season == "fall",],
    aes(x = precip, y = plot_bins, fill = after_stat(count)),
    alpha = 0.6,
    binwidth = c(0.25, 0.05),
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish,
                       limits = c(1, 1200)
                       ) +
  labs(y = "Modelled probability of bat activity", x = "Precipitation [mm]")+
  theme_bw(base_size = 16)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )




##### combined plots ##########


NS_fall_temp  <- NS_fall_temp  + ggtitle( "North Sea, fall")
SK_spring_temp <- SK_spring_temp + ggtitle("Southern Kattegat, spring")
SK_fall_temp  <- SK_fall_temp  + ggtitle( "Southern Kattegat, fall")
WB_spring_temp <- WB_spring_temp + ggtitle("Western Baltic, spring")
WB_fall_temp  <- WB_fall_temp  + ggtitle( "Western Baltic, fall")


plots_spring <- list(
  SK_spring_temp, WB_spring_temp,
  SK_spring_wind_speed, WB_spring_wind_speed, 
  SK_spring_wind_direction, WB_spring_wind_direction
)

plots_fall <- list(
  NS_fall_temp, SK_fall_temp, WB_fall_temp,
  NS_fall_wind_speed,SK_fall_wind_speed,WB_fall_wind_speed,
  NS_fall_wind_direction, SK_fall_wind_direction, WB_fall_wind_direction
)

legend <- get_legend(plots_spring[[1]] + theme(legend.position = "right"))

plots_spring <- lapply(plots_spring, function(p) p + labs(x = NULL, y = NULL)+ theme(legend.position = "none")) 
plots_fall <- lapply(plots_fall, function(p) p + labs(x = NULL, y = NULL)+ theme(legend.position = "none")) 


# Row 1: Temperature
row1 <- ggarrange(plotlist = plots_spring[1:2], ncol = 2, nrow = 1, align = "hv")
row1 <- annotate_figure(row1, bottom = text_grob("Temperature [C°]", size = 16, vjust = -0.3))

# Row 2: Wind speed
row2 <- ggarrange(plotlist = plots_spring[3:4], ncol = 2, nrow = 1, align = "hv")
row2 <- annotate_figure(row2, bottom = text_grob("Wind speed [m/s]", size = 16, vjust = -0.3))

# Row 3: Wind direction
row3 <- ggarrange(plotlist = plots_spring[5:6], ncol = 2, nrow = 1, align = "hv")
row3 <- annotate_figure(row3, bottom = text_grob("Wind direction", size = 16, vjust = -0.3))

rows_combined <- ggarrange(row1, row2, row3, ncol = 1, align = "v")

Spring_weather <- ggarrange(
  rows_combined,legend, 
  ncol = 2, widths = c(5, 1)
)

Spring_weather = annotate_figure(Spring_weather, 
                               left = text_grob("Modelled probability of bat activity", rot = 90, size = 16))


# Row 1: Temperature
row1 <- ggarrange(plotlist = plots_fall[1:3], ncol = 3, nrow = 1, align = "hv")
row1 <- annotate_figure(row1, bottom = text_grob("Temperature [C°]", size = 16, vjust = -0.3))

# Row 2: Wind speed
row2 <- ggarrange(plotlist = plots_fall[4:6], ncol = 3, nrow = 1, align = "hv")
row2 <- annotate_figure(row2, bottom = text_grob("Wind speed [m/s]", size = 16, vjust = -0.3))

# Row 3: Wind direction
row3 <- ggarrange(plotlist = plots_fall[7:9], ncol = 3, nrow = 1, align = "hv")
row3 <- annotate_figure(row3, bottom = text_grob("Wind direction", size = 16, vjust = -0.3))

rows_combined <- ggarrange(row1, row2, row3, ncol = 1, align = "v")

Fall_weather <- ggarrange(
  rows_combined,legend, 
  ncol = 2, widths = c(7, 1)
)

Fall_weather = annotate_figure(Fall_weather, 
                                 left = text_grob("Modelled probability of bat activity", rot = 90, size = 16))




ggsave(
  filename = "plots/Fall_weather_update.png",   
  plot = Fall_weather,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 30,                  
  height = 25,
  unit = "cm",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = "plots/Spring_weather_update.png",   
  plot = Spring_weather,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 25,                  
  height = 25,
  unit = "cm",
  dpi = 300,
  bg = "white"
)

# 
# 
# #distance plot
# final_plot_distance <- (p2 / (p2_spring | p2_summer| p2_fall)) +
#   plot_layout( guides = "collect") +
#   plot_annotation(
#     title = "Effect of distance to coast on bat activity",
#     theme = theme(plot.title = element_text(size = 16, face = "bold"))
#   ) &
#   theme(legend.position = "top")

#### station type #####

# Subset for KFI
dat_model_ST = dat_model[location == 'KFI' & season == "fall",]

# Subset for turbines with nacelle recorders as well and nights with active
# nacelle recorders to balance the dataset somewhat
nacelle_stations = dat_model_ST[station_type == 'N', station]
dat_model_ST = dat_model_ST[station %in% nacelle_stations,]
nacelle_nights = dat_model_ST[station_type == 'N', night]
dat_model_ST = dat_model_ST[night %in% nacelle_nights,]


formula_ST <- ENV ~ 
  
  #main effect of station type
  station_type +
  
  s(fac_date, bs = "re")+ 
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin_ST <- bam(formula_ST,
               family = binomial, 
               data = dat_model_ST, 
               method = "fREML",
               discrete = T, # Uses a fast approximation method (good for large data)
               control = gam.control(trace = T), #for console output
               #select = TRUE # to shrink terms that aren't helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_ST)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_ST, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_ST %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_ST, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, ENV)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_ST)

beta <- 1.3894
se   <- 0.5259
 
lower <- beta - 1.96 * se  # 1.3894 - 1.96*0.5259 ≈ 0.359
upper <- beta + 1.96 * se  # 1.3894 + 1.96*0.5259 ≈ 2.419
 
OR <- exp(beta)             # exp(1.3894) ≈ 4.01
OR_CI <- exp(c(lower, upper)) # exp(0.359, 2.419) ≈ (1.43, 11.23)

OR          # ~4.0
OR_CI       # ~1.43 

emm_ST <- emmeans(gam_bin_ST, ~ station_type, 
                        type = "response")
# >>> POST-PUBLICATION FIX 10 (2026-12-17): station-type contrasts were computed on the year model
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   Leftover copy: pairs() was called on emm_loc_year instead of emm_ST.
# Effect on the published report:
#   None: the odds ratio in Section 3.6 was computed by hand above (exp(beta)) and agrees with
#   the raw ENV counts (OR 4.02).
# Original code is kept below as comments marked '[FIX 10] original:'.
# [FIX 10] original: emm_pairs <- pairs(emm_loc_year, by = "location", type = "response")
emm_pairs <- pairs(emm_ST, type = "response")
# <<< END POST-PUBLICATION FIX 10

# Get confidence intervals
confint(emm_pairs, level = 0.95) 

#Day
ds <- data_slice(gam_bin_ST, station_type = levels(station_type))
fv <- as.data.table(fitted_values(gam_bin_ST, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
fv[, station_type := factor(station_type, levels = c("N", "TP"),
                            labels = c("Nacelle", "Transition piece"))]
dat_model_ST[, station_type := factor(station_type, levels = c("N", "TP"),
                            labels = c("Nacelle", "Transition piece"))]

KFI_type = ggplot(fv, aes(x = station_type, y = .fitted)) +
  geom_errorbar(aes(ymin = .lower_ci, ymax = .upper_ci), width=.1) +
  geom_point(size = 2) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1),
    limits = c(-0.1, 1.1)
  ) +
  stat_bin2d(
    data = dat_model_ST,
# >>> POST-PUBLICATION FIX 3 (2026-12-17): observed values in the recording-height plot showed all bats, not ENV
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   The model is for ENV, but the coloured squares used plot_bins (any bat present).
# Effect on the published report:
#   Fig. 3.11 only: the transition-piece squares showed 18 nights present / 126 absent instead
#   of 11 / 133 for ENV. Nacelle squares are unchanged (6 / 292). The model, the odds ratio
#   (4.01, CI [1.43, 11.25], p = 0.008) and the predicted values are not affected.
# Original code is kept below as comments marked '[FIX 3] original:'.
# [FIX 3] original:     aes(x = station_type, y = plot_bins, fill = after_stat(count), width = after_stat(0.1)),
    aes(x = station_type, y = plot_bins_ENV, fill = after_stat(count), width = after_stat(0.1)),
# <<< END POST-PUBLICATION FIX 3
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Number of\nobservations", 
                       trans = "log10",
                       option = "viridis",
                       oob = scales::squish) +
  labs(y = "Modelled probability of ENV activity", x = "Recording height")+
  theme_bw(base_size = 12)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )

ggsave(
  filename = "plots/KFI_type.png",   
  plot = KFI_type,             
  #device = cairo_pdf,          # high-quality PDF rendering
  width = 13,                  
  height = 11,
  unit = "cm",
  dpi = 300                    
)


#### map estimates ##########

dat_model_m1 = dat_model[location == "AHO" | location == "NSI"]

formula_m <- bats_present ~ 
  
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
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re")+ 
  s(deployment_full, bs = "re")

#full model
gam_bin_m1 <- bam(formula_m,
                 family = binomial, 
                 data = dat_model_m1, 
                 method = "fREML",
                 discrete = T, # Uses a fast approximation method (good for large data)
                 control = gam.control(trace = T), #for console output
                 #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_m1)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(
  gam_bin_m1, 
  point_alpha = 0.25,
  method = "simulate",
  type = 'deviance'
)

dat_model_m1 %>% 
  as_tibble %>% 
  mutate(
    pred = predict(gam_bin_m1, ., type = "response") %>% 
      as.vector()
  ) |> 
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1, intercept = 0, color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_m1)

###### estimates ####


#Day
ds <- data_slice(gam_bin_m1, season = "fall", area = "Western Baltic Sea",
                 distance_to_coast = c(3:80))
fv <- as.data.table(fitted_values(gam_bin_m1, data = ds, scale = "response", 
                                  exclude = c("s(fac_date)", 
                                              "s(location)", 
                                              "s(station_full)", 
                                              "s(deployment_full)"))) 
range_dat <- dat_model_m1[season == "fall" & area == "Western Baltic Sea", .(min_dist = min(distance_to_coast),
                           max_dist = max(distance_to_coast)), by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[distance_to_coast >= min_dist & distance_to_coast <= max_dist]

# >>> POST-PUBLICATION FIX 6 (2026-12-17): high-sensitivity baseline restored to the method used in the report
# Changed after publication of DCE Scientific Report No. 691 (Smeele et al. 2026).
# Problem:
#   Report Section 2.5.2 uses the minimum predicted Aflandshage probability over distance as the
#   baseline. Commit 84ddfe8 (18 Dec 2025) used the prediction at 9 km and rounded it to two
#   decimals. Re-fitting shows that the published numbers come from the unrounded minimum,
#   which lies at 7 km; that code was never committed. This restores it.
# Effect on the published report:
#   None: the report is correct. With this code, map_estimates reproduces the published values:
#     10 %: 21.0 km (row '10%', estimate), CI 3.5 (row '10% uCI', lower_ci) to 40.8
#           (row '10% lCI', upper_ci)  -> published as 21 [3, 40]
#      1 %: 67.6 km, CI 47.1 to 108.6                              -> published as 67 [47, 108]
#   The 9 km / rounded version gave 18.0 [1.6, 35.4] and 64.6 [46.0, 102.3].
#   Note: the report truncated rather than rounded; rounded it would be 21 [4, 41] and 68 [47, 109].
# Original code is kept below as comments marked '[FIX 6] original:'.
# [FIX 6] original: #high_risk = round(fv_trimmed[, min(.fitted)], 2)
# [FIX 6] original: high_risk = round(fv_trimmed[distance_to_coast == 9, .fitted], 2)
# [FIX 6] original: high_risk_lci = round(fv_trimmed[distance_to_coast == 9, .lower_ci], 2)
# [FIX 6] original: high_risk_uci = round(fv_trimmed[distance_to_coast == 9, .upper_ci], 2)
ref_row <- fv_trimmed[which.min(.fitted)]  # minimum over the observed Aflandshage fall range (7 km)
high_risk     = ref_row$.fitted
high_risk_lci = ref_row$.lower_ci
high_risk_uci = ref_row$.upper_ci
# <<< END POST-PUBLICATION FIX 6

med_risk = 0.1*high_risk
med_risk_lci = 0.1*high_risk_lci
med_risk_uci = 0.1*high_risk_uci

low_risk = 0.01*high_risk
low_risk_lci = 0.01*high_risk_lci
low_risk_uci = 0.01*high_risk_uci

distances = data.table(risk = c(med_risk, med_risk_lci, med_risk_uci, low_risk, low_risk_lci, low_risk_uci))

cond = c("estimate", "low", "high")

map_estimates = data.table(limit = c("10%","10% lCI","10% uCI",
                                     "1%","1% lCI", "1% uCI"), 
                           estimate = numeric(6),
                           lower_ci = numeric(6),
                           upper_ci = numeric(6))

f_distance <- function(distance, target_cond, target_prob) {
  dat_tmp <- data_slice(
    gam_bin_m1,
    distance_to_coast = distance,
    area = "North Sea",
    season = "fall"
  )
  # fitted_values() returns a data frame with .value column
  pred <- fitted_values(gam_bin_m1, data = dat_tmp, scale = "response",
                        exclude = c("s(fac_date)", 
                                    "s(location)", 
                                    "s(station_full)", 
                                    "s(deployment_full)"))
  if(target_cond == "estimate"){
    return(pred$.fitted - target_prob)
  } else if (target_cond == "low"){
    return(pred$.lower_ci - target_prob)
  } else if (target_cond == "high"){
    return(pred$.upper_ci - target_prob)
  }
  
}

map_estimates[, value := distances$risk]

for (i in 1:length(distances$risk)){
  
  target_prob = distances$risk[i]
  L <- 1#dat_model_m1[area == "North Sea", min(distance_to_coast)]
  U <- 150#dat_model_m1[area == "North Sea", max(distance_to_coast)]
  
  for (j in 2:4){
    target_cond = cond[j-1]
   
    fL <- f_distance(L, target_cond, target_prob)
    fU <- f_distance(U, target_cond, target_prob)
    
    if (fL * fU <= 0) { #to catch in case CI never reaches value
      
      root <- uniroot(
        function(x) f_distance(x, target_cond = target_cond, target_prob = target_prob),
        lower = L,
        upper = U
      )
      
      map_estimates[i, j] <- round(root$root, 2)
      
    } else {
      
      map_estimates[i, j] <- NA_real_
    }
  }
  
}



###### extra

ggplot(fv_trimmed, aes(x = distance_to_coast, y = area, fill = .fitted)) +
  geom_tile() +
  scale_fill_viridis_c(option = "plasma", name = ".fitted") +
  theme_minimal(base_size = 14) +
  facet_grid(season~.)
labs(
  title = "Predicted values (.fitted) by distance to coast and area",
  x = "Distance to coast",
  y = "Area")

ggplot(fv_trimmed, aes(x = distance_to_coast, y = .fitted, color = area)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = area), alpha = 0.2, color = NA) +
  theme_minimal() +
  scale_color_viridis_d() +
  scale_fill_viridis_d() +
  facet_grid(season~.)
labs(
  title = "Predicted .fitted values vs. distance to coast",
  x = "Distance to coast",
  y = ".fitted")

#### 
formula_m2 <- bats_present ~
  
  #main effects of area and season
  area +
  season +
  
  #linear effect of distance to coast
  te(long, lat, by = area, bs= "tp")+
  
  #time variables
  season:area +
  #random effect of exact date
  s(fac_date, bs = "re") +
  #random effect of year on day
  # allow bat_year to gently wiggle the pattern -> small k
  #s(julian_day, bat_year, bs = "fs", k = 10)+  # small k = smoother fit
  
  #random effect of deployment nested within station within location
  s(location, bs = "re") +
  s(station_full, bs = "re") +
  s(deployment_full, bs = "re")

#full model
gam_bin_m2 <- bam(
  formula_m2,
  family = binomial,
  data = dat_model_m1,
  method = "fREML",
  discrete = T,
  # Uses a fast approximation method (good for large data)
  control = gam.control(trace = T),
  #for console output
  #select = TRUE # to shrink terms that aren"t helping to zero
)

#appraisal:
sim_res = simulateResiduals(gam_bin_m2)
plot(sim_res)
testDispersion(sim_res) #neglectably small disp. value < 1
testZeroInflation(sim_res)

appraise(gam_bin_m2,
         point_alpha = 0.25,
         method = "simulate",
         type = 'deviance')

dat_model_m1 %>%
  as_tibble %>%
  mutate(pred = predict(gam_bin_m2, ., type = "response") %>%
           as.vector()) |>
  ggplot(aes(pred, bats_present)) +
  geom_bin2d(binwidth = 0.1) +
  stat_summary_bin(fun.data = mean_se) +
  geom_abline(slope = 1,
              intercept = 0,
              color = "firebrick") +
  scale_fill_viridis_c(trans = "log10")

#model inspection
summary(gam_bin_m2)
k.check(gam_bin_m2)

### estimates 


#Day
ds <- data_slice(
  gam_bin_m2,
  season = levels(season),
  area = levels(area),
  lat = evenly(lat),
  long = evenly(long)
)
fv <- as.data.table(fitted_values(
  gam_bin_m2,
  data = ds,
  scale = "response",
  exclude = c(
    "s(fac_date)",
    "s(location)",
    "s(station_full)",
    "s(deployment_full)"
  )
))

fv[, season := factor(season, levels = c("spring", "summer", "fall"))]
fv[, area := factor(area, levels = c("North Sea", "Western Baltic Sea"))]

range_dat <- dat_model_m1[, .(min_lat = min(lat),
                              max_lat = max(lat),
                              min_long = min(long),
                              max_long = max(long)), by = area]

# Merge the range info into your prediction data
fv <- merge(fv, range_dat, by = "area", all.x = TRUE)

# Keep only predictions within the observed range for that area
fv_trimmed <- fv[(lat >= min_lat &
                   lat <= max_lat) &
                   (long >= min_long &
                      long <= max_long)]

fv_trimmed[, c("fac_date", "location", "station_full", "deployment_full") := NULL]

ggplot(fv_trimmed, aes(x = long, y = lat, fill = .fitted)) +
  geom_tile() +
  scale_fill_viridis_c(option = "plasma", trans = "log", name = "Fitted") +
  facet_wrap(.~ season) +
  theme_minimal(base_size = 14) +
  coord_fixed()+
  labs(
    title = "Predicted occurrence by latitude and longitude",
    x = "Longitude",
    y = "Latitude"
  )

ggplot(fv_trimmed, aes(x = long, y = lat)) +
  geom_tile(aes(fill = .fitted)) +
  geom_contour(aes(z = .se), color = "black", alpha = 0.4, bins = 4) +
  scale_fill_viridis_c(option = "plasma", trans = "log", name = "Fitted") +
  coord_fixed() +
  facet_wrap(~ season) +
  theme_minimal() +
  labs(
    title = "Predicted .fitted with uncertainty contours",
    subtitle = "Contours = standard error levels"
  )
