# Paige Ferguson
# created on: Oct 23, 2025
# last edited: Dec 29, 2026

# For analysing microbial data (SIR, PLFAs)

#Load in libraries:
library(tidyverse)
library(sf)
library(glmmTMB)
library(piecewiseSEM)
library(lme4)
library(DHARMa)
library(car)
library(ggplot2)
library(patchwork)
library(GGally)
library(readxl)
library(MuMIn)
library(performance)

# Load in the functions:
source("scripts/04b_functions_for_DA.R")

# Read in data
microbial <- read_rds("data/data_all_clean.rds")$microbial
PLFA_cat <- read_rds("data/data_all_clean.rds")$PLFA_cat

# Clean data without microbial data:
plotdata_all <- load_plot_level_data(OH_contam = "remove")

# Adding clay_silt column
plotdata_all = plotdata_all %>%
  mutate(clay_silt = 100-sand_percent)

# merge
microbial <- plotdata_all %>%
  left_join(microbial, by=join_by(PlotID))

# data set without 31132:
microbial2<- microbial%>%
  filter(PlotID!=31132)

# ---------------------------- #
# COMPARING BIOMASS ESTIMATES  #
# ---------------------------- #

ggplot(microbial2, aes(x=total_PLFA_US, y=meanCO2))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) +
  theme_bw() +
  labs(x = expression("Total PLFA"~(nmol~g^-1~soil)), y = expression("Respiration"~(mu*g~CO[2]*C~hr^-1~g^-1~soil)))

lm<-lm(total_PLFA_US ~ meanCO2, data=microbial2)
summary(lm) # R2 = 0.4593, p-value: 0.0001646
plot(microbial2$total_PLFA_US, residuals(lm))
abline(h = 0, col = "red")

# Do SIR results correlate better with only Bacterial microbial?
ggplot(microbial, aes(x=tot_Bacteria, y=meanCO2))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) + theme_bw()
lm<-lm(tot_Bacteria ~ meanCO2, data=microbial)
summary(lm) # R2 = 0.4692
## only marginally

# What about fungal microbial?
ggplot(microbial, aes(x=tot_Fungi, y=meanCO2))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) + theme_bw()
lm<-lm(tot_Fungi ~ meanCO2, data=microbial)
summary(lm) # R2 = 0.36
## Worse fit but still not that notable

# Or with F/B ratios?
ggplot(microbial, aes(x=FB_ratio, y=meanCO2))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) + theme_bw()
lm<-lm(FB_ratio ~ meanCO2, data=microbial)
summary(lm) # R2 = 0.02307
## negative relationship (weak though)

# Or with GP/GN ratios?
ggplot(microbial, aes(x=GP_GN, y=meanCO2))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) + theme_bw()
lm<-lm(GP_GN ~ meanCO2, data=microbial)
summary(lm) # R2 = 0.009151
## positive relationship (weak though)


# ---------------------------- #
#         MODELLING            #
# ---------------------------- #

###### SIR ######

# Produce appropriate dataset:
data_SIR <- clean_dataset(
  datain = microbial,
  formula_string = "meanCO2 ~ Group + goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + dist_clear1954_sc + dist_clear_sc + clay_silt_sc + clay_percent_sc + BA_SW_sc + total_BA_sc + TW_sc + Wpres"
)

# Using dredge

# 1. Define global model
## Don't include total_PLFA - this is an obvious covariate
m1_global = glmmTMB(meanCO2 ~ Group + goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc +
                      ph_h2o_sc + perSW_sc + dist_clear1954_sc +
                      dist_clear_sc + clay_silt_sc + clay_percent_sc + BA_SW_sc +
                      total_BA_sc + TW_sc + Wpres + (1|Block),
                    data = data_SIR,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m1 <- dredge(m1_global, rank = "AICc")

# 3. View top models
head(results_m1)

# 4. Looking at models with delta AIC <= 2 (best options)
best_models_m1 <- results_m1 %>%
  filter(delta<= 2)
View(best_models_m1)

# When I change clay_silt to clay_percent, there are only two top models:
# clay_percent
# clay_percent + dist_clear

# DREDGE top models:
m1 = glmmTMB(meanCO2 ~ scale(clay_silt) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m1) # AIC: 172.4
confint(m1) # Passes over zero

m1 = glmmTMB(meanCO2 ~ scale(clay_percent) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m1) # AIC: 166.1
r.squaredGLMM(m1) # R2m=0.3139896, R2c=0.3139896 (Same for both)
confint(m1) # Does not pass over zero, Validation: dist_clear and dist_fire have one red
### Tested many different things to resolve this but everything just makes it worse.














### What correlations exist?

microbial %>%
  dplyr::select(meanCO2, total_PLFA_US, clay_percent, dist_clear, dist_clear1954, dist_fire, elevation, ph_h2o, perSW, clay_silt, OM_C_m2, SC_g_m2)%>%
  ggpairs()
# meanCO2 correlates with: SC_g_m2
# total_PLFA correlates with: SC_g_m2
# both positive relationships
# total_PLFA only weakly correlates with clay_percent

microbial %>%
  select(FB_ratio, GP_GN, clay_percent, dist_clear, dist_clear1954, dist_fire, elevation, ph_h2o, perSW, clay_silt, OM_C_m2, SC_g_m2)%>%
  ggpairs()



### Checking total bacteria and total fungi with group, block, and location
ggplot(microbial, aes(x=Group, y=tot_Fungi))+
  geom_boxplot(outlier.shape = NA) + geom_jitter()
ggplot(microbial, aes(x=Block, y=tot_Fungi))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() # trend here
ggplot(microbial, aes(x=location, y=tot_Fungi))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() # higher in N plots block 1

ggplot(microbial, aes(x=Group, y=tot_Bacteria))+
  geom_boxplot(outlier.shape = NA) + geom_jitter()
ggplot(microbial, aes(x=Block, y=tot_Bacteria))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() # trend here
ggplot(microbial, aes(x=location, y=tot_Bacteria))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() # higher in N plots block 1

# Both follow the same trend as with total microbial

### Checking total bacteria and total fungi with stand type
ggplot(microbial, aes(x=StandType, y=tot_Bacteria))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() #+ facet_wrap(~Block)
ggplot(microbial, aes(x=StandType, y=tot_Fungi))+
  geom_boxplot(outlier.shape = NA) + geom_jitter() #+ facet_wrap(~Block)


# What about each biomarker?

microbial%>%
  select(Actinomycetes, `Gram Negative`, `Gram Positive`, Fungi, `AM Fungi`, Anaerobe, Eukaryote, dist_clear, dist_clear1954, dist_fire, elevation, ph_h2o, perSW, clay_silt, OM_C_m2, SC_g_m2)%>%
  ggpairs()

# Actinomycete correlates with: SC_g_m2
# Fungi correlates with: nothing, but nearing 0.400 with SC_g_m2
# AM Fungi correlates with: SC_g_m2
# Eukaryote correlates with: SC_g_m2 and elevation
# Anaerobe correlates with: SC_g_m2
# Gram positive correlates with: SC_g_m2
# Gram negative correlates with: SC_g_m2

# So, higher microbial of all groups in mineral soil with higher organic carbon values.

# all of them are close to the cutoff for elevation (positive relationship)

biomass_dredge%>%
  select(Actinomycetes, `Gram Negative`, `Gram Positive`, Fungi, `AM Fungi`, Anaerobe, Eukaryote, ph_h2o, SC_g_m2)%>%
  ggpairs()

# Actinomycete correlates with: SC_g_m2
# Fungi correlates with: nothing, but nearing 0.400 with SC_g_m2
# AM Fungi correlates with: SC_g_m2
# Eukaryote correlates with: SC_g_m2 and elevation
# Anaerobe correlates with: SC_g_m2
# Gram positive correlates with: SC_g_m2
# Gram negative correlates with: SC_g_m2


### INFO FOR FIGURES ###

colours<- c("red3", "forestgreen", "cornflowerblue")
colour_palette <- c("Clear-Clear" = "firebrick", "Forested-Clear" = "darkorange2", "Clear-Forested" = "gold", "Forested-Forested" = "green4")
stand_col<- c("HW" = "forestgreen", "MW" = "cornflowerblue", "SW" = "goldenrod1", "NF" = "cornsilk4")

total_PLFA$StandType <- factor(total_PLFA$StandType,
                               levels = c('NF','SW', 'MW', 'HW'),ordered = TRUE)

PLFA_biomarkers<-read_csv("data/raw/PLFA_plots_biomarkers.csv")

PLFA_biomarkers<- PLFA_biomarkers%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))

PLFA_biomarkers$group_lab <- factor(PLFA_biomarkers$group_lab,
                                    levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)

microbial<- microbial%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))

microbial$group_lab <- factor(microbial$group_lab,
                            levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)


#### #### #### ####
#### Modelling ####
#### #### #### ####

#####################
# 1) SIR meanCO2    #
#####################

# Reminder of correlation:
ggplot(microbial, aes(x=dist_fire, y=dist_clear))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE) +
  theme_bw()
lm<-lm(dist_fire ~ dist_clear, data=microbial)
summary(lm) # R2 = 0.2463, p-value: 0.006793
# dist_fire correlates with dist_clear (0.55)

# Check distribution:
microbial%>%
  ggplot(aes(x=meanCO2))+
  geom_histogram(binwidth = 3) # right skew - going to use gamma distribution


# null model
m1 = glmmTMB(meanCO2 ~ 1, data = microbial, family = Gamma(link = "log"))
summary(m1) # AIC: 171.1

# null model with random effect of Day
m1 = glmmTMB(meanCO2 ~ 1 + (1|Day),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 146.7

# null model with random effect of Block
m1 = glmmTMB(meanCO2 ~ 1 + (1|Block),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 173.1

# Okay, so Day as a random effect improves AIC quite a bit
# I'm hesitant to include it, though, because I don't have a good explanation for why

# I'm going to model without Day as a random effect first

# Adding in all variables and removing stepwise
m1 = glmmTMB(meanCO2 ~ scale(dist_clear1954) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 179.3, dist_fire and dist_clear are already near sig.


# Adding in all variables and removing stepwise
m1 = glmmTMB(meanCO2 ~ scale(dist_clear1954) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 179.3, dist_fire and dist_clear are already near sig.

# removing dist_clear1954
m1 = glmmTMB(meanCO2 ~ scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 177.3

# removing BD
m1 = glmmTMB(meanCO2 ~ scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 175.8

# removing TW and elevation
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 174.1, Validation: Pretty good, elevation has one red line

# removing dist_fire because it correlates with dist_clear
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC: 172.8, Validation: slightly worse but not horrible

# adding in dispformula
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt) + scale(dist_clear) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~dist_clear1954 + BD_g_cm3 + clay_silt)
summary(m1) # AIC: 170.2, NaN produced, Validation: passed everything

# Reduce down to only significant variables
# removing perSW
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt) + scale(dist_clear),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~dist_clear1954 + BD_g_cm3 + clay_silt)
summary(m1) # AIC: 170.1, NaN warning, Validation: dist_clear had one red

# replacing dist_clear1954 with dist_clear in dispformula
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt) + scale(dist_clear),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~dist_clear + BD_g_cm3 + clay_silt)
summary(m1) # AIC: 170.0, NaN warning, Validation: all good
# dist_clear is no longer significant in formula

# removing dist_clear from main formula
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~dist_clear + BD_g_cm3 + clay_silt)
summary(m1) # AIC: 170.1, NaN warning, Validation: all good
# both variables are significant

# Removing dist_clear from dispformula
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~BD_g_cm3 + clay_silt)
summary(m1) # AIC: 169.0, no NaN warning, Validation: good except dist_clear has 2 red
confint(m1) # clay_silt in dispformula passes zero

# Removing clay_silt from dispformula
m1 = glmmTMB(meanCO2 ~ scale(ph_h2o) + scale(clay_silt),
             data = microbial,
             family = Gamma(link = "log"),
             dispformula = ~BD_g_cm3)
summary(m1) # AIC: 168, no NaN warning, Validation: good except dist_clear and dist_clear1954 have 1 red
confint(m1) # Nothing passes zero

# Adding dist_clear1954 from dispformula
# Made things worse


### BINARY VARIABLES ###

# Adding in all variables and removing stepwise
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing BD and elevation
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(ph_h2o) + scale(clay_percent)+ scale(clay_silt) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  clay_silt
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(ph_h2o) + scale(clay_percent) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  pH
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(clay_percent) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  dist_fire
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(clay_percent) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  forested
m1 = glmmTMB(meanCO2 ~  forested1954 + scale(TW) + scale(clay_percent) + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  perSW
m1 = glmmTMB(meanCO2 ~  forested1954 + scale(TW) + scale(clay_percent),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# Removing  TW and forested1954
m1 = glmmTMB(meanCO2 ~  scale(clay_percent),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) #

# what if I don't include clay_percent?
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) +scale(clay_silt) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing BD and elevation
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(ph_h2o) +scale(clay_silt) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing clay_silt
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(ph_h2o) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing pH
m1 = glmmTMB(meanCO2 ~ forested + forested1954 + scale(TW) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing forested1954
m1 = glmmTMB(meanCO2 ~ forested +  scale(TW) + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing TW
m1 = glmmTMB(meanCO2 ~ forested + scale(dist_fire)+ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing dist_fire
m1 = glmmTMB(meanCO2 ~ forested + scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:

# removing forested
m1 = glmmTMB(meanCO2 ~ scale(perSW),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC:


# Going to see what dredge thinks...

# 1. Define global model (adding back in some other variables)
## Don't include total_PLFA - this is an obvious covariate
m1_global = glmmTMB(meanCO2 ~ (1|Block) + scale(dist_clear1954) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(dist_clear) + scale(perSW),
                    data = microbial,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m1 <- dredge(m1_global, rank = "AICc")

# 3. View top models
head(results_m1)

# 4. Looking at models with delta AIC <= 2 (best options)
best_models_m1 <- results_m1 %>%
  filter(delta<= 2)
View(best_models_m1)

# When I change clay_silt to clay_percent, there are only two top models:
# clay_percent
# clay_percent + dist_clear

# DREDGE top models:
m1 = glmmTMB(meanCO2 ~ scale(clay_silt) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m1) # AIC: 172.4
confint(m1) # Passes over zero

m1 = glmmTMB(meanCO2 ~ scale(clay_percent) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m1) # AIC: 166.1
r.squaredGLMM(m1) # R2m=0.3139896, R2c=0.3139896 (Same for both)
confint(m1) # Does not pass over zero, Validation: dist_clear and dist_fire have one red
### Tested many different things to resolve this but everything just makes it worse.

## VALIDATION TEXT BLOCK ##

# FINAL MODEL #
m1 = glmmTMB(meanCO2 ~ scale(clay_percent) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC = 166.1, Validation: passes everything except 1 red for dist_clear and dist_fire
confint(m1) # Good!
r.squaredGLMM(m1) # R2 = 0.3139896 (same for marginal and conditional)

simres1 <- simulateResiduals(m1, n = 2000)

testResiduals(simres1) # Good
testQuantiles(simres1) # Good

testCategorical(simres1, catPred = microbial$forested1954)
testCategorical(simres1, catPred = microbial$forested)
testCategorical(simres1, catPred = microbial$Block)
testCategorical(simres1, catPred = microbial$ASPECT)
testQuantiles(simres1, predictor = microbial$TW)
testQuantiles(simres1, predictor = microbial$dist_clear1954)
testQuantiles(simres1, predictor = microbial$dist_clear) # one red
testQuantiles(simres1, predictor = microbial$BD_g_cm3)
testQuantiles(simres1, predictor = microbial$elevation) # one red
testQuantiles(simres1, predictor = microbial$dist_fire) # one red
testQuantiles(simres1, predictor = microbial$clay_silt)

testResiduals(simres1) # Good
testQuantiles(simres1) # All red

testCategorical(simres1, catPred = microbial2$forested1954)
testCategorical(simres1, catPred = microbial2$forested)
testCategorical(simres1, catPred = microbial2$Block)
testCategorical(simres1, catPred = microbial2$ASPECT)
testQuantiles(simres1, predictor = microbial2$TW) # one red
testQuantiles(simres1, predictor = microbial2$dist_clear1954) # one red
testQuantiles(simres1, predictor = microbial2$dist_clear)
testQuantiles(simres1, predictor = microbial2$BD_g_cm3) # one red
testQuantiles(simres1, predictor = microbial2$elevation)
testQuantiles(simres1, predictor = microbial2$dist_fire)
testQuantiles(simres1, predictor = microbial2$clay_silt)

### FIGURE ###

m1 = glmmTMB(meanCO2 ~  scale(clay_percent),
             data = microbial,
             family = Gamma(link = "log"))

colours <- c("Actual"="deepskyblue2", "Predicted"="brown1")
colours2 <- c("Actual"="black", "Predicted"="orange")
colour_palette <- c("Clear-Clear" = "firebrick", "Forested-Clear" = "darkorange2", "Clear-Forested" = "gold", "Forested-Forested" = "green4")

predictions <- predict(m1, microbial, type = "response")

m1_clay<-ggplot(data=microbial, aes(x=clay_percent))+
  geom_point(aes(y=meanCO2, color="Actual"), size = 3)+
  geom_smooth(aes(y=predictions, color="Predicted"), method="glm")+
  theme_bw(base_size = 20)+
  labs(x="Clay content (%)", y=expression("Respiration"~(mu*g~CO[2]*C~hr^-1~g^-1~soil)), color="Legend")+
  scale_color_manual(values=colours2)+
  theme(plot.subtitle =element_text(hjust = 0.5, size = 11),plot.title = element_text(hjust = 0.5, size = 11),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 16),
        legend.margin = margin(l = 0, unit = "pt"))
m1_clay
ggsave("plots/resp_clay.png", width = 7, height = 5, units = "in", dpi = 600, bg = "white")

lm<-lm(data=plotdata_all, meanCO2~clay_percent)
summary(lm) # y = -1.6494x + 4613.84; p=0.020; R2 = 0.179




#####################
# 2) Total PLFAs    #
#####################

# How does this compare with block, group, and location?
ggplot(microbial2, aes(x=Group, y=total_PLFA_US)) + geom_boxplot() + facet_wrap(~location) # Generally a lot higher in N plots (Block 1)
# forested groups were comparable
ggplot(microbial2, aes(x=Group, y=total_PLFA_US)) + geom_boxplot() + facet_wrap(~Block) # Block 2 just has a lot of variation going on


# NULL model

m2 = glmmTMB(total_PLFA_US ~ 1,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 384.4

# null model with random effect of Block
m2 = glmmTMB(total_PLFA_US ~ 1 + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 379.9
# Block as a random effect doesn't really change AIC very much

# Adding in all variables and removing stepwise
m2 = glmmTMB(total_PLFA_US ~ OM_C + SC_g_cm2_20cm + ASPECT + DRAIN + elevation + ph_h2o + clay_percent + clay_silt + dist_fire + dist_clear + dist_clear1954 + perSW + TW,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 362.4

# Removing dist_clear and dist_fire
m2 = glmmTMB(total_PLFA_US ~ OM_C + SC_g_cm2_20cm + ASPECT + DRAIN + elevation + ph_h2o + clay_percent + clay_silt + dist_clear1954 + perSW + TW,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 359.2

# Removing dist_clear1954
m2 = glmmTMB(total_PLFA_US ~ OM_C + SC_g_cm2_20cm + ASPECT + DRAIN + elevation + ph_h2o + clay_percent + clay_silt + perSW + TW,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 357.8

# Removing perSW
m2 = glmmTMB(total_PLFA_US ~ OM_C + SC_g_cm2_20cm + ASPECT + DRAIN + elevation + ph_h2o + clay_percent + clay_silt + TW,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 356.4

# Since OM_C and SC are correlated, I'm going to remove the least significant one - OM_C
# I'm also going to remove clay_silt and keep clay_percent
m2 = glmmTMB(total_PLFA_US ~ SC_g_cm2_20cm + ASPECT + DRAIN + elevation + ph_h2o + clay_percent + TW,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 365.4

# Removing TW
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_cm2_20cm) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 363.4; Global is good but several have one red line
# clay_percent is not significant

# Removing clay_percent
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_cm2_20cm) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m2) # AIC: 363.9; Validations got wonkier




### Playing with dispersion formula:
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_cm2_20cm) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent),
             data = microbial2,
             family = Gamma(link = "log"),
             dispformula = ~ BD_g_cm3 + TW)
summary(m2) # AIC: 358.8; having both BD and TW in dispformula fixed most validation issues
# SD for clay_percent is larger than the estimate
confint(m2) # clay_percent is passing zero

# Removing clay_percent
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_cm2_20cm) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             dispformula = ~ scale(BD_g_cm3))
summary(m2) # AIC: 356.5; SD good, p values good; removing clay_percent made some validation worse
confint(m2) # TW in dispersion formula is not significant and passes zero
# Removed TW from dispformula which benefitted validation
# Passes everything except clay_silt has 1 red

# Trying clay_silt again
m2 = glmmTMB(total_PLFA_US ~ scale(clay_silt) + scale(SC_g_cm2_20cm) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             dispformula = ~ BD_g_cm3)
summary(m2) # AIC: 348.0; made validation much worse
confint(m2) # good



### USING DREDGE

# 1. Define global model (adding back in some other variables)
# filter out plot 2000
biomass_dredge<-microbial2%>%filter(DRAIN!=2)

m2_global = glmmTMB(total_PLFA_US ~ (1|Block) + scale(perSW) + scale(dist_clear1954) + scale(dist_clear) + scale(clay_silt) + scale(SC_g_m2) + ASPECT + scale(elevation) + scale(ph_h2o),
                    data = biomass_dredge,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# With block as fixed effect:
m2_global = glmmTMB(total_PLFA_US ~ Block + scale(perSW) + scale(dist_clear1954) + scale(dist_clear) + scale(clay_silt) + scale(SC_g_m2) + ASPECT + scale(elevation) + scale(ph_h2o),
                    data = biomass_dredge,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# With categorical instead
m2_global = glmmTMB(total_PLFA_US ~ (1|Block) + scale(perSW) + forested1954 + forested + scale(clay_silt) + scale(clay_percent) + scale(SC_g_m2) + ASPECT +  scale(elevation) + scale(ph_h2o),
                    data = biomass_dredge,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m2 <- dredge(m2_global, rank = "AICc")

# 3. Looking at models with delta AIC <= 2 (best options)
best_models_m2 <- results_m2 %>%
  filter(delta<= 2)
View(best_models_m2)

# All models include SC

# Top model:
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_m2) + DRAIN + scale(elevation) + scale(ph_h2o) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2) # AIC: 364.7
r.squaredGLMM(m2) # R2m=0.5676134 R2c=0.7595902


### Previous best model:
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail",
             dispformula = ~ BD_g_cm3)
summary(m2) # AIC: 345.5; dist_clear1954 made dispformula worse
# global is good and the only slight issues are with dist_clear1954 and clay_silt (but clay_percent is fine)
confint(m2) # Good
r2(m2) # R2=0.72
confint(m2)

# Testing with Block instead of block variables:
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_m2) + Block + scale(elevation),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2) # AIC: 365.0 - slightly worse overall but pretty much the same
confint(m2) # removed pH from this version
r.squaredGLMM(m2) # 0.70 (slightly worse but pretty much the same)

### Current best model:
microbial2 = microbial2%>%
  mutate(SC_kg_m2=SC_g_m2/1000)

m2 = glmmTMB(total_PLFA_US ~ scale(SC_kg_m2) + DRAIN + scale(elevation) + scale(ph_h2o) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2) # AIC: 364.7; all p<0.05; validation isn't as good as I would like but its fine
r.squaredGLMM(m2) # R2m=0.5676134 R2c=0.7595902
check_collinearity(m2) # good
confint(m2)

# Calculate the exact change in Y per 1-unit increase in each variable in model
slopes(m2, type="response", newdata = datagrid(), re.form = NA)

# Plot 2000 has a different drainage class (2) and also very high microbial values. What if I remove it?
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_m2) + DRAIN + scale(elevation) + scale(ph_h2o) + (1|Block),
             data = microbial2%>%filter(PlotID!=2000),
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2) # AIC: 347.6; DRAIN no longer significant
r.squaredGLMM(m2) # R2m=0.5203594 R2c=0.7272356

# removing DRAIN
m2 = glmmTMB(total_PLFA_US ~ scale(SC_g_m2) + scale(elevation) + scale(ph_h2o) + (1|Block),
             data = microbial2%>%filter(PlotID!=2000),
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2) # AIC: 345.6; global is good now
r.squaredGLMM(m2) # R2m=0.5208395 R2c=0.7265812
confint(m2)


simres2 <- simulateResiduals(m2, n = 2000)

testResiduals(simres2) # good
testQuantiles(simres2) # one red

testCategorical(simres2, catPred = microbial2$forested1954)
testCategorical(simres2, catPred = microbial2$forested)
testCategorical(simres2, catPred = microbial2$Block) # two red
testCategorical(simres2, catPred = microbial2$ASPECT) # one red
testCategorical(simres2, catPred = microbial2$DRAIN)
testQuantiles(simres2, predictor = microbial2$TW)
testQuantiles(simres2, predictor = microbial2$dist_clear1954)
testQuantiles(simres2, predictor = microbial2$dist_clear)
testQuantiles(simres2, predictor = microbial2$BD_g_cm3)
testQuantiles(simres2, predictor = microbial2$elevation) # one red
testQuantiles(simres2, predictor = microbial2$dist_fire)
testQuantiles(simres2, predictor = microbial2$clay_silt) # one red
testQuantiles(simres2, predictor = microbial2$clay_percent)


# Checking block as a fixed effect:

m2 = glmmTMB(total_PLFA_US ~ Block + scale(perSW) + scale(dist_clear1954) + scale(dist_clear) + scale(clay_silt) + scale(clay_percent) + scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)

# removing dist_clear and clay_percent
m2 = glmmTMB(total_PLFA_US ~ Block + scale(perSW) + scale(dist_clear1954) + scale(clay_silt) + scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)

# removing clay_silt and aspect (since it is totally related to block)
m2 = glmmTMB(total_PLFA_US ~ Block + scale(perSW) + DRAIN + scale(dist_clear1954) + scale(SC_g_m2) +  scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)
emmeans(m2, pairwise~Block)

# removing perSW (correlated with pH)
m2 = glmmTMB(total_PLFA_US ~ Block + DRAIN + scale(dist_clear1954) + scale(SC_g_m2) +  scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)

# removing dist_clear1954
# Drainage class is really causing some issues so I'm going to remove outlier for now
m2 = glmmTMB(total_PLFA_US ~ Block + DRAIN + scale(SC_g_m2) +  scale(elevation) + scale(ph_h2o),
             data = microbial2%>%filter(DRAIN!=2),
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)
r.squaredGLMM(m2)

ggplot(microbial2, aes(x=DRAIN, y=total_PLFA_US)) + geom_boxplot()
ggplot(microbial2%>%filter(DRAIN!=2), aes(x=Group, y=total_PLFA_US)) + geom_boxplot()
ggplot(microbial2, aes(x=Group, y=total_PLFA_US)) + geom_boxplot()
ggplot(microbial2%>%filter(DRAIN!=2), aes(x=ph_h2o, y=total_PLFA_US)) + geom_point()
ggplot(microbial2, aes(x=ph_h2o, y=total_PLFA_US)) + geom_point()

# removing drainage
m2 = glmmTMB(total_PLFA_US ~ Block + scale(SC_g_m2) +  scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)
r.squaredGLMM(m2)
confint(m2)
emmeans(m2, pairwise~Block)

microbial2%>%filter(DRAIN!=2) %>% dplyr::select(SC_g_m2, elevation, ph_h2o, Block) %>% GGally::ggpairs()
# good, these arent correlated


# PLOTTING #

colours <- c("Actual"="deepskyblue2", "Predicted"="brown1")
colour_palette <- c("NF-NF" = "firebrick", "Forested-NF" = "darkorange2", "NF-Forested" = "gold", "Forested-Forested" = "green4")
block_col <- c("red3", "forestgreen", "cornflowerblue")

# creating column for group labels for ease of graphing
microbial2<- microbial2%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))
microbial2$group_lab <- factor(microbial2$group_lab,
                            levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)


microbial2$Block=as.factor(microbial2$Block)
microbial2$ASPECT=as.factor(microbial2$ASPECT)
microbial2$DRAIN=as.factor(microbial2$DRAIN)

# Get predictions on the original scale (ensures positive values)
predictions2 <- predict(m2, microbial2, type = "response")

# Predicted vs Actual values:
m2_predvsreal<-plot(x=predictions2, y= microbial2$total_PLFA,
                    xlab='Predicted Values',
                    ylab='Actual Values',
                    main='Predicted vs. Actual Values')
abline(a=0, b=1, col="red")

microbial2%>%ggplot(aes(x=group_lab, y=total_PLFA))+
  geom_boxplot(outliers = FALSE)+
  theme_bw() +
  labs(x="Group", y=expression("Total PLFAs"~(nmol~g^-1~soil)))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=2)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  coord_cartesian(ylim = c(0, 2500))
ggsave("Plots/Objective 2/Microbes/m2_group.png", width = 6, height = 4, units = "in", dpi = 600, bg = "white")

m2_aov<-aov(total_PLFA~Group, microbial2)
summary(m2_aov) # not significant
TukeyHSD(m2_aov)



######################
### 3. F/B ratios
######################

# How does this compare with block, group, and location?
ggplot(microbial2, aes(x=Group, y=FB_ratio)) + geom_boxplot() + facet_wrap(~location)
# forested groups were comparable
# most of the variation seen is with the E plots (2 and 3 combines in east)
ggplot(microbial2, aes(x=Group, y=FB_ratio)) + geom_boxplot() + facet_wrap(~Block)
# And more generally, Block 2 and 3 had more variation than block 1


# NULL model

m3 = glmmTMB(FB_ratio ~ 1,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC:  -90.2

# null model with random effect of Block
m3 = glmmTMB(FB_ratio ~ 1 + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -88.2
# Block as a random effect doesn't really change AIC very much


# Adding in all variables and removing stepwise
m3 = glmmTMB(FB_ratio ~ scale(OM_C_m2) + scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(dist_clear1954) + scale(perSW) + scale(TW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -80.8; Mineral horizon carbon already significant

# Removing dist_clear1954, TW, OM_C
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -86.7

# Removing DRAIN, ASPECT, elevation, clay_percent
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(ph_h2o) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -96.1

# Removing pH and clay_silt
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -99.3

# Removing dist_clear
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(dist_fire) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -101.0

# Removing dist_fire
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -102.0; all variables now significant; passes global and most other
r2(m3) # R2=0.486

m3 = glmmTMB(FB_ratio ~ scale(SC_g_m2),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC:  -96.3 -- passes all validation
r2(m3) # R2=0.290

### DREDGE
# 1. Define global model (adding back in some other variables)
m3_global = glmmTMB(FB_ratio ~ scale(SC_g_m2) + scale(dist_clear) + scale(ph_h2o) + scale(elevation) + scale(clay_silt) + scale(clay_percent) + scale(dist_clear1954) + scale(perSW),
                    data = microbial2,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m3 <- dredge(m3_global, rank = "AICc")

# 3. View top models
head(results_m3)

# 4. Looking at models with delta AIC <= 2 (best options)
best_models_m3 <- results_m3 %>%
  filter(delta<= 2)
View(best_models_m3)
# best (only) model has SC and perSW

### BEST MODEL
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(perSW) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC:  -102.0 -- fails some tests
r.squaredGLMM(m3) # R2 = 0.478
confint(m3)
avg_slopes(m3, re.form = NA)

m3_test<-glm(FB_ratio ~  group_lab,
                       data = microbial2,
                       family = Gamma(link = "log"))
emmeans(m3_test, pairwise~group_lab)

### SECOND BEST MODEL
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC:  -96.3
r.squaredGLMM(m3) # R2 = 0.29
confint(m3)

microbial2%>%ggplot(aes(x=perSW, y=SC_g_m2)) + geom_point() + geom_smooth(method="glm")
# not a strong correlation

# playing with dispformula:
m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"),
             dispformula = ~scale(BD_g_cm3)+scale(dist_clear))
summary(m3) # Nothing that I change makes the validation tests improve or AIC reduce

m3 = glmmTMB(FB_ratio ~  scale(SC_g_m2) + scale(perSW) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # Nothing that I change makes the validation tests improve or AIC reduce
# Honestly the validation results are fine, I'm going to leave out the dispersion formula
r.squaredGLMM(m3) # R2 = 0.4782482; without perSW the R2 = 0.2757166
confint(m3)

simres3 <- simulateResiduals(m3, n = 2000)

testResiduals(simres3)
testQuantiles(simres3) # good

testCategorical(simres3, catPred = microbial2$forested1954)
testCategorical(simres3, catPred = microbial2$forested)
testCategorical(simres3, catPred = microbial2$Block)
testCategorical(simres3, catPred = microbial2$ASPECT)
testCategorical(simres3, catPred = microbial2$DRAIN)
testQuantiles(simres3, predictor = microbial2$TW) # one red
testQuantiles(simres3, predictor = microbial2$dist_clear1954) # one red
testQuantiles(simres3, predictor = microbial2$SC_g_m2)
testQuantiles(simres3, predictor = microbial2$dist_clear)
testQuantiles(simres3, predictor = microbial2$BD_g_cm3) # one red
testQuantiles(simres3, predictor = microbial2$elevation)
testQuantiles(simres3, predictor = microbial2$dist_fire)
testQuantiles(simres3, predictor = microbial2$clay_silt)
testQuantiles(simres3, predictor = microbial2$clay_percent) # one red

# Checking effect of group and binomial land use variables:
m3 = glmmTMB(FB_ratio ~ scale(OM_C_m2) + scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) + forested + forested1954 + scale(perSW) + scale(TW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -80.8; Mineral horizon carbon already significant

# removing elevation, pH, clay_percent, dist_fire, and OMC
m3 = glmmTMB(FB_ratio ~ scale(SC_g_m2) + ASPECT + DRAIN + scale(clay_silt) + forested + forested1954 + scale(perSW) + scale(TW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -80.8; Mineral horizon carbon already significant

# removing TW, aspect, drainage
m3 = glmmTMB(FB_ratio ~ scale(SC_g_m2) + scale(clay_silt) + forested + forested1954 + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC: -80.8; Mineral horizon carbon already significant

# SAME CONCLUSION

# using Group now
m3 = glmmTMB(FB_ratio ~ Group + scale(OM_C_m2) + scale(SC_g_m2) + ASPECT + DRAIN + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) + scale(perSW) + scale(TW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3)

# Removing elevation, pH, clay_percent, dist_fire, and OMC
m3 = glmmTMB(FB_ratio ~ Group  + scale(SC_g_m2) + ASPECT + DRAIN +  scale(clay_silt) + scale(perSW) + scale(TW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3)

# Removing clay_silt, TW, aspect, drainage
m3 = glmmTMB(FB_ratio ~ Group  + scale(SC_g_m2) + scale(perSW) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC =  -96.1
r.squaredGLMM(m3)
emmeans(m3, pairwise~Group) # No significance with group

m3 = glmmTMB(FB_ratio ~ Group,
             data = microbial2,
             family = Gamma(link = "log"))
summary(m3) # AIC = -92.8
emmeans(m3, pairwise~Group) # So without the other predictors there is significant difference between 00 and 01

# Plotting #
colours <- c("Actual"="black", "Predicted"="orange")
colour_palette <- c("Clear-Clear" = "firebrick", "Forested-Clear" = "darkorange2", "Clear-Forested" = "gold", "Forested-Forested" = "green4")
block_col <- c("red3", "forestgreen", "cornflowerblue")

# creating column for group labels for ease of graphing
microbial2<- microbial2%>%
  mutate(group_lab= ifelse(Group=="00", "Clear-Clear",
                           ifelse(Group=="10", "Forested-Clear",
                                  ifelse(Group=="01", "Clear-Forested", "Forested-Forested"))))

microbial2$group_lab <- factor(microbial2$group_lab,
                             levels = c('Clear-Clear','Forested-Clear', 'Clear-Forested', 'Forested-Forested'),ordered = TRUE)

microbial2<- microbial2%>%
  mutate(block_lab= ifelse(Block=="1", "Block 1",
                           ifelse(Block=="2", "Block 2", "Block 3")))


microbial2$Block=as.factor(microbial2$Block)
microbial2$block_lab=as.factor(microbial2$block_lab)
microbial2$ASPECT=as.factor(microbial2$ASPECT)
microbial2$DRAIN=as.factor(microbial2$DRAIN)

# Get predictions on the original scale (ensures positive values)
predictions3 <- predict(m3, microbial2, type = "response")
predictions3_forested <- predict(m3, microbial2%>%filter(StandType!="NF"), type = "response")

# Predicted vs Actual values:
m3_predvsreal<-plot(x=predictions3, y= microbial2$FB_ratio,
                    xlab='Predicted Values',
                    ylab='Actual Values',
                    main='Predicted vs. Actual Values')
abline(a=0, b=1, col="red")

# microbial2%>%ggplot(aes(x=group_lab, y=FB_ratio))+
#   geom_boxplot(outliers = FALSE)+
#   theme_bw() +
#   labs(x="Group", y="F:B ratio")+
#   geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=2)+
#   scale_fill_manual(values=colour_palette)+
#   theme(legend.position="none") +
#   coord_cartesian(ylim = c(0, 0.5))
# ggsave("Plots/Objective 2/Microbes/m3_group.png", width = 6, height = 4, units = "in", dpi = 600, bg = "white")

# GROUP
m3_group<-microbial2%>%ggplot(aes(x=group_lab, y=FB_ratio))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y="F:B Ratio")+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") #+
#coord_cartesian(ylim = c(0, 0.5))
m3_group
ggsave("plots/FB_group.png", width = 8.5, height = 6, units = "in", dpi = 600, bg = "white")

# GROUP faceted by block
FB_group<-microbial2%>%ggplot(aes(x=group_lab, y=FB_ratio))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y="F:B Ratio", title="A")+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none", axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~block_lab)
#coord_cartesian(ylim = c(0, 0.5))
ggsave("Plots/Objective 2/Microbes/m3_groupBLOCK.png", width = 12, height = 6, units = "in", dpi = 600, bg = "white")

# BLOCK faceted by group
microbial2%>%ggplot(aes(x=Block, y=FB_ratio))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Block", y="F:B Ratio")+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  facet_wrap(~group_lab)
#coord_cartesian(ylim = c(0, 0.5))
ggsave("Plots/Objective 2/Microbes/m3_BLOCKgroup.png", width = 12, height = 6, units = "in", dpi = 600, bg = "white")



################
# GP/GN ratio
################



# Check distribution:
microbial2%>%
  ggplot(aes(x=GP_GN))+
  geom_histogram(binwidth = 0.07) # slight right skew - going to use gamma distribution



# null model
m4 = glmmTMB(GP_GN ~ 1, data = microbial2, family = Gamma(link = "log"))
summary(m4) # AIC: -41.1

# null model with random effect of Block
m4 = glmmTMB(GP_GN ~ 1 + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -39.1


# Adding in all variables and removing stepwise
m4 = glmmTMB(GP_GN ~ ASPECT + DRAIN + scale(SC_g_m2) + scale(OM_C_m2) + scale(dist_clear1954) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -85.4, lots of things are already significant here

# removing clay_silt, clay_percent, ASPECT
m4 = glmmTMB(GP_GN ~ DRAIN + scale(SC_g_m2) + scale(OM_C_m2) + scale(dist_clear1954) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(dist_fire) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -89.0, SE good for all, everything significant
r2(m4) # R2 = 0.950
# very overfitted
confint(m4) # nothing passes zero

# removing things that I know are correlated:

# First: dist_fire
m4 = glmmTMB(GP_GN ~ DRAIN + scale(SC_g_m2) + scale(dist_clear1954) + scale(OM_C) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -53.8, SE bad for SC and TW
r2(m4) # R2 = 0.744

# Next: dist_clear1954, TW, SC
m4 = glmmTMB(GP_GN ~ DRAIN + scale(OM_C) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -57.5
r2(m4) # R2 = 0.744

# Next: OM_C (not very relevent)
m4 = glmmTMB(GP_GN ~ DRAIN + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o) + scale(dist_clear) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -48.1
r2(m4) # R2 = 0.584

# Next: dist_clear
m4 = glmmTMB(GP_GN ~ DRAIN + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o) + scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -48.1
r2(m4) # R2 = 0.547

# Next: perSW
m4 = glmmTMB(GP_GN ~ DRAIN + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -46.7
r2(m4) # R2 = 0.479

# Next: pH
m4 = glmmTMB(GP_GN ~ DRAIN + scale(BD_g_cm3) + scale(elevation),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -47.0
r2(m4) # R2 = 0.440

# Next: DRAIN
m4 = glmmTMB(GP_GN ~ scale(BD_g_cm3) + scale(elevation),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -47.0
r2(m4) # R2 = 0.357
# Terrible global quantile validation, but everything else looks great

### DREDGE
# 1. Define global model (adding back in some other variables)
m4_global = glmmTMB(GP_GN ~ scale(SC_g_m2) + DRAIN + scale(clay_percent) + scale(BD_g_cm3) + scale(OM_C) + scale(elevation) + scale(clay_silt) + scale(dist_clear) + scale(ph_h2o) + scale(dist_clear1954) + scale(perSW),
                    data = microbial2,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m4 <- dredge(m4_global, rank = "AICc")

# 3. View top models
head(results_m4)

# 4. Looking at models with delta AIC <= 2 (best options)
best_models_m4 <- results_m4 %>%
  filter(delta<= 2)
View(best_models_m4)
# Top model has Drainage, BD, elevation, OM_C, and pH
# The second (only other) model adds in clay_silt

### BEST MODEL
m4 = glmmTMB(GP_GN ~ DRAIN + scale(OM_C_m2) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -57.6, SE good, clay_silt has one red line
r2(m4) # R2 =0.695
confint(m4) # Good

# SECOND BEST MODEL
m4 = glmmTMB(GP_GN ~ DRAIN + scale(OM_C) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o) + scale(clay_silt),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -59.0, SE good, clay_silt nearly significant (0.0569)
r2(m4) # R2 =0.735
confint(m4) # clay_silt passes over zero
# adding in clay_silt makes validation tests slightly worse


#### JUNE 25 FIDDLING

# Previous best model:
m4 = glmmTMB(GP_GN ~ DRAIN + scale(OM_C) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -57.6, SE good, clay_silt has one red line
r2(m4) # R2 =0.695
confint(m4) # Good

# Checking correlations
microbial2%>%dplyr::select(GP_GN, OM_C_m2, BD_g_cm3, elevation, ph_h2o, clay_silt)%>%GGally::ggpairs()
# OM_C_m2 - pH = 0.760
# BD - pH = 0.475
# OM_C - BD = -0.421

# Removing OM_C
m4 = glmmTMB(GP_GN ~ DRAIN +  scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -46.7, pH no longer significant
r2(m4) # R2 =0.695
confint(m4) # Good

### RERUNNING DREDGE (removing BD and OM_C)
# 1. Define global model
m4_global = glmmTMB(GP_GN ~ scale(SC_g_m2) + DRAIN + scale(clay_percent) + scale(elevation) + scale(clay_silt) + scale(dist_clear) + scale(ph_h2o) + scale(dist_clear1954) + scale(perSW),
                    data = microbial2,
                    family = Gamma(link = "log"),
                    na.action = "na.fail")

# 2. Run dredge
results_m4 <- dredge(m4_global, rank = "AICc")

# 3. View top models
head(results_m4)

# 4. Looking at models with delta AIC <= 2 (best options)
best_models_m4 <- results_m4 %>%
  filter(delta<= 2)
View(best_models_m4)
# Lots of model options, low consistency


m4 = glmmTMB(GP_GN ~ scale(BD_g_cm3) + scale(elevation) + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) # AIC: -46.7, pH no longer significant
r.squaredGLMM(m4)
confint(m4) # Good


simres4 <- simulateResiduals(m4, n = 2000)

testResiduals(simres4) # good
testQuantiles(simres4) # good

testCategorical(simres4, catPred = microbial2$forested1954)
testCategorical(simres4, catPred = microbial2$forested)
testCategorical(simres4, catPred = microbial2$Block)
testCategorical(simres4, catPred = microbial2$ASPECT)
testCategorical(simres4, catPred = microbial2$DRAIN)
testQuantiles(simres4, predictor = microbial2$TW)
testQuantiles(simres4, predictor = microbial2$dist_clear1954)
testQuantiles(simres4, predictor = microbial2$SC_g_m2)
testQuantiles(simres4, predictor = microbial2$dist_clear)
testQuantiles(simres4, predictor = microbial2$BD_g_cm3)
testQuantiles(simres4, predictor = microbial2$elevation)
testQuantiles(simres4, predictor = microbial2$dist_fire)
testQuantiles(simres4, predictor = microbial2$clay_silt) # one red
testQuantiles(simres4, predictor = microbial2$clay_percent)

# Checking correlations:

microbial2 %>%
  select(GP_GN, BD_g_cm3, clay_percent, dist_clear, dist_clear1954, dist_fire, elevation, ph_h2o, perSW, clay_silt, OM_C_m2, SC_g_m2)%>%
  ggpairs()

# What does bulk density look like by group?
microbial2%>%ggplot(aes(x=Group, y=BD_g_cm3))+
  geom_boxplot()
aov<-aov(data=microbial2, BD_g_cm3~Group)
summary(aov)





### Checking land use variable differences

m4 = glmmTMB(GP_GN ~ (1|Block) + Group + ASPECT + DRAIN + scale(SC_g_m2) + scale(OM_C_m2) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) + scale(dist_fire) +  scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #

# removing OM_C and dist_fire
m4 = glmmTMB(GP_GN ~ (1|Block) + Group + ASPECT + DRAIN + scale(SC_g_m2) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_percent) + scale(clay_silt) +  scale(perSW),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #

# removing clay_percent and perSW
m4 = glmmTMB(GP_GN ~ (1|Block) +Group + ASPECT + DRAIN + scale(SC_g_m2) + scale(BD_g_cm3) + scale(TW) + scale(elevation) + scale(ph_h2o) + scale(clay_silt),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #

# removing clay_silt and TW
m4 = glmmTMB(GP_GN ~ (1|Block) +Group + ASPECT + DRAIN + scale(SC_g_m2) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #

# removing DRAIN
m4 = glmmTMB(GP_GN ~ (1|Block) +Group + ASPECT  + scale(SC_g_m2) + scale(BD_g_cm3) + scale(elevation) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #

# removing elevation
### FINAL MODEL ###
m4 = glmmTMB(GP_GN ~ (1|Block) +Group + scale(clay_silt) + scale(ph_h2o),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4) #
r.squaredGLMM(m4) # R2m=0.7413253 R2c=0.7430166
confint(m4)
emmeans(m4, pairwise~Group)
avg_slopes(m4, re.form = NA)





### COMPARING LAND USE VARIBALES

m4 = glmmTMB(GP_GN ~ dist_clear1954 + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4)
r.squaredGLMM(m4) # R2m=0.5647164 R2c=0.5926634


m4 = glmmTMB(GP_GN ~ Group + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4)
r.squaredGLMM(m4) # R2m=0.5647164 R2c=0.5926634

m4 = glmmTMB(GP_GN ~ forested + forested1954 +  (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4)
r.squaredGLMM(m4) # R2m=0.5647164 R2c=0.5926634



m4 = glmmTMB(GP_GN ~ scale(BD_g_cm3) + scale(clay_silt) + scale(ph_h2o) + forested*forested1954 + (1|Block),
             data = microbial2%>%filter(DRAIN!=2),
             family = Gamma(link = "log"))
summary(m4)
r.squaredGLMM(m4) # R2m=0.7413254 R2c=0.7430168


## Figure
microbial2<- microbial2%>%
  mutate(group_lab= ifelse(Group=="00", "Clear-Clear",
                           ifelse(Group=="10", "Forested-Clear",
                                  ifelse(Group=="01", "Clear-Forested", "Forested-Forested"))))

microbial2$group_lab <- factor(microbial2$group_lab,
                             levels = c('Clear-Clear','Forested-Clear', 'Clear-Forested', 'Forested-Forested'),ordered = TRUE)


### BEST MODEL
m4 = glmmTMB(GP_GN ~ scale(clay_silt) + scale(ph_h2o) + Group + (1|Block),
             data = microbial2,
             family = Gamma(link = "log"))
summary(m4)
confint(m4)
r.squaredGLMM(m4) # R2m=0.7413254 R2c=0.7430168

# Getting predicted values
microbial2$GPGN_pred <- predict(m4, newdata=microbial2, type="response")

# Looking at predicted value means by group for percent difference calculations
microbial2%>% group_by(Group) %>% summarize( mean=mean(GPGN_pred))
# Group  mean
# <fct>  <dbl>
#  00    1.14
#  01    0.970
#  10    1.01
#  11    0.908

# and predicted slope values with continuous variables:
avg_slopes(
  m4,
  vcov = FALSE,
  re.form = NA
)


# changing to group_lab and glmer so that I can extract emmeans
m4 = glmer(GP_GN ~ scale(clay_silt) + scale(ph_h2o) + group_lab + (1|Block),
           data = microbial2,
           family = Gamma(link = "log"))
emmeans(m4, pairwise~group_lab)

# Extract p-values for multcomp
EMM_result <- emmeans(m4, ~group_lab)
library(multcomp)
significance_letters <- cld(EMM_result, Letters=letters)

y_max_df <- microbial2 %>%
  group_by(group_lab) %>%
  summarise(y_position = max(GP_GN) + sd(GP_GN) * 0.5)
# Merge letter labels with their positions
final_df <- merge(significance_letters, y_max_df, by = "group_lab")

# Removing spaces in from of some letters
library(stringr)
final_df <- final_df %>%
  mutate(.group = str_trim(.group, side = "left"))
final_df <- final_df %>%
  mutate(.group = str_trim(.group, side = "right"))

# Ordering groups
final_df$group_lab <- factor(final_df$group_lab,
                             levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)

final_df <- final_df%>% # Adjusting the label positions for the two clear groups
  mutate(y_position = ifelse(group_lab == 'Forested-NF', y_position - 0.05, y_position))
# ifelse(group_lab == 'NF-Forested', y_position - 100,
#        ifelse(group_lab == 'Forested-Forested', y_position - 250, y_position))))

m4_group<-microbial2%>%ggplot(aes(x=group_lab, y=GP_GN))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y=expression(G^"+"*":"*G^"-"~"Ratio"))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  geom_text(data = final_df, aes(x = group_lab, y = y_position, label = .group),
            vjust = 0, size = 7)
m4_group
ggsave("plots/GPGN_group.png", width = 8.5, height = 6, units = "in", dpi = 600, bg = "white")

# Combined FB and GP_GN ratio plots

Fig_comb_ratios <- m3_group + m4_group +
  plot_layout(axis_titles = "collect") +
  plot_annotation(tag_levels = "A"
  ) & theme(plot.tag.position = c(0, 1), plot.tag = element_text(hjust = 0, vjust = -0.5),
            plot.margin = margin(t = 15, r = 5, b = 5, l = 5, unit = "pt")
  )
Fig_comb_ratios


combined_plot<- wrap_plots(m3_group, m4_group, ncol=2, axes="collect")+
  plot_annotation(tag_levels = "A") &
  theme_minimal(base_size = 18) &
  theme(legend.position="none")
combined_plot
ggsave("plots/ratios_comb.png", width = 16, height = 7, units = "in", dpi = 600, bg = "white")


biomass_fig<-wrap_plots(
  list(plfa_fig1, plfa_fig2, sir_fig1, sir_fig2),
  axis_titles = "collect",
  widths = c(1.5,1)) +
  plot_annotation(tag_levels = "A") &
  theme_minimal(base_size = 18) &
  theme(legend.position="none")
biomass_fig




# GROUP faceted by block
GP_GN_group<-microbial2%>%ggplot(aes(x=group_lab, y=GP_GN))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y="G+:G- Ratio")+ # add if remaking combined plot: title="B"
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none", axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~block_lab)
#coord_cartesian(ylim = c(0, 0.5))
ggsave("Plots/Objective 2/Microbes/m4_groupBLOCK.png", width = 12, height = 6, units = "in", dpi = 600, bg = "white")

combined_plot<- wrap_plots(FB_group, GP_GN_group, nrow=2, axes="collect")
combined_plot
ggsave("Plots/Objective 2/Microbes/combinedFB_GPGN.png", width = 12, height = 10, units = "in", dpi = 600, bg = "white")



### Final paneled figure for manuscript:



# PLOTTING #

colours <- c("Actual"="deepskyblue2", "Predicted"="brown1")
colour_palette <- c("Clear-Clear" = "firebrick", "Forested-Clear" = "darkorange2", "Clear-Forested" = "gold", "Forested-Forested" = "green4")
block_col <- c("red3", "forestgreen", "cornflowerblue")

# creating column for group labels for ease of graphing
microbial2<- microbial2%>%
  mutate(group_lab= ifelse(Group=="00", "Clear-Clear",
                           ifelse(Group=="10", "Forested-Clear",
                                  ifelse(Group=="01", "Clear-Forested", "Forested-Forested"))))

microbial2$group_lab <- factor(microbial2$group_lab,
                             levels = c('Clear-Clear','Forested-Clear', 'Clear-Forested', 'Forested-Forested'),ordered = TRUE)

microbial2$Block=as.factor(microbial2$Block)
microbial2$ASPECT=as.factor(microbial2$ASPECT)
microbial2$DRAIN=as.factor(microbial2$DRAIN)

microbial2<- microbial2%>%
  mutate(goodDRAIN = as.factor(ifelse(DRAIN==2, 1, 0)))

m2 = glmmTMB(total_PLFA_US ~ scale(SC_kg_m2) + goodDRAIN + scale(elevation) + scale(ph_h2o) + (1|Block),
         data = microbial2,
         family = Gamma(link = "log"),
         na.action = "na.fail")
summary(m2)
r.squaredGLMM(m2)

# Block as fixed effect:
m2 = glmmTMB(total_PLFA_US ~ scale(SC_kg_m2) + goodDRAIN + scale(elevation) + scale(ph_h2o) + Block,
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")
summary(m2)

microbial2$plfa_pred<- predict(m2, newdata = microbial2, type = "response")

##### SC_kg_m2 conversion not correct:
 microbial2 <- microbial2 %>%
    dplyr::mutate(SC_kg_m2 = SC_g_m2*10)

m2_SC<-ggplot(data=microbial2, aes(x=SC_g_m2))+
  geom_point(aes(y=total_PLFA_US, color="Actual"), size = 3)+
  geom_smooth(aes(y=plfa_pred, color="Predicted"), method="glm")+
  theme_bw(base_size = 20)+
  labs(x=expression("Mineral Horizon C"~(kg~C~m^-2)), y=expression("Total PLFAs"~(nmol~g^-1~soil)), color="Legend")+
  scale_color_manual(values=colours2)+
  theme(plot.subtitle =element_text(hjust = 0.5, size = 11),plot.title = element_text(hjust = 0.5, size = 11),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 16),
        legend.margin = margin(l = 0, unit = "pt"))#+
  #coord_cartesian(ylim = c(0, 8))
m2_SC


avg_slopes(
  m2,
  vcov = FALSE,
  re.form = NA
)

# Calculating predicted mean values to get % difference between the two groups
microbial2 %>% group_by(goodDRAIN) %>% summarize(mean=mean(plfa_pred))
# poorDRAIN  mean
# <fct>     <dbl>
#  0         1337
#  1         2898.
# 73.0787% difference

# 1. Total PLFAs

# a. By group

plfa_fig1<-microbial2%>%ggplot(aes(x=group_lab, y=total_PLFA))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y=expression("Total PLFAs"~(nmol~g^-1~soil)))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  coord_cartesian(ylim = c(0, 2500))
plfa_fig1
#ggsave("Plots/Objective 2/Microbes/m2_group.png", width = 9, height = 6, units = "in", dpi = 600, bg = "white")

# b. by Block

# Model - change to glm to extract emmeans and move block to fixed effect
m2 = glm(total_PLFA_US ~ scale(SC_kg_m2) + DRAIN + scale(elevation) + scale(ph_h2o) + Block,
             data = microbial2,
             family = Gamma(link = "log"),
             na.action = "na.fail")

emmeans(m2, pairwise~Block)

# Extract p-values for multcomp
EMM_result <- emmeans(m2, ~Block)
library(multcomp)
significance_letters <- cld(EMM_result, Letters=letters)

y_max_df <- microbial2 %>%
  group_by(Block) %>%
  summarise(y_position = max(total_PLFA_US) + sd(total_PLFA_US) * 0.5)
# Merge letter labels with their positions
final_df <- merge(significance_letters, y_max_df, by = "Block")

# Removing spaces in from of some letters
library(stringr)
final_df <- final_df %>%
  mutate(.group = str_trim(.group, side = "left"))

final_df$my_vjust <- c(4.5, 6.3, 0) # Negative = up, Positive = down
final_df$my_hjust <- c(0.5,  0.5,  0.4) # 0.5 = centered, <0.5 = right, >0.5 = left

plfa_fig2<-ggplot(microbial2, aes(x=Block, y=total_PLFA_US)) +
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5) +
  theme_bw(base_size = 20) +
  labs(x="Block", y=expression("Total PLFAs"~(nmol~g^-1~soil)))+
  geom_jitter(aes(fill=Block),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=block_col)+
  theme(legend.position="none") +
  geom_text(data = final_df, aes(x = Block, y = y_position, label = .group,
            vjust = my_vjust, hjust=my_hjust), size = 7)+
  coord_cartesian(ylim = c(0, 2500))
plfa_fig2
# ggsave("Plots/Objective 2/Microbes/m2_blockEMM.png", width = 7, height = 6, units = "in", dpi = 600, bg = "white")

# 2. SIR microbial
m1 = glmmTMB(meanCO2 ~ scale(clay_percent) + (1|Block),
             data = microbial,
             family = Gamma(link = "log"))
summary(m1) # AIC = 166.1, Validation: passes everything except 1 red for dist_clear and dist_fire

avg_slopes(
  m1,
  vcov = FALSE,
  re.form = NA
)

# a. By group
sir_fig1<-microbial2%>%ggplot(aes(x=group_lab, y=meanCO2))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y=expression("Respiration"~(mu*g~CO[2]*C~hr^-1~g^-1~soil)))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") #+
  #coord_cartesian(ylim = c(0, 2500))
sir_fig1

test<-glm(data=microbial2, meanCO2~group_lab)
summary(test)
emmeans(test, pairwise~group_lab)

# b. By block
sir_fig2<-microbial2%>%ggplot(aes(x=Block, y=meanCO2))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Block", y=expression("Respiration"~(mu*g~CO[2]*C~hr^-1~g^-1~soil)))+
  geom_jitter(aes(fill=Block),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=block_col)+
  theme(legend.position="none") #+
#coord_cartesian(ylim = c(0, 2500))
sir_fig2

# Compile
biomass_fig<-wrap_plots(
              list(plfa_fig1, plfa_fig2, sir_fig1, sir_fig2),
              axis_titles = "collect",
              widths = c(1.5,1)) +
  plot_annotation(tag_levels = "A") &
  theme_minimal(base_size = 18) &
  theme(legend.position="none")
biomass_fig

ggsave("plots/plfa_sir_facet.png", width = 14, height = 9, units = "in", dpi = 600, bg = "white")


## Summary values for caption

microbial2%>% group_by(group_lab)%>%
  summarize(meanplfa=mean(total_PLFA_US), sdplfa=sd(total_PLFA_US), meansir=mean(meanCO2), sdsir=sd(meanCO2))

microbial2%>% group_by(Block)%>%
  summarize(meanplfa=mean(total_PLFA_US), sdplfa=sd(total_PLFA_US), meansir=mean(meanCO2), sdsir=sd(meanCO2))



#### Other facet option:

# Adjust figures to include titles and simplified axed labels

plfa_fig1.2<-microbial2%>%ggplot(aes(x=group_lab, y=total_PLFA))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y="Total PLFAs")+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  coord_cartesian(ylim = c(0, 2500)) +
  ggtitle(expression("Total PLFAs"~(nmol~g^-1~soil)))
plfa_fig1.2

plfa_fig2.2<-ggplot(microbial2, aes(x=Block, y=total_PLFA_US)) +
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5) +
  theme_bw(base_size = 20) +
  labs(x="Block", y="Total PLFAs")+
  geom_jitter(aes(fill=Block),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=block_col)+
  theme(legend.position="none") +
  geom_text(data = final_df, aes(x = Block, y = y_position, label = .group,
                                 vjust = my_vjust, hjust=my_hjust), size = 7)+
  coord_cartesian(ylim = c(0, 2500))
plfa_fig2.2
# ggsave("Plots/Objective 2/Microbes/m2_blockEMM.png", width = 7, height = 6, units = "in", dpi = 600, bg = "white")


# a. By group
sir_fig1.2<-microbial2%>%ggplot(aes(x=group_lab, y=meanCO2))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y="Respiration")+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  ggtitle(expression("Respiration"~(mu*g~CO[2]*C~hr^-1~g^-1~soil))) #+
#coord_cartesian(ylim = c(0, 2500))
sir_fig1.2

# b. By block
sir_fig2.2<-microbial2%>%ggplot(aes(x=Block, y=meanCO2))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Block", y="Respiration")+
  geom_jitter(aes(fill=Block),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=block_col)+
  theme(legend.position="none")
#coord_cartesian(ylim = c(0, 2500))
sir_fig2.2


# Compile
biomass_fig2<-wrap_plots(
  list(plfa_fig1.2, sir_fig1.2, plfa_fig2.2, sir_fig2.2),
  axis_titles = "collect_x",
  axes="collect")  &
  theme_minimal() &
  theme(
    base_size=18,
    legend.position = "none",
    plot.title = element_text(
      size = 20,
      hjust = 0.5,        # Centers title over each column (including wide Col 1)
      margin = margin(b = 5)
    ),
    plot.tag = element_text(size=20, margin = margin(b = 5))
  )

biomass_fig2 + plot_annotation(tag_levels = "A")

ggsave("Plots/Objective 2/Microbes/plfa_sir_facet2.png", width = 14, height = 9, units = "in", dpi = 600, bg = "white")







