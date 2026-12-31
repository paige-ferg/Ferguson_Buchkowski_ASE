#Load in libraries:
library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(MuMIn)
library(cowplot)
library(parallel)
library(visreg)
library(rsample)
library(yardstick)
library(mgcv)

# Load in the functions:
source("Scripts/04b_functions_for_DA.R")

# Load in the data:
plotdata_all <- load_plot_level_data(OH_contam = "remove")

plotdata_all$forested1954<- as.factor(plotdata_all$forested1954)
plotdata_all$forested<- as.factor(plotdata_all$forested)
plotdata_all$location<- as.factor(plotdata_all$location)

# Check differences not by 'location' grouping variable

ggplot(data=plotdata_all, aes(x=location, y=SC_kg_m2_20cm)) + geom_boxplot() # no difference
ggplot(data=plotdata_all, aes(x=location, y=SC_kg_m2_20cm)) + geom_boxplot() +facet_wrap(~Group) # no differences
ggplot(data=plotdata_all, aes(x=location, y=OM_C_kg_m2)) + geom_boxplot() +facet_wrap(~Group)


# ---------------------------------------------------#
# Soil Carbon 20 cm ----
# ---------------------------------------------------#

# Load in the data:
plotdata_all <- load_plot_level_data(OH_contam = "remove")
str(plotdata_all)

plotdata_all$StandType = as.factor(plotdata_all$StandType)
plotdata_all$DRAIN = as.factor(plotdata_all$DRAIN)
plotdata_all$location = as.factor(plotdata_all$location)
plotdata_all$forested = as.factor(plotdata_all$forested)

###
# Added by PF:

# Adding clay_silt column because its not working

plotdata_all = plotdata_all %>%
  mutate(clay_silt = 100-sand_percent)

# Produce appropriate dataset:
data_SC20 <- clean_dataset(
  datain = plotdata_all,
  formula_string = "SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + dist_clear1954_sc + dist_clear_sc + clay_silt_sc + BA_SW_sc + total_BA_sc + TW_sc + Wpres"
)


# ----------------
# Group land-use variable
# ----------------

# Global GLMM
SC20_m1 <- glmmTMB(
  SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + perSW_sc + clay_silt_sc + TW_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1)

# Test alt specs
SC20_m1_altspec <- glmmTMB(
  SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT + elevation_sc +
    MAP2000_2017_sc + ph_h2o_sc +
    StandType + clay_percent_sc + total_BA_sc + Wpres,
  data = clean_dataset(
    datain = plotdata_all,
    formula_string = "SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + StandType + dist_clear1954_sc + clay_percent_sc + total_BA_sc + Wpres"
  ),
  family = Gamma(link = "log")
)

summary(SC20_m1_altspec)

check_model_function(SC20_m1, tile = T)

AICc(SC20_m1) # 133.1619
AICc(SC20_m1_altspec) # 150.4514


# Check uninformative variables

get_uninformative_vars(SC20_m1) # "Group10", "Group11", "ASPECT3", "MAT2000_2017_sc" "MAP2000_2017_sc", "perSW_sc", "TW_sc"

# Remove from new model version

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT +
    ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)

summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i) # 106.25

get_uninformative_vars(SC20_m1_i) # "Group11",  "goodDRAIN1", "ASPECT3", "ph_h2o_sc"


# Removing additional uninformative variables:

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ Group + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)

summary(SC20_m1_i)

check_model_function(SC20_m1_i) # one red

AICc(SC20_m1_i) # 94.58

get_uninformative_vars(SC20_m1_i) # "Group11", "clay_silt_sc"

# Final removal of uninformative variable:

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ Group,
  data = data_SC20,
  family = Gamma(link = "log")
)

summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i) # 91.707

get_uninformative_vars(SC20_m1_i)


# ----------------
# Boolean land-use variables
# ----------------

# Global GLMM
SC20_m1 <- glmmTMB(
  SC_kg_m2_20cm ~ forested1954 + forested + goodDRAIN + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + perSW_sc + clay_silt_sc + TW_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1)

# Test alt specs
SC20_m1_altspec <- glmmTMB(
  SC_kg_m2_20cm ~ forested1954 + forested + goodDRAIN + ASPECT + elevation_sc +
    MAP2000_2017_sc + ph_h2o_sc +
    StandType + clay_percent_sc + total_BA_sc + Wpres,
  data = clean_dataset(
    datain = plotdata_all,
    formula_string = "SC_kg_m2_20cm ~ Group + goodDRAIN + ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + StandType + dist_clear1954_sc + clay_percent_sc + total_BA_sc + Wpres"
  ),
  family = Gamma(link = "log")
)

summary(SC20_m1_altspec)

check_model_function(SC20_m1, tile = T) # good

AICc(SC20_m1) # 124.2824
AICc(SC20_m1_altspec) # 139.3893

# Check uninformative variables

get_uninformative_vars(SC20_m1) # "goodDRAIN1" "ASPECT3" "MAT2000_2017_sc" "MAP2000_2017_sc" "perSW_sc"  "TW_sc"

# Remove from new model version

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ forested1954 + forested +
    ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i) # 94.51115

get_uninformative_vars(SC20_m1_i) # "ph_h2o_sc" "clay_silt_sc"


# Removing additional uninformative variables:

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ forested1954 + forested,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # one red

AICc(SC20_m1_i) # 88.58091

get_uninformative_vars(SC20_m1_i)



# ----------------
# Continuous land-use variables
# ----------------


# Global GLMM
SC20_m1 <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + dist_clear_sc + goodDRAIN + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + perSW_sc + clay_silt_sc + TW_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1)

# Test alt specs
SC20_m1_altspec <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + dist_clear_sc + goodDRAIN + ASPECT + elevation_sc +
    MAP2000_2017_sc + ph_h2o_sc +
    StandType + clay_percent_sc + total_BA_sc + Wpres,
  data = clean_dataset(
    datain = plotdata_all,
    formula_string = "SC_kg_m2_20cm ~ Group + goodDRAIN + dist_clear_sc + ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + StandType + dist_clear1954_sc + clay_percent_sc + total_BA_sc + Wpres"
  ),
  family = Gamma(link = "log")
)

summary(SC20_m1_altspec)

check_model_function(SC20_m1, tile = T) # good

AICc(SC20_m1) # 119.354
AICc(SC20_m1_altspec) # 149.4655

# Check uninformative variables

get_uninformative_vars(SC20_m1) # "dist_clear_sc" "perSW_sc"  "TW_sc"

# Remove from new model version

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + goodDRAIN + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # one red

AICc(SC20_m1_i) # 99.76544

get_uninformative_vars(SC20_m1_i) #"goodDRAIN1"


# Removing additional uninformative variables:

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i) # 95.4812

get_uninformative_vars(SC20_m1_i)

# Adding back in Wpres to test altspec parameter:

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT + MAT2000_2017_sc +
    MAP2000_2017_sc + ph_h2o_sc + clay_silt_sc + Wpres,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i)

get_uninformative_vars(SC20_m1_i) # Wpres uninformative

# And swapping MAT for elevation

SC20_m1_i <- glmmTMB(
SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT + elevation +
  MAP2000_2017_sc + ph_h2o_sc + clay_silt_sc + Wpres,
data = data_SC20,
family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good

AICc(SC20_m1_i)

get_uninformative_vars(SC20_m1_i) # "elevation"  "MAP2000_2017_sc"


# After some swapping of variables, it was clear that MAT and Wpres were only informative
# in the absence of the other but each increased AICc. I will go with the simpler model:
SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT +
    ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log")
)
summary(SC20_m1_i)

check_model_function(SC20_m1_i) # good, R2 = 0.4670140

AICc(SC20_m1_i) # 91.95512

get_uninformative_vars(SC20_m1_i)


### Final model versions:

# 1. Categorical land-use variable:
SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ Group,
  data = data_SC20,
  family = Gamma(link = "log"))
summary(SC20_m1_i)
check_model_function(SC20_m1_i) # good, R2 = 0.3497
AICc(SC20_m1_i) # 91.70
avg_comparisons(
  SC20_m1_i,
  variables = list(Group = "pairwise"),
  comparison = \(hi, lo) ((hi - lo) / lo) * 100,
  re.form = NA)
ggplot(data=plotdata_all, aes(x=Group, y=SC_kg_m2_20cm)) +geom_boxplot()

# Boolean (forested_1954)

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ forested + forested1954,
  data = data_SC20,
  family = Gamma(link = "log"))
summary(SC20_m1_i)
check_model_function(SC20_m1_i) # R2 = 0.349, lower quantile deviation (comb. adj. quantile test n.s.)
AICc(SC20_m1_i) # 88.58091

avg_comparisons(
  SC20_m1_i,
  variables = "forested",
  comparison = \(hi, lo) ((hi - lo) / lo) * 100,
  re.form = NA)
ggplot(data=plotdata_all, aes(x=forested, y=SC_kg_m2_20cm)) +geom_boxplot()

avg_comparisons(
  SC20_m1_i,
  variables = "forested1954",
  comparison = \(hi, lo) ((hi - lo) / lo) * 100,
  re.form = NA)
ggplot(data=plotdata_all, aes(x=forested1954, y=SC_kg_m2_20cm)) +geom_boxplot()

# Continuous (dist_clear1954_sc)

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT +
    ph_h2o_sc + clay_silt_sc,
  data = data_SC20,
  family = Gamma(link = "log"))
summary(SC20_m1_i)
check_model_function(SC20_m1_i) # good, R2 = 0.467
AICc(SC20_m1_i) # 91.95512

sd_x <- sd(plotdata_all$dist_clear1954, na.rm = TRUE)
# Divide the slope and CIs by the original SD to get the slope per 1 raw unit
avg_comparisons(
  SC20_m1_i,
  variables = list(dist_clear1954_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
ggplot(data=plotdata_all, aes(x=dist_clear1954, y=SC_kg_m2_20cm)) +geom_smooth(method="glm")

sd_x <- sd(plotdata_all$clay_silt, na.rm = TRUE)
# Divide the slope and CIs by the original SD to get the slope per 1 raw unit
avg_comparisons(
  SC20_m1_i,
  variables = list(clay_silt_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
ggplot(data=plotdata_all, aes(x=clay_silt, y=SC_kg_m2_20cm)) +geom_smooth(method="glm")

sd_x <- sd(plotdata_all$ph_h2o, na.rm = TRUE)
# Divide the slope and CIs by the original SD to get the slope per 1 raw unit
avg_comparisons(
  SC20_m1_i,
  variables = list(ph_h2o_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
ggplot(data=plotdata_all, aes(x=ph_h2o, y=SC_kg_m2_20cm)) +geom_smooth(method="glm")

avg_comparisons(
  SC20_m1_i,
  variables = "ASPECT",
  comparison = \(hi, lo) ((hi - lo) / lo) * 100,
  re.form = NA
)

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ dist_clear1954_sc,
  data = data_SC20,
  family = Gamma(link = "log"))
summary(SC20_m1_i)
check_model_function(SC20_m1_i) # upper dev, R2 = 0.2162649
AICc(SC20_m1_i) # 90.03312

get_model_metrics(
  SC20_m1_i,
  data = get_model_data(SC20_m1_i),
  response = "SC_kg_m2_20cm"
)

data_SC20$predictSOC <- predict(
  SC20_m1_i,
  newdata = data_SC20,
  type = "response"
)

SC20_pred_plot <- obs_pred_plot(
  data_SC20,
  "SC_kg_m2_20cm",
  "predictSOC"
)

cowplot::plot_grid(
  plotlist = make_model_plots(
    modelin = SC20_m1_i,
    data = data_SC20,
    ylab = expression(Total~Carbon~(kg~m^-2~(20~cm)))
  ),
  labels = "AUTO"
)

ggsave("Plots/SC20_visreg.png", width = 9, height = 9, units = "in")


### Extrapolating to see SOC predictions when dist_clear1954 increases

library(marginaleffects)

# Produces one averaged prediction per value of x1

# 1. Generate predictions with built-in CIs
preds <- avg_predictions(
  SC20_m1_i,
  variables = list(dist_clear1954_sc = seq(0, 10, length.out = 100))
)

# 2. Plot
ggplot() +
  geom_ribbon(
    data = preds,
    aes(x = dist_clear1954_sc, ymin = conf.low, ymax = conf.high),
    alpha = 0.2
  ) +
  geom_line(
    data = preds,
    aes(x = dist_clear1954_sc, y = estimate),
    linewidth = 1
  ) +
  geom_point(
    data = plotdata_all,
    aes(x = dist_clear1954, y = SC_kg_m2_20cm),colour = "blue",
    alpha = 0.6
  ) +
  theme_minimal()


# ---------------------------------------------------#
# Organic Matter Carbon ----
# ---------------------------------------------------#

# Load in the data:
plotdata_all <- load_plot_level_data(OH_contam = "remove")

summary(plotdata_all$OM_C_kg_m2)


# Adding clay_silt column because its not working

plotdata_all = plotdata_all %>%
  mutate(clay_silt = 100-sand_percent)


# Produce appropriate dataset:

data_OMC <- clean_dataset(
  datain = plotdata_all,
  formula_string = "OM_C_kg_m2 ~ Group + elevation_sc + goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + clay_silt_sc + total_BA_sc + BA_SW_sc + TW_sc"
)

summary(data_OMC$OM_C_kg_m2)

# Check non-linearity:

OMC_m1_gam <- gam(
  OM_C_kg_m2 ~
    goodDRAIN +
    ASPECT +
    s(MAT2000_2017_sc) +
    s(MAP2000_2017_sc) +
    s(ph_h2o_sc) +
    s(perSW_sc) +
    forested1954 +
    s(clay_silt_sc) +
    s(total_BA_sc) +
    s(TW_sc),
  data = data_OMC,
  method = "REML"
)

summary(OMC_m1_gam)


# ---------------------------
# Boolean land-use variables
# ---------------------------

# Run global GLMM:

OMC_m1 <- glmmTMB(
  OM_C_kg_m2 ~ goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + clay_silt_sc + total_BA_sc + TW_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)

summary(OMC_m1)

OMC_m1_altspec <- glmmTMB(
  OM_C_kg_m2 ~ goodDRAIN + ASPECT + elevation_sc +
    MAP2000_2017_sc+ ph_h2o_sc +
    StandType + dist_clear1954_sc +
    clay_percent_sc + total_BA_sc + Wpres,
  data = clean_dataset(
    datain = plotdata_all,
    formula_string = "OM_C_kg_m2 ~ goodDRAIN + ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + StandType + dist_clear1954_sc + clay_percent_sc + total_BA_sc + Wpres"
  ),
  family = Gamma(link = "log")
)

summary(OMC_m1_altspec)

check_model_function(OMC_m1) # good

AICc(OMC_m1) # 66.42321
AICc(OMC_m1_altspec) # 86.09015

get_uninformative_vars(OMC_m1) # "goodDRAIN1" "clay_silt_sc" "TW_sc"
get_uninformative_vars(OMC_m1_altspec) # "elevation_sc" "MAP2000_2017_sc"  "StandTypeMW"  "dist_clear1954_sc" "clay_percent_sc"

# Produce new dataset with uninformative parameters removed:
# Update formula after reviewing get_uninformative_vars()

OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2 = 0.9094871
AICc(OMC_m1_i) # 43.91566
get_uninformative_vars(OMC_m1_i)

# swapping mat and map for elevation:
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + forested + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i)
AICc(OMC_m1_i) # 53.16572
get_uninformative_vars(OMC_m1_i) # "elevation_sc" "MAP2000_2017_sc"

# removing uninformative:
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + ph_h2o_sc + perSW_sc + forested1954 + forested + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i)
AICc(OMC_m1_i) # 45.14568
get_uninformative_vars(OMC_m1_i) # forested

# removing uninformative:
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + ph_h2o_sc + perSW_sc + forested1954 + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.8440785
AICc(OMC_m1_i) # 41.58913
get_uninformative_vars(OMC_m1_i)

# Swapping total_BA for forested worsened model fit
# perSW and total BA would be correlated, so I'm removing one to see how the model performs

OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ph_h2o + forested,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.8440785
AICc(OMC_m1_i) # 46.96192
get_uninformative_vars(OMC_m1_i)

OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + ph_h2o_sc + perSW_sc + forested1954 + forested,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.8161767; one quantile deviation
AICc(OMC_m1_i) # 45.7241
get_uninformative_vars(OMC_m1_i)


# ---------------------------
# Categorical land-use variables
# ---------------------------

# Run global GLMM:

OMC_m1 <- glmmTMB(
  OM_C_kg_m2 ~ Group + goodDRAIN + ASPECT + MAT2000_2017_sc + MAP2000_2017_sc + ph_h2o_sc + perSW_sc  + clay_silt_sc + total_BA_sc + TW_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)

summary(OMC_m1)

OMC_m1_altspec <- glmmTMB(
  OM_C_kg_m2 ~ Group + goodDRAIN + ASPECT + elevation_sc +
    MAP2000_2017_sc+ ph_h2o_sc +
    StandType +
    clay_percent_sc + total_BA_sc + Wpres,
  data = clean_dataset(
    datain = plotdata_all,
    formula_string = "OM_C_kg_m2 ~ Group + goodDRAIN + ASPECT + elevation_sc + MAP2000_2017_sc + ph_h2o_sc + StandType + dist_clear1954_sc + clay_percent_sc + total_BA_sc + Wpres"
  ),
  family = Gamma(link = "log")
)

summary(OMC_m1_altspec)

check_model_function(OMC_m1) # good

AICc(OMC_m1) # 70.58366
AICc(OMC_m1_altspec) # 89.15339

get_uninformative_vars(OMC_m1) # "Group01" "goodDRAIN1" "MAP2000_2017_sc" "clay_silt_sc" "TW_sc"
get_uninformative_vars(OMC_m1_altspec) # Group01" "goodDRAIN1" "StandTypeMW" "Wpres1"

# Produce new dataset with uninformative parameters removed:
# Update formula after reviewing get_uninformative_vars()


OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ASPECT + MAT2000_2017_sc +  ph_h2o_sc + perSW_sc  + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.9302540; one quantile deviation
AICc(OMC_m1_i) # 37.63736
get_uninformative_vars(OMC_m1_i)

# Swapping MAT for elecation
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ASPECT + elevation_sc +  ph_h2o_sc + perSW_sc  + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.8940104; good
AICc(OMC_m1_i) # 47.82084
get_uninformative_vars(OMC_m1_i)


# Adding block as a random effect
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ASPECT + elevation_sc +  ph_h2o_sc + perSW_sc  + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2m=0.8657051 R2c=0.9182298; good
AICc(OMC_m1_i) # 52.48077
get_uninformative_vars(OMC_m1_i) # "Group01"      "ASPECT3"      "elevation_sc"

# Removing uninformative
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ph_h2o_sc + perSW_sc  + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2m=0.8509937 R2c=0.9192803; good
AICc(OMC_m1_i) # 40.79381
get_uninformative_vars(OMC_m1_i)

# There is some correlation between ph, perSW, and BA, so I am going to remove them one at a time to look at effects
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ph_h2o_sc + perSW_sc + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2m=0.8509937 R2c=0.9192803; good
AICc(OMC_m1_i) # 40.79381
get_uninformative_vars(OMC_m1_i)
# Decision: each seems to account for a slightly different mechanism and VIFs are fine, so I'll keep them in



## Final models

# Boolean land-use variables
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ ASPECT + ph_h2o_sc + perSW_sc + forested1954 + total_BA_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2=0.8440785
AICc(OMC_m1_i) # 41.58913
get_uninformative_vars(OMC_m1_i)


# Categorical land-use variable
OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ph_h2o_sc + perSW_sc + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)
check_model_function(OMC_m1_i) # R2m=0.8509937 R2c=0.9192803; good
AICc(OMC_m1_i) # 40.79381
get_uninformative_vars(OMC_m1_i)

sd_x <- sd(plotdata_all$ph_h2o, na.rm = TRUE)
avg_comparisons(
  OMC_m1_i,
  variables = list(ph_h2o_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
ggplot(data=plotdata_all, aes(x=ph_h2o, y=OM_C_kg_m2)) +geom_smooth(method="glm")

sd_x <- sd(plotdata_all$perSW, na.rm = TRUE)
avg_comparisons(
  OMC_m1_i,
  variables = list(perSW_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
sd_x <- sd(plotdata_all$total_BA, na.rm = TRUE)
avg_comparisons(
  OMC_m1_i,
  variables = list(total_BA_sc = \(x) data.frame(low = x, high = x + (1 / sd_x))),
  re.form = NA
)
avg_comparisons(
  OMC_m1_i,
  variables = list(Group = "pairwise"),
  comparison = \(hi, lo) ((hi - lo) / lo) * 100,
  re.form = NA)




get_model_metrics(
  OMC_m1_i,
  data = get_model_data(OMC_m1_i),
  response = "OM_C_kg_m2"
)

data_OMC$predictOMC <- predict(
  OMC_m1_i,
  newdata = data_OMC,
  type = "response"
)

OMC_pred_plot <- obs_pred_plot(
  data_OMC,
  "OM_C_kg_m2",
  "predictOMC"
) + xlab(expression(Predicted~OHC~(kg~m^-2))) +
  ylab(expression(Observed~OHC~(kg~m^-2)))

cowplot::plot_grid(
  plotlist = make_model_plots(
    modelin = OMC_m1_i,
    data = data_OMC,
    ylab = expression(Organic~Horizon~Carbon~(kg~m^-2))
  ),
  labels = "AUTO"
)

ggsave("Plots/OHC_visreg.png", width = 9, height = 9.5, units = "in")

ggplot(data=plotdata_all, aes(x=forested, y=OM_C_kg_m2))+ geom_boxplot()



# Prediction power project folds:

folds <- group_vfold_cv(
  data_OMC,
  group = Project
)

colMeans(
  do.call(
    "rbind",
    map(
      folds$splits,
      cv_fun,
      response = "OM_C_kg_m2",
      indvar = "MAP2000_2017_sc + ph_h2o_sc + perSW_sc + forested1954 + clay_silt_sc + TW_sc + ovendry",
      mtype = "glmmTMB"
    )
  )
)

(OMC_cv = colMeans(
  do.call(
    "rbind",
    map(
      folds$splits,
      cv_fun,
      response = "OM_C_kg_m2",
      indvar = "TW_sc + ovendry + clay_silt_sc",
      mtype = "glmmTMB"
    )
  )
))

OMC_m1_p <- glmmTMB(
  OM_C_kg_m2 ~ TW_sc + ovendry + clay_silt_sc,
  data = data_OMC,
  family = Gamma(link = "log")
)

summary(OMC_m1_p)

check_model_function(OMC_m1_p)

# ---------------------------------------------------#
# Summarize and output the results ----
# ---------------------------------------------------#

# Output fit plots:
cowplot::plot_grid(Sothe_pred_plot,
                   Sothe_dev_pred_plot,
                   SC30_pred_plot,
                   SC20_pred_plot,
                   OMC_pred_plot, labels = "AUTO")

ggsave("Plots/SOC_fit_plots.png", width = 10, height = 10, units = "in")


# Output final models:
models <- list(
  "Deviation" = dev_m1_i,
  "Deviation Pred" = dev_m1_p,
  "SOC 30 cm" = SC30_m1_i,
  "SOC 30 cm  Pred" = SC30_m1_p,
  "SOC 20 cm" = SC20_m1_i,
  "SOC 20 cm  Pred" = SC20_m1_p,
  "OHC" = OMC_m1_i,
  "OHC Pred" = OMC_m1_p
)

publication_table <- purrr::imap_dfr(models, extract_model) %>%
  bind_rows(
    tibble(Model = names(models), term = "N", Effect = paste(unlist(lapply(models, FUN = function(mod) {
      if(class(mod) == "glmmTMB"){
        nrow(mod$frame)
      }else{
        nrow(mod$model)
      }
    }))))
  ) %>%
  tidyr::pivot_wider(
    names_from = Model,
    values_from = c(Effect)
  ) %>%
  dplyr::rename(Predictor = term)

publication_table

publication_table %>% write_csv("all_model_table.csv")


# Generate a table of predicted effects:

run_all_effects(SC30_m1_i,
                data = data_SC30) %>%
  mutate(Model = "SOC 30 cm") %>%
  bind_rows(
    run_all_effects(SC20_m1_i,
                    data = data_SC20) %>%
      mutate(Model = "SOC 20 cm")
  ) %>%
  bind_rows(
    run_all_effects(OMC_m1_i,
                    data = data_OMC)%>%
      mutate(Model = "OHC")
  ) %>% write_csv("all_model_effects.csv")

# Generate a table of cross-validation statistics:

cbind(
  cbind(
    cbind(data.frame(dev_cv),
          data.frame(SOC30_cv)),
    data.frame(SOC20_cv)
  ),
  data.frame(OMC_cv)
) %>% write_csv("cv_results.csv")



