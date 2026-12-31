## For all summary stats of raw data
# A: Paige Ferguson
# Date: 23 Dec 2026

# Load in the functions:
source("scripts/04b_functions_for_DA.R")

# Load in data

plotdata = read_rds("data/data_all_clean.rds")$plotdata
subplotdata = read_rds("data/data_all_clean.rds")$subplotdata

plotdata_all <- load_plot_level_data(OH_contam = "remove")


## Earthworm density (column name: TW)

# average and sd per plot
subplotdata %>% dplyr::filter(!is.na(TW)) %>%
  dplyr::filter(TW>0)%>%
  ungroup()%>%
  summarize(mean = mean(TW), sd = sd(TW), min = min(TW), max=max(TW))

EW_summary<- subplotdata %>% dplyr::filter(!is.na(TW)) %>%
  group_by(PlotID)%>%
  summarize(mean = mean(TW))

plotdata <- plotdata %>%
  left_join(EW_summary, by=join_by(PlotID))%>%
  rename(TW=mean)

# Looking at EW trends quickly:
ew_model <- lm(TW~ dist_clear1954,
               data = plotdata, na.action = "na.fail")
summary(ew_model)
r.squaredGLMM(ew_model) # block isnt adding anything, switching to lm
confint(ew_model)

avg_slopes(ew_model, variables="dist_clear1954")

avg_comparisons(
  ew_model,
  variables = "forested1954",
  comparison = function(hi, lo) (hi - lo) / lo
)

emm <- emmeans(ew_model, pairwise~ forested1954)
emm

plotdata %>% group_by(forested1954) %>% summarize(mean=mean(TW), sd = sd(TW))

plotdata_all$ew_pred = predict(ew_model, newdata=plotdata_all, type="response")


# Block differences:

block_1 <- lm(SC_kg_m2_20cm ~ Block,
               data = plotdata_all, na.action = "na.fail")
summary(block_1)
emm <- emmeans(block_1, pairwise~ Block)
emm



### Quick exploration - Microbes

# SUMMARY STATS
microbial2%>%
  summarize(mean=mean(total_PLFA_US), SD=sd(total_PLFA_US), min=min(total_PLFA_US), max=max(total_PLFA_US))

microbial2%>%group_by(Group)%>%
  summarize(mean=mean(total_PLFA_US), SD=sd(total_PLFA_US))

microbial2%>% group_by(forested)%>%
  summarize(mean=mean(total_PLFA_US), SD=sd(total_PLFA_US), min=min(total_PLFA_US), max=max(total_PLFA_US)) # 30.56% higher at forested

microbial%>% group_by(Block) %>%
  summarize(mean=mean(MAP2000_2017), SD=sd(MAP2000_2017), min=min(MAP2000_2017), max=max(MAP2000_2017))
microbial%>% group_by(Block) %>%
  summarize(mean=mean(MAT2000_2017), SD=sd(MAT2000_2017), min=min(MAT2000_2017), max=max(MAT2000_2017))


