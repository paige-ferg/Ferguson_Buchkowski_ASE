# Creating figures for Chapter 3 manuscript

# A: Paige Ferguson
# Date created: Dec 8, 2026

# Load libraries:
library(multcomp)
library(glmmTMB)
library(emmeans)

# Recall final model versions

# 1. Mineral horizon carbon

SC20_m1_i <- glmmTMB(
  SC_kg_m2_20cm ~ Group,
  data = data_SC20,
  family = Gamma(link = "log"))
summary(SC20_m1_i)

# 2. Organic horizon carbon

OMC_m1_i <- glmmTMB(
  OM_C_kg_m2 ~ Group + ph_h2o_sc + perSW_sc + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log")
)
summary(OMC_m1_i)

## Define colour palettes

colours2 <- c("Actual"="black", "Predicted"="orange")
colour_palette <- c("NF-NF" = "firebrick", "Forested-NF" = "darkorange2", "NF-Forested" = "gold", "Forested-Forested" = "green4")


## Create group labels and order them properly for data_SC20 and data_OMC

data_SC20<- data_SC20%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))
data_SC20$group_lab <- factor(data_SC20$group_lab,
                                 levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)
data_SC20$group_lab<- as.factor(data_SC20$group_lab)

data_OMC<- data_OMC%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))
data_OMC$group_lab <- factor(data_OMC$group_lab,
                              levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)
data_OMC$group_lab<- as.factor(data_OMC$group_lab)

plotdata_all<- plotdata_all%>%
  mutate(group_lab= ifelse(Group=="00", "NF-NF",
                           ifelse(Group=="01", "NF-Forested",
                                  ifelse(Group=="10", "Forested-NF", "Forested-Forested"))))

#### Mineral horizon carbon

# Display the raw data with post hoc test results derived from predicted values.

data_SC20$m1_predicted <- predict(SC20_m1_i)

# Changing model to glmer to extract emm results and using group_lab instead of Group
m1 <- glmer(SC_kg_m2 ~ group_lab + (1|Block),
            data = plotdata_all, family = Gamma(link = "log"), na.action = "na.fail")
summary(m1)

SC20_m1_i <- glmmTMB(SC_kg_m2_20cm ~ group_lab,
                     data = data_SC20, family = Gamma(link = "log"))

# Extract p-values for multcomp
EMM_result <- emmeans(SC20_m1_i, ~group_lab)
significance_letters <- cld(EMM_result, Letters=letters)

# Find the maximum value for each group to place letters nicely above boxes
y_max_df <- plotdata_all %>%
  group_by(group_lab) %>%
  summarise(y_position = max(SC_kg_m2_20cm) + sd(SC_kg_m2_20cm) * 0.5)

# Merge letter labels with their positions
final_df <- merge(significance_letters, y_max_df, by = "group_lab")

final_df$group_lab <- gsub("_", "-", final_df$group_lab)
final_df$group_lab <- factor(final_df$group_lab,
                             levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)

final_df <- final_df%>% # Adjusting the label positions for the two clear groups
  mutate(y_position = ifelse(group_lab == 'Forested-NF', y_position - 0.7, y_position))

plotdata_all$group_lab <- gsub("_", "-", plotdata_all$group_lab)

m1_plot <- data_SC20%>%ggplot(aes(x=group_lab, y=SC_kg_m2_20cm))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y=expression("Mineral Horizon C"~(kg~C~m^-2)))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  geom_text(data = final_df, aes(x = group_lab, y = y_position, label = .group),
            vjust = 0, size = 7)+
  coord_cartesian(ylim = c(0, 8))
m1_plot
ggsave("plots/m1_group.png", width = 9, height = 6, units = "in", dpi = 600, bg = "white")


## Distance from historical clearing trend

# Continuous model:
m1_dist <- glmmTMB(SC_kg_m2 ~ scale(dist_clear1954) + (1|Block),
              data = plotdata_all, family = Gamma(link = "log"), na.action = "na.fail")
SC20_m1_i <- glmmTMB(SC_kg_m2_20cm ~ dist_clear1954_sc + ASPECT + ph_h2o_sc + clay_silt_sc,
    data = data_SC20,
    family = Gamma(link = "log"))
summary(SC20_m1_i)

# Get predictions on the original scale (ensures positive values)
m1_dist_pred <- predict(SC20_m1_i, data_SC20, type = "response")

m1_dist_clear1954<-ggplot(data=plotdata_all, aes(x=dist_clear1954))+
  geom_point(aes(y=SC_kg_m2_20cm, color="Actual"), size = 3)+
  geom_smooth(aes(y=m1_dist_pred, color="Predicted"), method="glm")+
  theme_bw(base_size = 20)+
  labs(x="Distance from NF (km; 1953)", y=expression("Mineral Horizon C"~(kg~C~m^-2)), color="Legend")+
  scale_color_manual(values=colours2)+
  theme(plot.subtitle =element_text(hjust = 0.5, size = 11),plot.title = element_text(hjust = 0.5, size = 11),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 16),
        legend.margin = margin(l = 0, unit = "pt"))+
  coord_cartesian(ylim = c(0, 8), xlim=c(0,1.5))
m1_dist_clear1954
ggsave("plots/m1_distclear1954.png", width = 7, height = 5, units = "in", dpi = 600, bg = "white")


### Combined plot:
Fig_comb <- m1_plot + m1_dist_clear1954 +
  plot_layout(axis_titles = "collect", widths = c(2, 1.25)) +
  plot_annotation(tag_levels = "A")
Fig_comb
ggsave("Plots/m1_comb.png", width = 15.5, height = 6, units = "in", dpi = 600, bg = "white")




### Organic horizon carbon

# Get predictions on the original scale (ensures positive values)
OMC_m1_i <- glmmTMB(OM_C_kg_m2 ~ Group + ph_h2o_sc + perSW_sc + total_BA_sc + (1|Block),
  data = data_OMC,
  family = Gamma(link = "log"))

data_OMC$m2_predictions <- predict(OMC_m1_i, data_OMC, type = "response")


# Change to glmer to get emmeans
m2 <- glmer(OM_C_kg_m2 ~ group_lab + scale(perSW) + (1|Block),
            data = data_OMC,
            family = Gamma(link = "log"),
            na.action = "na.fail")
summary(m2)
emmeans(m2, pairwise~group_lab)

# Extract p-values for multcomp
EMM_result <- emmeans(m2, ~group_lab)
significance_letters <- cld(EMM_result, Letters=letters)

y_max_df <- plotdata_all %>%
  group_by(group_lab) %>%
  summarise(y_position = max(OM_C_kg_m2) + sd(OM_C_kg_m2) * 0.5)
# Merge letter labels with their positions
final_df <- merge(significance_letters, y_max_df, by = "group_lab")

# Removing spaces in from of some letters
library(stringr)
final_df <- final_df %>%
  mutate(.group = str_trim(.group, side = "left"))

# Ordering groups
final_df$group_lab <- factor(final_df$group_lab,
                             levels = c('NF-NF','Forested-NF', 'NF-Forested', 'Forested-Forested'),ordered = TRUE)

final_df <- final_df%>% # Adjusting the label positions for the two clear groups
  mutate(y_position = ifelse(group_lab == 'NF-NF', y_position + 0.115,
                             ifelse(group_lab == 'NF-Forested', y_position - 0.100,
                                    ifelse(group_lab == 'Forested-Forested', y_position - 0.250, y_position))))

plotdata_all%>%ggplot(aes(x=group_lab, y=OM_C_kg_m2))+
  geom_boxplot(fill = "grey90", outliers = FALSE, linewidth = 0.5)+
  theme_bw(base_size = 20) +
  labs(x="Group", y=expression("Organic Horizon C"~(kg~C~m^-2)))+
  geom_jitter(aes(fill=group_lab),width=0.1, shape=21, stroke=0.5, color="black", size=3)+
  scale_fill_manual(values=colour_palette)+
  theme(legend.position="none") +
  geom_text(data = final_df, aes(x = group_lab, y = y_position, label = .group),
            vjust = 0, size = 7)
ggsave("plots/OH_group.png", width = 9, height = 6, units = "in", dpi = 600, bg = "white")


