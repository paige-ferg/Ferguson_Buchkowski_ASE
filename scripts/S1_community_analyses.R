# The purpose of this script is to analyze the microbial data using community based
# analysis methods

# A: Paige Ferguson
# D: Feb 23/2026

# Edited 23 Feb 2026 by Paige Ferguson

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
library(vegan)
library(ade4)

# Read in PLFA csv files created in 01_Data_compilation.

PLFA_biomarkers<- read_csv("Final/PLFA_plots_biomarkers.csv")

total_PLFA <- read_csv("Final/PLFA_plot_totals.csv") # includes all plot level data
total_PLFA <-total_PLFA[,-1]

PLFA_unsorted <- read_csv("Final/raw_PLFA.csv")

# and then add in each biomarker group as its own column
biomarkers<- PLFA_biomarkers%>%
  dplyr::select(PlotID, Biomarker, m.PLFAs)%>%
  pivot_wider(names_from = Biomarker, values_from = m.PLFAs)

# adding FB_cat and F:B columns

FB_ratio <- PLFA_biomarkers %>%
  dplyr::select(PlotID, Biomarker, m.PLFAs)%>%
  mutate(FB_cat = ifelse(Biomarker=="AM Fungi", "Fungi",
                         ifelse(Biomarker == "Fungi", "Fungi",
                                ifelse(Biomarker == "Eukaryote", "Fungi", "Bacteria"))))%>%
  group_by(PlotID, FB_cat)%>%
  summarize(PlotID, FB_cat, m.PLFAs = sum(m.PLFAs))%>%
  distinct()

FB_ratio<- FB_ratio%>%
  pivot_wider(names_from = FB_cat, values_from = m.PLFAs)%>%
  group_by(PlotID)%>%
  summarize(PlotID, FB_ratio = Fungi/Bacteria)%>%
  distinct()

total_PLFA<- total_PLFA %>%
  left_join(FB_ratio, by = join_by(PlotID))

#####
## Cluster analyses
#####

# alter total_PLFA df to be the metadata

meta<- total_PLFA %>%
  select(PlotID, Block, Group, StandType, TW, LFH, OM_C_m2, SC_g_m2, BD_g_cm3, ph_h2o, clay_percent,
         sand_percent, dist_fire, dist_clear, dist_clear1954, dist_water, elevation, DRAIN, ASPECT, perSW,
         forested, forested1954)

meta<- meta%>%
  remove_rownames()%>%
  arrange(PlotID)%>%
  column_to_rownames(var="PlotID")

# adding in a treatment column
meta<-meta%>%
  mutate(Treatment=paste(Group, StandType, sep = ""))

# biomarkers is our data matrix

matrix<- biomarkers%>%
  arrange(PlotID)%>%
  remove_rownames()%>%
  column_to_rownames(var="PlotID")%>%
  ungroup()



### NMDS
###
###
?vegdist()
dim(matrix)
is.vector(matrix)
### A common dis/similarity metric for community data is a Bray-Curtis calculation.
### calculate Bray-Curtis distance among samples
dist <- vegdist(matrix, method = "bray")
dist ### Bray-Curtis will vary between 0-1 (so proportional dissimilarity)
### but can x100 to consider percent (dis)similarity

clust1 <- hclust(dist, method = "average")

# plot cluster diagram
plot(clust1, hang = -1, ylab = "Bray-Curtis dissimilarity")
# Plot 2100 is most different from the others (fire plot)

# Hellinger data transformation - these are very popular transformations.
sp.hel<-decostand(matrix, "hel")

# Spearman correlation matrix between species
species.cor<-cor(sp.hel, method="spearman")
species.cor

# Clustering using Ward agglomerative
species.D<-as.dist(1-species.cor)
species.clust<-hclust(species.D, 'ward.D')
plot(species.clust, hang=-1)
### this shows how similar the identity and abundance of the different groups are within different samples.

# nice to see that all fungi biomarker groups group together

### PerMANOVA:

# vegan uses the command metaMDS() for non-metric multidimensional scaling
# The metaMDS function automatically transforms data and checks for a coherent solution
# this is done through permutation tests.
sp.mds <- metaMDS(matrix, dist = "bray")
## We are interested in the 'stress' value

sp.mds  # Assesses goodness of ordination (stress value) fit
### the stress value for this run is approximately 0.1157073  for a 2D plot

# because it is a permutation test, each run provide a slightly different result.
# stress values should be low.  This value is of marginal acceptance for the plot.
## A good rule of thumb: stress > 0.05 provides an excellent representation in reduced dimensions, <0.2 is great, >0.2 is good/ok,
# and stress > 0.3 provides a poor representation.

# What if I remove plot 2100?
matrix_2100<-matrix[-13,]
sp.mds2 <- metaMDS(matrix_2100, dist = "bray")
sp.mds2 # stress = 0.117 which is basically the same
dist_2100 <- vegdist(matrix_2100, method = "bray")
dist_2100
meta_2100<- meta[-13,]
adonis<- adonis2(dist_2100 ~ Block + Group, data = meta_2100, by = "margin") # significant p < 0.001 ***
adonis

### NMDS

# connect to meta
stand<-meta$StandType
forested1954<-meta$forested1954
forested<-meta$forested
block<-meta$Block

# by individual sample
mds.fig<-ordiplot(sp.mds, display = "sites", type = "text", xlab = "NMDS 1", ylab = "NMDS 2")

# looking at stand type
points(mds.fig, "sites", pch = 19, cex = 1, col = "blue", select = stand == "NF")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkred", select = stand == "HW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkgreen", select = stand == "MW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "gold3", select = stand == "SW")

ordiellipse(sp.mds, meta$StandType, conf = 0.95) # not great

# looking at blocks
mds.fig<-ordiplot(sp.mds, display = "sites", type = "text", xlab = "NMDS 1", ylab = "NMDS 2")

points(mds.fig, "sites", pch = 19, cex = 1, col = "darkred", select = block == "1")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkgreen", select = block == "2")
points(mds.fig, "sites", pch = 19, cex = 1, col = "blue", select = block == "3")

ordiellipse(sp.mds, meta$Block, conf = 0.95) # its really just plot 2100 that is causing issues

### making prettier
block<- as.numeric(meta$Block)
colours<- c("red3", "forestgreen", "cornflowerblue")
png("Plots/Objective 2/NMDS_block.png", width = 6, height = 6, units = "in", res = 600)
plot(sp.mds, type = "n", xlab = "NMDS 1", ylab = "NMDS 2")
points(sp.mds, display = "sites",
       col = colours[block],
       pch = 16,
       cex = 1)
ordiellipse(sp.mds, meta$Block, conf = 0.95) # its really just plot 2100 that is causing issues
meta$Block<- as.factor(meta$Block)
legend("bottomright",
       legend = levels(meta$Block), # Group names from the factor
       pch = 16, # Matching plotting character
       col=colours,
       bty = "n", # No box around the legend
       cex = 1) # Text size
dev.off()

# looking at treatment groups

treatment<-meta$Treatment

mds.fig<-ordiplot(sp.mds, display = "sites", type = "text", xlab = "NMDS 1", ylab = "NMDS 2")

points(mds.fig, "sites", pch = 19, cex = 1, col = "blue", select = treatment == "00NF")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkred", select = treatment == "10NF")
points(mds.fig, "sites", pch = 19, cex = 1, col = "gold3", select = treatment == "01SW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkgreen", select = treatment == "01MW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "pink", select = treatment == "01HW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "purple", select = treatment == "11SW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "yellow", select = treatment == "11MW")
points(mds.fig, "sites", pch = 19, cex = 1, col = "orange", select = treatment == "11HW")
ordiellipse(sp.mds, meta$Treatment, conf = 0.95)

# looking at treatment groups (not including standtype)

group<-meta$Group

mds.fig<-ordiplot(sp.mds, display = "sites", type = "text", xlab = "NMDS 1", ylab = "NMDS 2")

points(mds.fig, "sites", pch = 19, cex = 1, col = "brown4", select = group == "00")
points(mds.fig, "sites", pch = 19, cex = 1, col = "orange2", select = group == "01")
points(mds.fig, "sites", pch = 19, cex = 1, col = "gold3", select = group == "10")
points(mds.fig, "sites", pch = 19, cex = 1, col = "darkgreen", select = group == "11")
ordiellipse(sp.mds, meta$Group, conf = 0.95)

### Apply a statistical test to this visualization
# we use the adonis function which essentially runs an analysis of variance using distance matrices (Permanova)
#?adonis2
adonis2(dist ~ group, data = meta) # p = 0.361
# this uses permutation (999) to compare observed similarities against expected similarities

adonis2(dist ~ Treatment, data = meta) # p = 0.924

adonis2(dist ~ Block, data = meta) # significant p < 0.001 ***

adonis2(dist ~ StandType, data = meta) # p = 0.922

library(RVAideMemoire)
pairwise.perm.manova(dist, block, nperm = 999) # almost all significant
# 1-2 and 1-3 <0.05

## If we want to know which biomarker is contributing to this dissimilarity, we can run a SIMPER (SIMilarity PERcent) analysis
# ?simper
sim<-with(meta, simper(matrix, block))
sim
summary(sim)







###########
### PCA ###

# Using prcomp()
pca1 <- prcomp(matrix, scale = TRUE)

summary(pca1)
# 93.45% of the variation in the dataset is explained by the first PC axis.
# The second axis explains an additional 2.98%, so that the first two cumulatively explain 96.437%

biplot(pca1)

# To start interpreting the PCA we need some additional information about  species and samples.
## First we view the species scores / loadings.
# These are the coefficients of the eigenvectors for each species.
print(pca1)

# Next we view the sample or site (case) scores / loadings.
pca1$x

# In both species and sample cases, we are typically only interested in the first two axes
# To get case (sample) scores for just these two axes
PC1<-pca1$x [,1]
PC2<-pca1$x [,2]
scores <- data.frame (PC1, PC2)
# This will put all the calculated values together in its own data frame
scores

Saov <-aov(PC1 ~ block)
summary(Saov) # p=0.000401 ***

# boxplots are used to then visualize the axes directions
# (i.e. which treatment is on what side of zero)
boxplot(PC1~block)
abline(h=0, lty=2)
## we can see that block 1 is on the negative side of PC1 and block 3 is on the positive side of PC1.

Saov <-aov(PC1 ~ group)
summary(Saov) # p=0.406

Saov <-aov(PC1 ~ stand)
summary(Saov) # p=0.972

Saov <-aov(PC1 ~ treatment)
summary(Saov) # p=0.885

# axis PC2
Saov <-aov(PC2 ~ block)
summary(Saov)  ### this is not significant
boxplot(PC2~block)
abline(h=0, lty=2)

Saov <-aov(PC2 ~ group)
summary(Saov)  ### p=0.243

Saov <-aov(PC2 ~ stand)
summary(Saov)  ### p=0.398

Saov <-aov(PC2 ~ treatment)
summary(Saov)  ### p=0.458

# so PC1 is driven by block while PC2 is not significantly driven by anything

### Plotting the PCA in prcomp
# original:
biplot(pca1, scale = TRUE)
# altered:
png("Plots/Objective 2/PCA.png", width = 6, height = 6, units = "in", res = 600)
biplot(pca1, scale = TRUE, xlabs=rep("",nrow(matrix)),col=c(rep("black", 34)), main = "PCA", xlim=c(-0.45,0.4), ylim=c(-0.5,0.5), xlab = "PC1 93.45%", ylab = "PC2 2.98%")
abline(v=0, lty=2, col="red")
abline(h=0, lty=2, col="red")
dev.off()




################################################
##  Distance based Redundancy Analysis - db-RDA
################################################
## db-RDA is an ordination method that relates multivariate community data to explanatory environmental variables
## unlike PCA, it operates on a dissimilarity matrix (e.g. Bray–Curtis)

## RDA with only categorical stream type data as part of the model
RDA.1 <- capscale(matrix~block, distance = "bray", add=TRUE)
plot(RDA.1) # uses base plot
anova(RDA.1) # is the model significant using permutation?  Yes.
anova(RDA.1, by="axis", perm.max=500) # test axes for significance.  Yes.
anova(RDA.1, by="terms", permu=200) # test for sign. environ. variables.  Yes.

# Recall stream variables
names(meta)
## can add whichever environmental variables we want to the db-RDA plot
## and test for their explanatory significance.

### Here I've separated the land use variables from edaphic/topographic variables

# Connecting everything to meta data
Block<-as.factor(meta$Block)
`Stand type`<-as.factor(meta$StandType)
Aspect<-as.factor(meta$ASPECT)
Drainage<-as.factor(meta$DRAIN)
Elevation<- meta$elevation
pH<- meta$ph_h2o
Worms<- meta$TW
`% SW`<- meta$perSW
`Clay %`<- meta$clay_percent
`Sand %`<- meta$sand_percent
`Dist. fire`<- meta$dist_fire
`Dist. clear`<- meta$dist_clear
`Dist. clear 1954`<- meta$dist_clear1954
`Bulk Density`<- meta$BD_g_cm3

### Land use
RDA.l <- capscale(matrix~ Block + Worms + `Dist. fire` + `Dist. clear` +
                  `Dist. clear 1954`,
                  distance = "bray", add=TRUE)
plot(RDA.l) # uses base plot
anova(RDA.l) # model is significant using permutation
anova(RDA.l, by="axis", perm.max=500) # test axes for significance - CAP1 is sig.
anova(RDA.l, by="terms", permu=200) # test for sign. environ. variables - only block
### Overall model is significant, but only block significantly explains the composition

### Soil, topography, and stand variables
RDA.s <- capscale(matrix~ Block + `Stand type` + pH + `Clay %` +
                  `Sand %` + `Bulk Density` + Drainage + Aspect + `% SW` +
                  Elevation,
                  distance = "bray", add=TRUE)
plot(RDA.s) # uses base plot
anova(RDA.s) # is the model significant using permutation? p = 0.058
anova(RDA.s, by="axis", perm.max=500) # test axes for significance
anova(RDA.s, by="terms", permu=200) # test for sign. environ. variables
### Overall model is near significant, but only block significantly explains the composition

### Soil, topography, and stand variables BUT REMOVING BLOCK
RDA.test <- capscale(matrix~ meta$StandType + meta$ph_h2o + meta$clay_percent +
                    meta$sand_percent + meta$BD_g_cm3 + meta$DRAIN + meta$ASPECT + meta$perSW +
                    meta$elevation,
                  distance = "bray", add=TRUE)
plot(RDA.test) # uses base plot
anova(RDA.test) # is the model significant using permutation? p = 0.145
anova(RDA.test, by="axis", perm.max=500) # test axes for significance - none
anova(RDA.test, by="terms", permu=200) # test for sign. environ. variables
  # - interesting when block isn't included we see BD, Aspect, and elevation become significant (or nearly)


## make em prettier:

plot(RDA.l) # uses base plot
abline(v=0, lty=2, col="red")
abline(h=0, lty=2, col="red")

png("Plots/Objective 2/RDA_LU.png", width = 6, height = 6, units = "in", res = 600)
plot(RDA.l, type="n", xlab="CAP1", ylab="CAP2")
points(RDA.l, display="sites", pch=21, col="black", bg="red3", cex=1, select = Block == 1)
points(RDA.l, display="sites", pch=21, col="black", bg="forestgreen", cex=1, select = Block == 2)
points(RDA.l, display="sites", pch=21, col="black", bg="cornflowerblue", cex=1, select = Block == 3)
text(RDA.l, display="species", col="black", cex=0.7)
text(RDA.l, display="bp", col="red", cex=1)
dev.off()
# vec <- envfit(RDA.l, meta[, c("Block", "TW", "dist_fire", "dist_clear", "dist_clear1954")], choices = c(1,2,3)) # (calculates vectors).
# plot(vec, col = "red")
# text(RDA.l, display = "bp")
# text(RDA.l, display = "bp", labels = c("Worms", "Dist. fire", "Dist. clear", "Dist. clear 1954")) # Rename vectors

png("Plots/Objective 2/RDA_ENV.png", width = 6, height = 6, units = "in", res = 600)
plot(RDA.s, type="n", xlab="CAP1", ylab="CAP2")
points(RDA.s, display="sites", pch=21, col="black", bg="red3", cex=1, select = Block == 1)
points(RDA.s, display="sites", pch=21, col="black", bg="forestgreen", cex=1, select = Block == 2)
points(RDA.s, display="sites", pch=21, col="black", bg="cornflowerblue", cex=1, select = Block == 3)
text(RDA.s, display="species", col="black", cex=0.7)
text(RDA.s, display="bp", col="red", cex=1)
dev.off()



