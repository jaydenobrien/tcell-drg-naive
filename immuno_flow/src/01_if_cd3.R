library(openxlsx)
library(ggplot2)
library(tidyverse)
library(rstatix)
library(ggpubr)

# Directories
base_dir <- file.path("immuno_flow")

data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

palette <- c("#A39FC9", "#94D0C0", "grey")

# Load data
if.orig <- read.xlsx(file.path("cd3_staining_analysis.xlsx"), sheet=1)
if.data <- if.orig

# aggregate sections
if.data <- if.data |> group_by(Sample_ID, Species, Subcondition, Age, Sex, Postmenopausal) |>
  dplyr::summarise(n_cells = sum(n_cells), Area = sum(Area)) |> 
  mutate(Density = n_cells / Area * 1000000) |>
  ungroup() |>
  filter(!(Species %in% c("Cyno", "Rhesus")))

if.data$Species <- factor(if.data$Species, levels=c(
  "Human", "Human Infant", "Pig", "Rat", "Mouse", 
  "Mearn's, Wild", "Southern, Wild", "Southern, Captive"
))

# stats
aov.if <- if.data |> filter(!(Species %in% c("Human Infant", "Mearn's, Wild", 
                                             "Southern, Wild", 
                                             "Southern, Captive"))) |> 
  anova_test(formula=formula("Density ~ Species * Sex + Age")) |> add_significance()
aov.if
write.csv(aov.if, file=file.path(out_dir, paste0("CD3perDRG_anova_result.csv")))

pwc <- if.data |> filter(!(Species %in% c("Human Infant", "Mearn's, Wild", 
                                          "Southern, Wild", 
                                          "Southern, Captive"))) |> 
  group_by(Sex) |>
  pairwise_t_test(formula = formula("Density ~ Species"))
pwc
write.csv(pwc, file=file.path(out_dir, paste0("IF_BySpecies_pwc_ttest_speciesxsex.csv")))

pwc <- if.data |> filter(!(Species %in% c("Human Infant", "Mearn's, Wild", 
                                          "Southern, Wild", 
                                          "Southern, Captive"))) |> 
  #group_by(Sex) |>
  pairwise_t_test(formula = formula("Density ~ Species"))
pwc
write.csv(pwc, file=file.path(out_dir, paste0("IF_BySpecies_pwc_tttest_species.csv")))
pwc <- pwc |> add_xy_position(x = "Species", step.increase = 0.01)

# shapiro for sex human
sh.sex <- if.data |> filter(Species == "Human") |>
  group_by(Sex) |> shapiro_test(Density)
sh.sex

# t test for sex human
t.if <- if.data |> filter(Species == "Human") |> 
  t_test(formula=formula("Density ~ Sex"))
t.if

# plots by species
if.data |> filter(!(Species %in% c("Human Infant", "Mearn's, Wild", 
                                   "Southern, Wild", 
                                   "Southern, Captive"))) |> 
  ggplot(aes(x=Species, y=Density, fill=Sex)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex, fill=Sex, colour=Subcondition), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_colour_manual(values=c("black","darkred"), na.value = "black") +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell density (cells/sqmm)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "IF_BySpecies"), w=4, h=4)

# grasshopper mouse stats
aov.if <- if.data |> filter(Species %in% c("Mearn's, Wild", 
                                             "Southern, Wild", 
                                             "Southern, Captive")) |> 
  anova_test(formula=formula("Density ~ Species")) |> add_significance()
aov.if
write.csv(aov.if, file=file.path(out_dir, paste0("CD3_grasshopper_anova_result.csv")))

pwc <- if.data |> filter(Species %in% c("Mearn's, Wild", 
                                        "Southern, Wild", 
                                        "Southern, Captive")) |>
  pairwise_t_test(formula = formula("Density ~ Species"))
pwc
write.csv(pwc, file=file.path(out_dir, paste0("CD3_Grasshopper_pwc_tttest_species.csv")))
pwc <- pwc |> add_xy_position(x = "Species", step.increase = 0.01)

# grasshopper mouse plots
if.data |> filter(Species %in% c("Mearn's, Wild", 
                                 "Southern, Wild", 
                                 "Southern, Captive")) |>
  ggplot(aes(x=Species, y=Density, fill=Species, label=Age)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell density (cells/sqmm)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45),
    legend.position = "none"
  )
saveThePlot(path=file.path(out_dir, "IF_Grasshopper"), w=2, h=4)

# plot differences between both mouse sites
if.data |> filter(Species %in% c("Mouse")) |> 
  ggplot(aes(x=Subcondition, y=Density, fill=Sex)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex, fill=Sex), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,10)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell density (cells/sqmm)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "IF_ByMouseSite"), w=4, h=4)

# plots by adult vs infant
if.data |> filter(Species %in% c("Human", "Human Infant")) |>
  ggplot(aes(x=Species, y=Density, fill=Species)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex), position=position_jitter(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell density (cells/sqmm)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )

saveThePlot(path=file.path(out_dir, "IF_BySpecies"), w=3.5, h=4)

# age correlation human
cor.data <- if.data |> filter(Species == "Human" & Sex == "F")
age.model <- lm(Density ~ Age, data = cor.data)
summary(age.model)
plot(age.model)
cor.data |> ggplot(aes(x=Age, y=Density)) +
  geom_point() +
  geom_smooth(method=lm, se=FALSE)

cor.test(cor.data$Age, cor.data$Density)

if.data |> filter(Species %in% c("Human", "Human Infant")) |> ggplot(aes(x = Age, y = Density)) +
  geom_point(aes(shape=Sex, color=Sex)) +
  geom_smooth(aes(color=Sex, fill=Sex), span = 1, level = 0.80) +
  scale_y_continuous(limits=c(0,100)) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_fill_manual(values=palette) +
  scale_colour_manual(values=palette) +
  theme_classic()
saveThePlot(path=file.path(out_dir, "IF_Age_80"), w=3.5, h=3.5)


#################### quantify T-cell clusters########################
# aggregate sections
cluster.data <- if.orig |> group_by(Sample_ID, Species, Age, Sex) |> 
  dplyr::summarise(Cluster_Density = mean(Cluster_Density)) |> 
  ungroup() |>
  filter(!(Species %in% c("Cyno", "Rhesus", "Mouse", "Pig", "Human Infant")))

cluster.data$Species <- factor(cluster.data$Species, levels=c(
  "Human"
))

# stats
# shapiro for cluster
sh.cluster <- cluster.data |> filter(Species == "Human") |>
  group_by(Sex) |> shapiro_test(Cluster_Density)
sh.cluster

# t test for sex human
t.cluster <- cluster.data |> filter(Species == "Human") |>
  t_test(formula=formula("Cluster_Density ~ Sex"))
t.cluster
write.csv(t.cluster, file=file.path(paste0("IF_Clusters_BySex_pairwise_t-test_result.csv")))

t.cluster <- t.cluster |> add_xy_position() # for p-value on graph

# wilcox for human

# plots by sex
cluster.data |> filter(!is.na(cluster.data$Cluster_Density)) |>
  ggplot(aes(x=Sex, y=Cluster_Density)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(aes(fill=Sex), geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex, fill=Sex), position=position_jitterdodge(0.25), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ T-cell aggregates (frequency/sqmm, min. 10 cells)") + 
  stat_pvalue_manual(t.cluster, label = "p", hide.ns = F, tip.length = 0.01) +
  theme_classic() + theme(axis.text.x = element_text(#face = "bold", 
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "IF_ClusterDensity_Sex"), w=2, h=3.5)

############ species

# stats
aov.if <- cluster.data |> #filter(Species != "Human Infant") |> # filter out infant
  anova_test(formula=formula("Cluster_10ormore ~ Species * Sex + Age")) |> add_significance()
aov.if
write.csv(anova, file=file.path(out_dir, "Cluster_anova_result.csv"))

pwc <- cluster.data |> filter(!(Species %in% c("Human Infant", "Pig"))) |> # filter out infant
  #group_by(Sex) |>
  pairwise_t_test(formula = formula("Cluster_10ormore ~ Sex"))
pwc
pwc <- pwc |> add_xy_position(x = "Sex", step.increase = 0.01)
write.csv(pwc, file=file.path(out_dir, "IF_Clusters_BySex_pairwise_anova_result.csv"))

# plots by species
cluster.data |> filter(Species != "Human Infant") |>
  ggplot(aes(x=Species, y=Density, fill=Sex)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex, fill=Sex), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell density (cells/sqmm)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
################ age

# age correlation human
cor.data <- cluster.data |> filter(Species == "Human")
age.model <- lm(Cluster_Density ~ Age, data = cor.data)
summary(age.model)
plot(age.model)
cor.data |> ggplot(aes(x=Age, y=Cluster_Density)) +
  geom_point() +
  geom_smooth(method=lm, se=FALSE)

cor.test(cor.data$Age, cor.data$Density)

cluster.data |> filter(Species %in% c("Human", "Human Infant")) |> ggplot(aes(x = Age, y = Cluster_Density)) +
  geom_point(aes(shape=Sex, color=Sex)) +
  geom_smooth(aes(color=Sex, fill=Sex), span = 1, level = 0.5) +
  theme_classic()
saveThePlot(path=file.path(out_dir, "IF_Cluster_Age"), w=3.5, h=3.5)