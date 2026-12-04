library(openxlsx)
library(ggplot2)
library(tidyverse)
library(rstatix)

# Set directories
base_dir <- file.path("immune_flow")

data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

palette <- c("#f6d4ff", "#bffcff", "grey")

flow.data <- read.xlsx(file.path("immune_facs_data.xlsx"), sheet=1)
  
flow.data$Sex <- factor(flow.data$Sex, levels=c(
  "F", "M"
))

flow.data.orig <- flow.data # store data as is, in the event that the flow.data object is filtered for onward viz

# stats
measure <- "PC_CD3" # or CD3perDRG
if(measure == "CD3perDRG") {
  flow.data <- flow.data |> filter(`CD3perDRG` != 0)
}
aov.flow <- flow.data |> 
  anova_test(formula=formula(paste0(measure, " ~  Age + Sex"))) |> add_significance()
aov.flow
write.csv(aov.flow, file=file.path(out_dir, paste0(measure, "_anova_result.csv")))
t.flow <- flow.data |>
  t_test(formula=formula(paste0(measure, " ~ Sex"))) |> add_significance()
t.flow
write.csv(t.flow, file=file.path(out_dir, paste0(measure, "_ttest_result.csv")))


pwc <- flow.data |>
  pairwise_t_test(formula = formula(paste0(measure, " ~ Sex")))
pwc
pwc <- pwc |> add_xy_position(x = "Sex", step.increase = 0.01)
df <- apply(pwc,2,as.character)
write.csv(df, file=file.path(out_dir, paste0("Flow_Sex_pairwise_anova_result_", measure, ".csv")))


# plots by sex
flow.data |>
  ggplot(aes(x=Sex, y=.data[[measure]], fill=Sex)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex, fill=Sex), position=position_jitterdodge(0.3), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "CD3+ cell frequency (count per DRG)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, paste0("Flow_BySex_", measure)), w=2, h=3.5)

# age correlation
#cor.data <- flow.data |> filter(Species == "Human" & Sex == "F")
age.model <- lm(formula(paste0(measure, " ~ Age")), data = flow.data)
summary(age.model)
plot(age.model)
flow.data |> ggplot(aes(x=Age, y=.data[[measure]])) +
  geom_point() +
  geom_smooth(method=lm, se=FALSE)

cor.test(flow.data$Age, flow.data[[measure]])

flow.data |> ggplot(aes(x = Age, y = .data[[measure]])) +
  geom_point(aes(shape=Sex, color=Sex)) +
  scale_colour_manual(values=palette) +
  geom_smooth(aes(), span = 1, level = 0.5) +
  theme_classic()
saveThePlot(path=file.path(out_dir, paste0("Flow_Age_", measure)), w=3.5, h=3.5)


# compare # of CD11b to # of CD3
flow.data <- flow.data.orig # reset

flow.data <- flow.data |> filter(`CD3perDRG` != 0) |> 
  pivot_longer(cols=c("CD11bperDRG", "CD3perDRG"), 
               names_to = "Cell_Type", 
               values_to = "n")

t.flow <- flow.data |>
  t_test(formula=formula(paste0("n ~ Cell_Type"))) |> add_significance()
t.flow

flow.data |>
  ggplot(aes(x=Cell_Type, y=n, fill=Cell_Type)) + 
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Cell_Type, fill=Cell_Type), position=position_jitterdodge(0.3), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(breaks=c(0,50000,100000,150000,200000,250000)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "Cell frequency (count per DRG)") + 
  theme_classic() + theme(axis.text.x = element_text(#face = "bold", 
    hjust=1,
    angle = 45)
  )

saveThePlot(path=file.path(out_dir, paste0("Flow_Cell_Type_")), w=3, h=3.5)