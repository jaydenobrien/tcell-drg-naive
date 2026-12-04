library(openxlsx)
library(ggplot2)
library(tidyverse)
library(rstatix)
library(ggpubr)

# Settings
base_dir <- file.path("resident")
data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

palette <- c("#A39FC9", "#94D0C0", "grey")

if.orig <- read.xlsx(file.path(data_dir, "resident_counts.xlsx"), sheet=1)

# aggregate sections
if.data <- if.orig
if.data <- if.data |> filter(Donor.ID != "DN0113 (Negative Control)") |>
  group_by(Donor.ID, Age, Sex) |>
  dplyr::summarise(CD3 = sum(`CD3+`), 
                   Area = sum(`Area.µm^2`),
                   CD69 = sum(`CD3+CD69+`),
                   CD45RO = sum(`CD3+CD69+CD45RO+`)
  ) |> 
  mutate(PC_CD69 = CD69 / CD3 * 100) |>
  mutate(PC_CD45RO = CD45RO / CD69 * 100) |>
  #mutate(PC_CD69_CD45RO = CD45RO / CD3 * 100) |>
  pivot_longer(cols = starts_with("PC"), names_to = "Cell", values_to = "PC") |>
  ungroup()

if.data$Cell <- factor(if.data$Cell, levels=c(
  "PC_CD69", "PC_CD45RO"
))


# Plot
if.data |>
  ggplot(aes(x=Cell, y=PC, fill=Cell)) + 
  geom_col(aes(y=100), position=position_dodge(0.9), colour="black", alpha=0) +
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=Sex), position=position_jitter(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "Expression Frequency (% of Parent)") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "Resident"), w=3.5, h=4)