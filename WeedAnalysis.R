## Author: David Kottelenberg
## Institute: Wageningen University & Research
## Last edited: 21-10-2025
## Summary: Analyses of 2022-2024 field experiments, biomass

rm(list = ls())

library(tidyverse)
library(readxl)
library(RColorBrewer)
library(lme4)
library(car)
library(scales)
library(caret)
library(gridExtra)
library(segmented)
library(lmtest)
library(stringr)
library(ggbeeswarm)
library(xtable)
library(ggpubr)
library(patchwork)

# Set directory
# setwd("")

sowingDate2022 <- as.Date("2022-04-19")
sowingDate2023 <- as.Date("2023-03-02")
sowingDate2024 <- as.Date("2023-04-12")

source("WSFWeedFunctions.R")

colourVector <- c(brewer.pal(n=8,"Set1"), "#FDC086")

modelColors <- c("Cereal" = colourVector[1],
                 "Legume" = colourVector[2],
                 "Weed" = colourVector[4],
                 "T" = colourVector[1],
                 "Triticale" = colourVector[1],
                 "F" = colourVector[2],
                 "Faba" = colourVector[2],
                 "TF" = colourVector[3],
                 "C" = colourVector[1],
                 "L" = colourVector[2],
                 "CL" = colourVector[3],
                 "TA" = colourVector[5],
                 "TM" = colourVector[9],
                 "FA" = colourVector[7],
                 "FM" =  colourVector[8],
                 "Intercrop" = colourVector[3],
                 "Sole cereal" = colourVector[1],
                 "Sole legume" = colourVector[2],
                 "Sole triticale" = colourVector[1],
                 "Sole faba" = colourVector[2],
                 "Sole weeds" = colourVector[4],
                 "Weed infested" = colourVector[8],
                 "Herbicide treated" = colourVector[7],
                 "W" = colourVector[4],
                 "Y" = colourVector[8],
                 "N" = colourVector[7],
                 "Arithmetic" = colourVector[1],
                 "Harmonic" = colourVector[3],
                 "Observed" = colourVector[2])

######################
##                  ##
## Experiment 2022  ##
##                  ##
######################

##
## First harvest
##

data2022_1 <- read_xlsx("WSF_2022_data.xlsx", sheet = "Biomass1", range = "A1:F77", col_names = TRUE) %>% 
  rename("TreatmentN" = "TreatmentN",
         "W" = "BiomassWeed") %>%
  arrange(Plot) %>% 
  mutate(Treatment = case_when(
    Treatment == "Barley" ~ "B",
    Treatment == "Rye" ~ "R",
    Treatment == "Triticale" ~ "T",
    Treatment == "Wheat" ~ "W",
    Treatment == "Pea" ~ "P",
    Treatment == "Lupine" ~ "L",
    Treatment == "Faba" ~ "F",
    Treatment == "Barley_Pea" ~ "1B:1P",
    Treatment == "Barley_Lupine" ~ "1B:1L",
    Treatment == "Barley_Faba" ~ "1B:1F",
    Treatment == "Rye_Pea" ~ "1R:1P",
    Treatment == "Rye_Lupine" ~ "1R:1L",
    Treatment == "Rye_Faba" ~ "1R:1F",
    Treatment == "Triticale_Pea" ~ "1T:1P",
    Treatment == "Triticale_Lupine" ~ "1T:1L",
    Treatment == "Triticale_Faba" ~ "1T:1F",
    Treatment == "Wheat_Pea" ~ "1W:1P",
    Treatment == "Wheat_Lupine" ~ "1W:1L",
    Treatment == "Wheat_Faba" ~ "1W:1F",
    TRUE ~ Treatment
  ))

##
## Second harvest
##

data2022_2 <- read_xlsx("WSF_2022_data.xlsx", sheet = "Biomass2", range = "A1:F77", col_names = TRUE) %>% 
  dplyr::select(Plot, Treatment, "TreatmentN", "Block", "Date", "BiomassWeed") %>% 
  rename("TreatmentN" = "TreatmentN",
         "WeedWW" = "BiomassWeed",
         "Time" = "Date") %>% 
  mutate(WeedWW = as.double(WeedWW)) %>% 
  dplyr::select(!Time) %>% 
  arrange(Plot) %>% 
  mutate(Treatment = case_when(
    Treatment == "Barley" ~ "B",
    Treatment == "Rye" ~ "R",
    Treatment == "Triticale" ~ "T",
    Treatment == "Wheat" ~ "W",
    Treatment == "Pea" ~ "P",
    Treatment == "Lupine" ~ "L",
    Treatment == "Faba" ~ "F",
    Treatment == "Barley_Pea" ~ "1B:1P",
    Treatment == "Barley_Lupine" ~ "1B:1L",
    Treatment == "Barley_Faba" ~ "1B:1F",
    Treatment == "Rye_Pea" ~ "1R:1P",
    Treatment == "Rye_Lupine" ~ "1R:1L",
    Treatment == "Rye_Faba" ~ "1R:1F",
    Treatment == "Triticale_Pea" ~ "1T:1P",
    Treatment == "Triticale_Lupine" ~ "1T:1L",
    Treatment == "Triticale_Faba" ~ "1T:1F",
    Treatment == "Wheat_Pea" ~ "1W:1P",
    Treatment == "Wheat_Lupine" ~ "1W:1L",
    Treatment == "Wheat_Faba" ~ "1W:1F",
    TRUE ~ Treatment
  ))

as.data.frame(data2022_2 %>% 
  group_by(Treatment) %>% 
  summarise(
    W = mean(WeedWW, na.rm = TRUE),
    .groups = "drop"
  ))

# Prepare 2022 combinations
combinations_2022 <- list(
  c("B", "1B:1P", "P"),
  c("B", "1B:1L", "L"),
  c("B", "1B:1F", "F"),
  c("R", "1R:1P", "P"),
  c("R", "1R:1L", "L"),
  c("R", "1R:1F", "F"),
  c("T", "1T:1P", "P"),
  c("T", "1T:1L", "L"),
  c("T", "1T:1F", "F"),
  c("W", "1W:1P", "P"),
  c("W", "1W:1L", "L"),
  c("W", "1W:1F", "F")
)

intercrop_names_2022 <- list(
  "1B:1P" = "Barley-pea",
  "1B:1L" = "Barley-lupine",
  "1B:1F" = "Barley-faba bean",
  "1R:1P" = "Rye-pea",
  "1R:1L" = "Rye-lupine",
  "1R:1F" = "Rye-faba bean",
  "1T:1P" = "Triticale-pea",
  "1T:1L" = "Triticale-lupine",
  "1T:1F" = "Triticale-faba bean",
  "1W:1P" = "Wheat-pea",
  "1W:1L" = "Wheat-lupine",
  "1W:1F" = "Wheat-faba bean"
)

get_crop_group_2022 <- function(t) {
  if (t %in% c("B", "R", "T", "W")) {
    return("Cereal")
  } else if (t %in% c("P", "L", "F")) {
    return("Legume")
  } else {
    return("Intercrop")
  }
}

make_combo_plot_2022 <- function(combo, data, modelColors, intercrop_names, cld_loc_add, ymax) {
  subset_data <- data %>%
    filter(Treatment %in% combo) %>%
    dplyr::select(Plot, Treatment, Block, W = WeedWW) %>%
    na.omit()
  
  # Add group info for coloring
  subset_data <- subset_data %>%
    mutate(Group = sapply(Treatment, get_crop_group_2022))

  # Calculate CLDs
  cld <- calcWeeds(subset_data)
  cld_letters <- cld %>% dplyr::select(Treatment, .group)
  
  # Calculate means and SDs
  treatment_levels <- c(combo[1], combo[2], combo[3])

  summary_data <- subset_data %>%
    group_by(Treatment, Group) %>%
    summarise(mean = mean(W), sd = sd(W), .groups = "drop") %>%
    left_join(cld_letters, by = "Treatment") %>%
    mutate(
      .group = gsub(" ", "", .group),  # remove spaces
      Treatment = factor(Treatment, levels = treatment_levels)  # enforce order
    )
  
  # Get subplot title from intercrop
  title <- intercrop_names[[combo[2]]]
  
  ggplot(summary_data, aes(x = Treatment, y = mean, fill = Group)) +
    geom_col(width = 0.7, color = "black") +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
    geom_text(aes(y = mean + sd + cld_loc_add, label = gsub(" ", "", .group)), size = 6) +
    scale_fill_manual(values = modelColors) +
    labs(x = NULL, y = bquote("Weed dry weight (g "~m^-2~")"), fill = "Crop type") +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1),
          legend.position = "bottom") +
    ggtitle(title) + 
    ylim(c(0, ymax))
}

######################
##                  ##
## Experiment 2023A ##
##                  ##
######################

##
## First harvest
##

data2023_A1 <- read_xlsx("WSF_2023_data.xlsx", 
    sheet = "BiomassA1", 
    range = "A1:F41", 
    col_names = TRUE) %>% 
  rename(Date = HarvestDate) %>% 
  dplyr::select(Plot, Treatment, Block, Date, WeedBiomass) %>% 
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023)) %>%
  rename(W = WeedBiomass) %>% 
  mutate(W = as.numeric(W)) %>% 
  dplyr::select(-Date) %>% 
  arrange(Time, Plot) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    TRUE ~ Treatment
  ))

##
## Second harvest
##

data2023_A2 <- read_xlsx("WSF_2023_data.xlsx", sheet = "BiomassA2", range = "A1:F41", col_names = TRUE) %>% 
  rename(Date = HarvestDate) %>% 
  dplyr::select(Plot, Treatment, Block, Date, WeedBiomass) %>% 
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023)) %>%
  rename(W = WeedBiomass) %>% 
  mutate(W = as.numeric(W)) %>% 
  dplyr::select(-c(Date)) %>% 
  arrange(Time, Plot) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    TRUE ~ Treatment
  ))

as.data.frame(data2023_A2 %>% 
  group_by(Treatment) %>% 
  summarise(
    W = mean(W, na.rm = TRUE),
    .groups = "drop"
  ))

##
## Third harvest
##

data2023_A3 <- read_xlsx("WSF_2023_data.xlsx", sheet = "FinalHarvestA", range = "A1:F41", col_names = TRUE) %>%
  dplyr::select(-TreatmentN) %>% 
 arrange(Plot) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>% 
  rename(W = WeedBiomass) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    TRUE ~ Treatment
  ))

######################
##                  ##
## Experiment 2023B ##
##                  ##
######################

##
## First harvest
##

# Read data
data2023_B1 <- read_xlsx("WSF_2023_data.xlsx", sheet = "BiomassB1", range = "A1:F45", col_names = TRUE) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>% 
  rename(W = WeedBiomass) %>%  
  arrange(Plot) %>% 
  filter(!Treatment %in% c("T-25", "1T:1F-25", "TF-M-25", "F-25")) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    Treatment == "TF-M-375" ~ "1T:1F-M-375",
    TRUE ~ Treatment
  ))

##
## Second harvest
##

data2023_B2 <- read_xlsx("WSF_2023_data.xlsx", sheet = "BiomassB2", range = "A1:F45", col_names = TRUE) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>% 
  rename(W = WeedBiomass) %>%  
  arrange(Plot) %>% 
  filter(!Treatment %in% c("T-25", "1T:1F-25", "TF-M-25", "F-25")) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    Treatment == "TF-M-375" ~ "1T:1F-M-375",
    TRUE ~ Treatment
  ))

as.data.frame(data2023_B2 %>% 
  group_by(Treatment) %>% 
  summarise(
    W = mean(W, na.rm = TRUE),
    .groups = "drop"
  ))

##
## Third harvest
##

data2023_B3 <- read_xlsx("WSF_2023_data.xlsx", sheet = "FinalHarvestB", range = "A1:F45", col_names = TRUE) %>%
  dplyr::select(-TreatmentN) %>% 
  arrange(Plot) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>% 
  rename(W = WeedBiomass) %>% 
  filter(!Treatment %in% c("T-25", "1T:1F-25", "TF-M-25", "F-25")) %>% 
  mutate(Treatment = case_when(
    Treatment == "TF-M" ~ "1T:1F-M",
    Treatment == "TF-M-375" ~ "1T:1F-M-375",
    TRUE ~ Treatment
  ))

######################
##                  ##
## Experiment 2024  ##
##                  ##
######################

##
## First harvest
##

data2024_1 <- read_xlsx("WSF_2024_data.xlsx", sheet = "Biomass1", range = "A1:E21", col_names = TRUE) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>%
  rename(W = WeedBiomass) %>% 
  arrange(Plot)

##
## Second harvest
##

data2024_2 <- read_xlsx("WSF_2024_data.xlsx", sheet = "Biomass2", range = "A1:E21", col_names = TRUE) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>%
  rename(W = WeedBiomass) %>% 
  arrange(Plot)

as.data.frame(data2024_2 %>% 
  group_by(Treatment) %>% 
  summarise(
    W = mean(W, na.rm = TRUE),
    .groups = "drop"
  ))

##
## Third harvest
##

# Read data
data2024_3 <- read_xlsx("WSF_2024_data.xlsx", sheet = "FinalHarvest", range = "A1:E21", col_names = TRUE) %>%
  arrange(Plot) %>% 
  dplyr::select(Plot, Treatment, Block, WeedBiomass) %>% 
  rename(W = WeedBiomass)

##################################
########## Weed Biomass ##########
##################################

#
# First harvest
#

# 2022
data2022_1_2 <- data2022_1 %>% 
  mutate(WeedWW = W)

plots_2022_1 <- lapply(combinations_2022, make_combo_plot_2022,
                data = data2022_1_2,
                modelColors = modelColors,
                intercrop_names = intercrop_names_2022,
                cld_loc_add = 1,
                ymax = 4)

plot_weeds_2022_1 <- wrap_plots(plots_2022_1, ncol = 3, guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom")

plot_weeds_2022_1

# Create single plot, to avoid repetition
data2022_1WeedsGroup <- data2022_1 %>%
  mutate(Group = case_when(
    Treatment %in% c("R", "B", "T", "W") ~ "Cereal",
    Treatment %in% c("F", "L", "P") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

weedCLD2022_1 <- calcWeeds(na.omit(data2022_1WeedsGroup))

weed_summary <- data2022_1WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("R", "B", "T", "W", "P", "L", "F", "1R:1P", "1R:1L", "1R:1F", "1B:1P", "1B:1L", "1B:1F", "1T:1P", "1T:1L", "1T:1F", "1W:1P", "1W:1L", "1W:1F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

plotWeeds2022_1_single <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  annotate("text", x = 9.5, y = max(weed_summary$mean + weed_summary$sd) + 0.1, 
           label = "P = 0.814", size = 10) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2022_1_single

# 2023A
data2023_A1WeedsGroup <- data2023_A1 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T+") ~ "Cereal",
    Treatment %in% c("F", "F+") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

weedCLD2023_A1 <- calcWeeds(na.omit(data2023_A1WeedsGroup))

weed_summary <- data2023_A1WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("T+", "T", "3T:1F", "1T:1F", "1T:1F-M", "1T:3F", "F+", "F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

plotWeeds2023_A1 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type",
    subtitle = "2023-SP"
  ) +
  annotate("text", x = 4.5, y = max(weed_summary$mean + weed_summary$sd) + 0.1, 
           label = "P = 0.347", size = 10) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_A1

# 2023B
data2023_B1WeedsGroup <- data2023_B1 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T-375") ~ "Cereal",
    Treatment %in% c("F", "F-375") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

weedCLD2023_B1 <- calcWeeds(na.omit(data2023_B1WeedsGroup))

weed_summary <- data2023_B1WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("T", "T-375", "1T:1F", "1T:1F-M", "1T:1F-375", "1T:1F-M-375", "F", "F-375")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

plotWeeds2023_B1 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type",
    subtitle = "2023-RD"
  ) +
  annotate("text", x = 4.5, y = max(weed_summary$mean + weed_summary$sd) + 0.1, 
           label = "P = 0.066", size = 10) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_B1

# Combine 2023
(
plot_weeds_2023_1 <- plotWeeds2023_A1 + plotWeeds2023_B1 +
  plot_layout(ncol = 2, axis_titles = "collect", guides = "collect") +
  plot_annotation(tag_levels = "a")
)

# 2024
data2024_1WeedsGroup <- data2024_1 %>%
  mutate(Group = case_when(
    Treatment %in% c("T") ~ "Cereal",
    Treatment %in% c("F") ~ "Legume",
    TRUE ~ "Intercrop"
  )) %>% 
  filter(Treatment != "W")

weedCLD2024_1 <- calcWeeds(na.omit(data2024_1WeedsGroup))

weed_summary <- data2024_1WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("T", "1T:1F""F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

plotWeeds2024_1 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  annotate("text", x = 2, y = max(weed_summary$mean + weed_summary$sd) + 0.1, 
           label = "P = 0.280", size = 10) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2024_1

# 1T:1F all years
treatment_order <- c("T", "1T:1F", "F")
treatment_labels <- c("T" = "T", "1T:1F" = "1T:1F", "F" = "F")

make_one_plot <- function(data, year_label, p_value = NULL) {
  filtered <- data %>%
    filter(Treatment %in% treatment_order) %>%
    mutate(Treatment = factor(Treatment, levels = treatment_order))

  if (!"Group" %in% colnames(filtered)) {
    filtered <- filtered %>%
      mutate(Group = case_when(
        Treatment == "T" ~ "Cereal",
        Treatment == "F" ~ "Legume",
        TRUE ~ "Intercrop"
      ))
  }

  summary_data <- filtered %>%
    group_by(Treatment, Group) %>%
    summarise(mean = mean(W, na.rm = TRUE),
              sd = sd(W, na.rm = TRUE),
              .groups = "drop")

  p <- ggplot(summary_data, aes(x = Treatment, y = mean, fill = Group)) +
    geom_col(color = "black", width = 0.7) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
    labs(x = "", y = bquote("Weed dry weight (g "~m^-2~")"), fill = "Crop type") +
    scale_x_discrete(labels = treatment_labels) +
    scale_fill_manual(values = modelColors) +
    theme_classic(base_size = 24) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      legend.position = "none"
    ) +
    ggtitle(year_label)

  if (!is.null(p_value)) {
    p <- p +
      annotate("text", x = 2, y = max(summary_data$mean + summary_data$sd, na.rm = TRUE) + 0.1,
               label = paste("P =", p_value), size = 7)
  }

  return(p)
}

p1 <- make_one_plot(data2022_1, "2022", "0.347")
p2 <- make_one_plot(data2023_A1, "2023-SP", "0.347")
p3 <- make_one_plot(data2023_B1, "2023-RD", "0.066")
p4 <- make_one_plot(data2024_1 %>% filter(Treatment != "W"), "2024", "0.280")

plot_1T1F_all_years_1 <- p1 + p2 + p3 + p4 +
  plot_layout(nrow = 2, ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")

plot_1T1F_all_years_1

#
# Second harvest
#

# 2022
plots_2022_2 <- lapply(combinations_2022, make_combo_plot_2022,
                data = data2022_2,
                modelColors = modelColors,
                intercrop_names = intercrop_names_2022,
                cld_loc_add = 100,
                ymax = 625)

plot_weeds_2022_2 <- wrap_plots(plots_2022_2, ncol = 3, guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom")

plot_weeds_2022_2

# Create single plot, to avoid repetition
data2022_2WeedsGroup <- data2022_2 %>%
  mutate(Group = case_when(
    Treatment %in% c("R", "B", "T", "W") ~ "Cereal",
    Treatment %in% c("F", "L", "P") ~ "Legume",
    TRUE ~ "Intercrop"
  )) %>% 
  rename(W = WeedWW)

weedCLD2022_2 <- calcWeeds(na.omit(data2022_2WeedsGroup), FALSE)

weed_summary <- data2022_2WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("R", "B", "T", "W", "P", "L", "F", "1R:1P", "1R:1L", "1R:1F", "1B:1P", "1B:1L", "1B:1F", "1T:1P", "1T:1L", "1T:1F", "1W:1P", "1W:1L", "1W:1F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2022_2 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group)) 

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

plotWeeds2022_2_single <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 20, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2022_2_single


# 2023A
data2023_A2WeedsGroup <- data2023_A2 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T+") ~ "Cereal",
    Treatment %in% c("F", "F+") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

weedCLD2023_A2 <- calcWeeds(na.omit(data2023_A2WeedsGroup), FALSE)

weed_summary <- data2023_A2WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("T+", "T", "3T:1F", "1T:1F", "1T:1F-M", "1T:3F", "F+", "F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2023_A2 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group)) 

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

plotWeeds2023_A2 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 5, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type",
    subtitle = "2023-SP"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_A2

# 2023B
data2023_B2WeedsGroup <- data2023_B2 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T-375") ~ "Cereal",
    Treatment %in% c("F", "F-375") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

weedCLD2023_B2 <- calcWeeds(na.omit(data2023_B2WeedsGroup), FALSE)

weed_summary <- data2023_B2WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop",
    subtitle = "2023-RD"
  )

treatment_order <- c("T", "T-375", "1T:1F", "1T:1F-M", "1T:1F-375", "1T:1F-M-375", "F", "F-375")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2023_B2 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group))

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

# Plot with geom_text instead of fixed annotate
plotWeeds2023_B2 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 5, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_B2

# Combine 2023
(
plot_weeds_2023_2 <- plotWeeds2023_A2 + plotWeeds2023_B2 +
  plot_layout(ncol = 2, axis_titles = "collect", guides = "collect") +
  plot_annotation(tag_levels = "a")
)

# 2024
data2024_2WeedsGroup <- data2024_2 %>%
  mutate(Group = case_when(
    Treatment %in% c("T") ~ "Cereal",
    Treatment %in% c("F") ~ "Legume",
    TRUE ~ "Intercrop"
  )) %>% 
  filter(Treatment != "W")

weedCLD2024_2 <- calcWeeds(na.omit(data2024_2WeedsGroup), FALSE)

weed_summary <- data2024_2WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

treatment_order <- c("T", "1T:1F", "F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2024_2 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group)) 

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

plotWeeds2024_2 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 10, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2024_2

# 1T:1F all years
make_cld_trio_plot <- function(data, cld, year_label, cld_loc_add) {
  treatment_order <- c("T", "1T:1F", "F")
  df <- data %>%
    filter(Treatment %in% treatment_order) %>%
    mutate(
      Treatment = factor(Treatment, levels = treatment_order),
      Group = case_when(
        Treatment == "T"    ~ "Cereal",
        Treatment == "F"    ~ "Legume",
        TRUE                ~ "Intercrop"
      )
    )
  summ <- df %>%
    group_by(Treatment, Group) %>%
    summarise(mean = mean(W, na.rm = TRUE),
              sd   = sd(W,   na.rm = TRUE),
              .groups = "drop")
  letters <- cld %>%
    dplyr::select(Treatment, .group) %>%
    mutate(.group = gsub(" ", "", .group))
  summ <- left_join(summ, letters, by = "Treatment")
  
  ggplot(summ, aes(x = Treatment, y = mean, fill = Group)) +
    geom_col(color = "black", width = 0.7) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
    geom_text(aes(y = mean + sd + cld_loc_add, label = gsub(" ", "", .group)), size = 6) +
    scale_fill_manual(values = modelColors) +
    labs(x = NULL,
         y = bquote("Weed dry weight (g "~m^-2~")"), fill = "Crop type",
         subtitle = year_label) +
    theme_classic(base_size = 24) +
    theme(axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "none",
      plot.subtitle      = element_text(hjust = 0.5))
}

weedCLD2022_2 <- tibble(
  Treatment = factor(c("T", "1T:1F", "F"),
                     levels = c("T", "1T:1F", "F")),
  .group     = c("a", "a", "b")
)
weedCLD2023_A2 <- tibble(
  Treatment = factor(c("T", "1T:1F", "F"),
                     levels = c("T", "1T:1F", "F")),
  .group     = c("a", "a", "b")
)
weedCLD2023_B2 <- tibble(
  Treatment = factor(c("T", "1T:1F", "F"),
                     levels = c("T", "1T:1F", "F")),
  .group     = c("a", "a", "b")
)
weedCLD2024_2 <- tibble(
  Treatment = factor(c("T", "1T:1F", "F"),
                     levels = c("T", "1T:1F", "F")),
  .group     = c("a", "a", "b")
)

p2022 <- make_cld_trio_plot(data2022_2 %>% mutate(W = WeedWW),    weedCLD2022_2, "2022", 100)
p23A  <- make_cld_trio_plot(data2023_A2,   weedCLD2023_A2, "2023-SP", 25)
p23B  <- make_cld_trio_plot(data2023_B2,   weedCLD2023_B2, "2023-RD", 15)
p2024 <- make_cld_trio_plot(data2024_2 %>% filter(Treatment != "W"),
                                            weedCLD2024_2, "2024", 35)

plot_1T1F_all_years_2 <- 
  p2022 + labs(y = bquote(" Weed dry weight (g "~m^-2~") ")) +
  p23A + labs(y = "") +
  p23B + labs(y = bquote("Weed dry weight (g "~m^-2~")")) +
  p2024 + labs(y = "") +
  plot_layout(guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "right")

plot_1T1F_all_years_2

#
# Third harvest
#

# 2023A
data2023_A3WeedsGroup <- data2023_A3 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T+") ~ "Cereal",
    Treatment %in% c("F", "F+") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

# Calculate weed CLD for optional annotation
weedCLD2023_A3 <- calcWeeds(na.omit(data2023_A3WeedsGroup), FALSE)

# Compute means and SDs
weed_summary <- data2023_A3WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

# Set plotting order
treatment_order <- c("T+", "T", "3T:1F", "1T:1F", "1T:1F-M", "1T:3F", "F+", "F")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2023_A3 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group))  # Remove any white space

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

# Plot with geom_text instead of fixed annotate
plotWeeds2023_A3 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 20, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_A3

# 2023B
data2023_B3WeedsGroup <- data2023_B3 %>%
  mutate(Group = case_when(
    Treatment %in% c("T", "T-375") ~ "Cereal",
    Treatment %in% c("F", "F-375") ~ "Legume",
    TRUE ~ "Intercrop"
  ))

# Calculate weed CLD for optional annotation
weedCLD2023_B3 <- calcWeeds(na.omit(data2023_B3WeedsGroup), FALSE)

# Compute means and SDs
weed_summary <- data2023_B3WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

# Set plotting order
treatment_order <- c("T", "T-375", "1T:1F", "1T:1F-M", "1T:1F-375", "1T:1F-M-375", "F", "F-375")
weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

cld_letters <- weedCLD2023_B3 %>%
  dplyr::select(Treatment, .group) %>%
  mutate(.group = gsub(" ", "", .group))  # Remove any white space

weed_summary <- weed_summary %>%
  left_join(cld_letters, by = "Treatment")

# Plot with geom_text instead of fixed annotate
plotWeeds2023_B3 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  geom_text(aes(y = mean + sd + 20, label = gsub(" ", "", .group)), size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2023_B3

# Combine 2023
(
plot_weeds_2023_3 <- plotWeeds2023_A3 + plotWeeds2023_B3 +
  plot_layout(ncol = 2, axis_titles = "collect", guides = "collect") +
  plot_annotation(tag_levels = "a")
)

# 2024
data2024_3WeedsGroup <- data2024_3 %>%
  mutate(Group = case_when(
    Treatment %in% c("T") ~ "Cereal",
    Treatment %in% c("F") ~ "Legume",
    TRUE ~ "Intercrop"
  )) %>% 
  filter(Treatment != "W")

# Calculate weed CLD for optional annotation
weedCLD2024_3 <- calcWeeds(na.omit(data2024_3WeedsGroup), FALSE)

# Compute means and SDs
weed_summary <- data2024_3WeedsGroup %>%
  group_by(Treatment, Group) %>%
  summarise(
    mean = mean(W, na.rm = TRUE),
    sd = sd(W, na.rm = TRUE),
    .groups = "drop"
  )

# Set plotting order
treatment_order <- c("T", "1T:1F", "F")

weed_summary <- weed_summary %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order))

# Plot with geom_text instead of fixed annotate
plotWeeds2024_3 <- ggplot(weed_summary, aes(x = Treatment, y = mean, fill = Group)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3, size = 1.2) +
  annotate("text", x = 2, y = 325, label = "P = 0.052", size = 10) +  
  labs(
    x = "", 
    y = bquote("Weed dry weight (g "~m^-2~")"),
    fill = "Crop type"
  ) +
  scale_fill_manual(values = modelColors) +
  theme_classic(base_size = 30) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

plotWeeds2024_3

#######################################
########## Prediction models ##########
#######################################

#
# Second harvest
#

# 2022
make_pred_intercrop_plot <- function(combo, longDF, modelColors, intercrop_names) {
  icode <- combo[2]
  title_full <- intercrop_names[[icode]]
  
  df_sub <- longDF %>%
    filter(Treatment == icode) %>%
    mutate(Type = factor(Type, levels = c("Arithmetic","Harmonic","Observed")))
  
  summ <- df_sub %>%
    group_by(Block, Type) %>%
    summarise(value = mean(WeedBiomass), .groups="drop") %>%
    group_by(Type) %>%
    summarise(
      mean = mean(value),
      sd   = sd(value),
      .groups = "drop"
    )
  
  mod  <- lmer(WeedBiomass ~ Type + (1|Block), data = df_sub)
  em   <- emmeans(mod, pairwise~Type, adjust="tukey")
  cld  <- cld(em$emmeans, Letters=letters, decreasing=TRUE) %>%
          as_tibble() %>%
          dplyr::select(Type, .group) %>%
          mutate(.group = gsub(" ", "", .group))
  
  summ <- left_join(summ, cld, by="Type")
  
  ggplot(summ, aes(x=Type, y=mean, fill=Type)) +
    geom_col(color="black", width=0.7) +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=0.2, size = 1.2) +
    geom_text(aes(y=mean+sd+75, label=.group), size=5) +
    scale_fill_manual(values = modelColors) +
    labs(
      x        = NULL,
      y        = bquote("Weed biomass (g "~m^-2~")"),
      subtitle = title_full
    ) +
    theme_classic(base_size=14) +
    theme(
      axis.text.x     = element_text(angle=45, hjust=1),
      legend.position = "none"
    )
}
predWeeds2022_2 <- predictWeeds(data2022_2 %>% mutate(W = WeedWW))
predWeeds2022Long_2 <- predWeeds2022_2[[1]] %>% 
  pivot_longer(cols = c("W", "Arithmetic", "Harmonic"), names_to = "Type", values_to = "WeedBiomass")

newType <- sapply(predWeeds2022Long_2$Type, function(t)ifelse(t == "W", "Observed", t))

predWeeds2022Long_2 <- mutate(predWeeds2022Long_2, Type = newType) %>% 
  mutate(Type = factor(Type, levels = c("Observed", "Arithmetic", "Harmonic")))

plots_pred_2022_2 <- lapply(
  combinations_2022,
  make_pred_intercrop_plot,
  longDF         = predWeeds2022Long_2,
  modelColors    = modelColors,
  intercrop_names = intercrop_names_2022 
)

plot_pred_grid_2022_2 <- wrap_plots(plots_pred_2022_2, ncol=3) +
  plot_layout(guides="collect", axis_titles="collect") &
  theme(legend.position="bottom")

plot_pred_grid_2022_2

# 2022 per cereal
pred_weeds_2022_2_long <- predWeeds2022_2[[1]] %>% 
  rename(Observed = W) %>%
  pivot_longer(
    cols = c("Observed", "Arithmetic", "Harmonic"),
    names_to = "Type",
    values_to = "WeedBiomass"
  ) %>% 
  mutate(Type = factor(Type, levels = c("Arithmetic", "Harmonic", "Observed"))) %>% 
  mutate(Cereal = case_when(
    grepl("B", Treatment) ~ "Barley",
    grepl("R", Treatment) ~ "Rye",
    grepl("T", Treatment) ~ "Triticale",
    grepl("W", Treatment) ~ "Wheat"
  ))

pred_summary_2022_2 <- pred_weeds_2022_2_long %>%
  group_by(Cereal, Type) %>%
  summarise(
    mean = mean(WeedBiomass, na.rm = TRUE),
    sd   = sd(  WeedBiomass, na.rm = TRUE),
    .groups = "drop"
  )

annotations <- data.frame(
  Cereal = rep(c("Barley", "Rye", "Triticale", "Wheat"), each = 3),
  x = rep(1:3, times = 4),
  y = c(300, 175, 250, 300, 150, 150, 320, 185, 180, 375, 360, 375),
  label = c("a", "b", "b", "a", "b", "b", "a", "b", "b", "a", "a", "a")
)

plot_pred_bar_2022_2 <- ggplot(pred_summary_2022_2,
                               aes(x = Type, y = mean, fill = Type)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, size = 1.2) +
  scale_fill_manual(values = modelColors) +
  labs(
    title    = NULL,
    subtitle = "",
    x        = NULL,
    y        = bquote("Weed dry weight (g "~m^-2~")")
  ) +
  facet_wrap(~ Cereal) +
  geom_text(
    data = annotations,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 10
  ) +
  theme_classic(base_size = 30) +
  theme(
    plot.subtitle      = element_text(hjust = -0.03, face = "bold"),
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position    = "none",
    panel.spacing      = unit(1, "lines")
  )

plot_pred_bar_2022_2

# 2023A
predWeeds2023_A2 <- predictWeeds(data2023_A2)
pred_weeds_2023_A2_long <- predWeeds2023_A2[[1]] %>% 
  rename(Observed = W) %>%
  pivot_longer(
    cols = c("Observed", "Arithmetic", "Harmonic"),
    names_to = "Type",
    values_to = "WeedBiomass"
  ) %>% 
  mutate(Type = factor(Type, levels = c("Arithmetic", "Harmonic", "Observed")))

  
pred_summary_2023A_2 <- pred_weeds_2023_A2_long %>%
  group_by(Type, Treatment) %>%
  summarise(
    mean = mean(WeedBiomass, na.rm = TRUE),
    sd   = sd(  WeedBiomass, na.rm = TRUE),
    .groups = "drop"
  )

annotations <- data.frame(
  Treatment = rep(c("1T:1F", "1T:1F-M", "1T:3F", "3T:1F"), each = 3),
  x = rep(1:3, times = 4),
  y = c(73, 44, 42, 72, 43, 33, 94, 59, 49, 50, 37, 25),
  label = c("a", "b", "b", "a", "b", "b", "a", "b", "b", "a", "b", "b")
)

plot_pred_bar_2023A_2 <- ggplot(pred_summary_2023A_2,
                               aes(x = Type, y = mean, fill = Type)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, size = 1.2) +
  scale_fill_manual(values = modelColors) +
  labs(
    title    = NULL,
    subtitle = "",
    x        = NULL,
    y        = bquote("Weed dry weight (g "~m^-2~")")
  ) +
  facet_wrap(~ Treatment) +
  geom_text(
    data = annotations,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 10
  ) +
  theme_classic(base_size = 30) +
  theme(
    plot.subtitle      = element_text(hjust = -0.03, face = "bold"),
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position    = "none",
    panel.spacing      = unit(1, "lines")
  )

plot_pred_bar_2023A_2

# 2023B
predWeeds2023_B2 <- predictWeeds(data2023_B2)
pred_weeds_2023_B2_long <- predWeeds2023_B2[[1]] %>% 
  rename(Observed = W) %>%
  pivot_longer(
    cols = c("Observed", "Arithmetic", "Harmonic"),
    names_to = "Type",
    values_to = "WeedBiomass"
  ) %>% 
  mutate(Type = factor(Type, levels = c("Arithmetic", "Harmonic", "Observed")))

  
pred_summary_2023B_2 <- pred_weeds_2023_B2_long %>%
  group_by(Type, Treatment) %>%
  summarise(
    mean = mean(WeedBiomass, na.rm = TRUE),
    sd   = sd(  WeedBiomass, na.rm = TRUE),
    .groups = "drop"
  )

annotations <- data.frame(
  Treatment = rep(c("1T:1F", "1T:1F-M", "1T:1F-375", "1T:1F-M-375"), each = 3),
  x = rep(1:3, times = 4),
  y = c(42, 25, 26, 42, 25, 37, 68, 45, 57, 69, 48, 49),
  label = c("a", "b", "b", "a", "b", "b", "a", "a", "a", "a", "b", "b")
)

plot_pred_bar_2023B_2 <- ggplot(pred_summary_2023B_2,
                               aes(x = Type, y = mean, fill = Type)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, size = 1.2) +
  scale_fill_manual(values = modelColors) +
  labs(
    title    = NULL,
    subtitle = "",
    x        = NULL,
    y        = bquote("Weed dry weight (g "~m^-2~")")
  ) +
  facet_wrap(~ Treatment) +
  geom_text(
    data = annotations,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 10
  ) +
  theme_classic(base_size = 30) +
  theme(
    plot.subtitle      = element_text(hjust = -0.03, face = "bold"),
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position    = "none",
    panel.spacing      = unit(1, "lines")
  )

plot_pred_bar_2023B_2

# 2024
predWeeds2024_2 <- predictWeeds(data2024_2)
pred_weeds_2024_2_long <- predWeeds2024_2[[1]] %>% 
  rename(Observed = W) %>%
  pivot_longer(
    cols = c("Observed", "Arithmetic", "Harmonic"),
    names_to = "Type",
    values_to = "WeedBiomass"
  ) %>% 
  mutate(Type = factor(Type, levels = c("Arithmetic", "Harmonic", "Observed")))

  
pred_summary_2024_2 <- pred_weeds_2024_2_long %>%
  group_by(Type, Treatment) %>%
  summarise(
    mean = mean(WeedBiomass, na.rm = TRUE),
    sd   = sd(  WeedBiomass, na.rm = TRUE),
    .groups = "drop"
  )

annotations <- data.frame(
  Treatment = rep(c("1T:1F"), each = 3),
  x = rep(1:3, times = 1),
  y = c(120, 105, 88),
  label = c("a", "ab", "b")
)

plot_pred_bar_2024_2 <- ggplot(pred_summary_2024_2,
                               aes(x = Type, y = mean, fill = Type)) +
  geom_col(color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, size = 1.2) +
  scale_fill_manual(values = modelColors) +
  labs(
    title    = NULL,
    subtitle = "",
    x        = NULL,
    y        = bquote("Weed dry weight (g "~m^-2~")")
  ) +
  facet_wrap(~ Treatment) +
  geom_text(
    data = annotations,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 10
  ) +
  theme_classic(base_size = 30) +
  theme(
    plot.subtitle      = element_text(hjust = -0.03, face = "bold"),
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position    = "none",
    panel.spacing      = unit(1, "lines")
  )

plot_pred_bar_2024_2

# 1T:1F all years
predWeeds2022Long_3 <- predWeeds2022Long_2 %>% 
  group_by(Treatment, Type) %>% 
  summarise(
    mean = mean(WeedBiomass, na.rm = TRUE),
    sd = sd(WeedBiomass, na.rm = TRUE),
    .groups = "drop"
  ) %>% 
  dplyr::select(Type, Treatment, mean, sd)

pred_all <- bind_rows(
  predWeeds2022Long_3 %>% mutate(Year = "2022"),
  pred_summary_2023A_2 %>% mutate(Year = "2023-SP"),
  pred_summary_2023B_2 %>% mutate(Year = "2023-RD"),
  pred_summary_2024_2 %>% mutate(Year = "2024")
) %>% 
  mutate(Type = factor(Type, levels = c("Arithmetic", "Harmonic", "Observed"))) %>% 
  mutate(Year = factor(Year, levels = c("2022", "2023-SP", "2023-RD", "2024")))

pred_1T1F <- pred_all %>%
  filter(Treatment == "1T:1F")

annotation <- tribble(
  ~Year,     ~x, ~y,   ~label,
  "2022",     1, 350,  "a",
  "2022",     2, 175,  "b",
  "2022",     3, 205,  "b",
  "2023-SP",  1,  68,  "a",
  "2023-SP",  2,  39,  "b",
  "2023-SP",  3,  37,  "b",
  "2023-RD",  1,  37,  "a",
  "2023-RD",  2,  20,  "b",
  "2023-RD",  3,  21,  "b",
  "2024",     1, 120,  "a",
  "2024",     2, 105,  "ab",
  "2024",     3,  88,  "b"
) %>% 
  mutate(Year = factor(Year, levels = c("2022", "2023-SP", "2023-RD", "2024")))
  
pred_2022     <- pred_1T1F %>% filter(Year == "2022")
pred_2023SP   <- pred_1T1F %>% filter(Year == "2023-SP")
pred_2023RD   <- pred_1T1F %>% filter(Year == "2023-RD")
pred_2024     <- pred_1T1F %>% filter(Year == "2024")

ann_2022      <- annotation %>% filter(Year == "2022")
ann_2023SP    <- annotation %>% filter(Year == "2023-SP")
ann_2023RD    <- annotation %>% filter(Year == "2023-RD")
ann_2024      <- annotation %>% filter(Year == "2024")

# A function to generate a single bar plot for a given year
make_barplot <- function(data, ann, year_label) {
  ggplot(data, aes(x = Type, y = mean, fill = Type)) +
    geom_col(color = "black", width = 0.7) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  width = 0.2, size = 1.2) +
    geom_text(data = ann, aes(x = x, y = y, label = label),
              inherit.aes = FALSE, size = 6) +
    scale_fill_manual(values = modelColors) +
    labs(
      subtitle = year_label,
      x = NULL,
      y = bquote("Weed dry weight (g "~m^-2~")")
    ) +
    theme_classic(base_size = 20) +
    theme(
      axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1),
      legend.position = "none",
      plot.subtitle      = element_text(hjust = 0.5)
    )
}

# Generate each subplot
p2022    <- make_barplot(pred_2022, ann_2022, "2022")
p2023SP  <- make_barplot(pred_2023SP, ann_2023SP, "2023-SP")
p2023RD  <- make_barplot(pred_2023RD, ann_2023RD, "2023-RD")
p2024    <- make_barplot(pred_2024, ann_2024, "2024")

# Combine using patchwork
plot_pred_1t1f <- 
  p2022 + labs(y = bquote(" Weed dry weight (g "~m^-2~") ")) +
  p2023SP + labs(y = "") +
  p2023RD + labs(y = bquote("Weed dry weight (g "~m^-2~")")) +
  p2024 + labs(y = "") +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a")

plot_pred_1t1f


# Combine prediction plots of 2023A and B
plot_pred_bar_2023_2 <- plot_pred_bar_2023A_2 + plot_pred_bar_2023B_2 +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") + 
  plot_annotation(tag_levels = "a")

# Combine third harvest weed biomass plots
plot_weeds_third_harvest_2023_2024 <- 
  plotWeeds2023_A3 + labs(subtitle = "2023-SP") + theme(plot.subtitle = element_text(hjust = 0.5)) +
  plotWeeds2023_B3 + labs(y = "", subtitle = "2023-RD") + theme(plot.subtitle = element_text(hjust = 0.5)) +
  plotWeeds2024_3 + labs(subtitle = "2024") + theme(plot.subtitle = element_text(hjust = 0.5)) +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "a")

dir.create("Figures", showWarnings = FALSE)

png("Figures/plot_weed_biomass_2022_first_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_weeds_2022_1
dev.off()

png("Figures/plot_weed_biomass_2022_second_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_weeds_2022_2
dev.off()

png("Figures/plot_weed_biomass_2022_first_harvest_single.png", units = "px", width = 6667, height = 4000, res = 300)
plotWeeds2022_1_single
dev.off()

png("Figures/plot_weed_biomass_2022_second_harvest_single.png", units = "px", width = 7333, height = 4000, res = 300)
plotWeeds2022_2_single
dev.off()

png("Figures/plot_weed_biomass_2023_first_harvest.png", units = "px", width = 6667, height = 4000, res = 300)
plot_weeds_2023_1
dev.off()

png("Figures/plot_weed_biomass_2023_second_harvest.png", units = "px", width = 6667, height = 4000, res = 300)
plot_weeds_2023_2
dev.off()

png("Figures/plot_weed_biomass_1t1f_first_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_1T1F_all_years_1
dev.off()

png("Figures/plot_weed_biomass_1t1f_second_harvest.png", units = "px", width = 3800, height = 3600, res = 300)
plot_1T1F_all_years_2
dev.off()

png("Figures/plot_weed_biomass_2023_third_harvest.png", units = "px", width = 6667, height = 4000, res = 300)
plot_weeds_2023_3
dev.off()

png("Figures/plot_weed_biomass_2023_2024_third_harvest.png", units = "px", width = 6000, height = 6000, res = 300)
plot_weeds_third_harvest_2023_2024
dev.off()

png("Figures/plot_pred_2022_second_harvest.png", units = "px", width = 6667, height = 4000, res = 300)
plot_pred_grid_2022_2
dev.off()

png("Figures/plot_pred_2022_second_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_pred_bar_2022_2
dev.off()

png("Figures/plot_pred_2023A_second_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_pred_bar_2023A_2
dev.off()

png("Figures/plot_pred_2023B_second_harvest.png", units = "px", width = 4000, height = 4000, res = 300)
plot_pred_bar_2023B_2
dev.off()

png("Figures/plot_pred_2023_second_harvest.png", units = "px", width = 8000, height = 4000, res = 300)
plot_pred_bar_2023_2
dev.off()

png("Figures/plot_pred_1t1f_all.png", units = "px", width = 3800, height = 3600, res = 300)
plot_pred_1t1f
dev.off()
