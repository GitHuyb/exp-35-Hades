#Load libraries
library(tidyverse)
library(readr)
output_path <- "Figures_hades_oktobercheck_35"

#load and clean data
masterfile_Exp35_FC2_V2 <- read_csv("masterfile_Exp35_FC2_V2.csv")

df_358 <- masterfile_Exp35_FC2_V2 |> filter(bacteria != "417r")
df_417 <- masterfile_Exp35_FC2_V2 |> filter(bacteria != "358r")

# Create "total root" rows
total_root_df <- masterfile_Exp35_FC2_V2 %>%
  # keep only main and lateral root rows
  filter(str_detect(parameter, "main_root|lateral_root")) %>%
  # extract the common parameter type ("mean_fluorescence", etc.)
  mutate(
    base_param = str_remove(parameter, "_main_root.*|_lateral_root.*")
  ) %>%
  group_by(round, bacteria, genotype, base_param) %>%
  summarize(
    value = sum(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(parameter = paste0(base_param, "_total_root")) %>%
  select(round, bacteria, genotype, parameter, value)

# Combine with original dataset
master_aug <- bind_rows(masterfile_Exp35_FC2_V2, total_root_df)


# normalize by first round ------------------------------------------------

master_norm <- master_aug %>%
  group_by(bacteria, genotype, parameter) %>%
  mutate(
    baseline_mean = mean(value[round == 1], na.rm = TRUE),
    value_norm = value / baseline_mean
  ) %>%
  ungroup()



# function to plot for each parameter -------------------------------------

plot_growth_over_time <- function(data, parameter_name, normalized = FALSE, output_dir = "plots") {
  dir.create(output_dir, showWarnings = FALSE)
  
  yvar <- if (normalized) "value_norm" else "value"
  label_suffix <- if (normalized) " (normalized)" else ""
  
  df <- data %>%
    filter(parameter == parameter_name)
  
  # summary stats
  summary_df <- df %>%
    group_by(round, bacteria, genotype) %>%
    summarize(
      mean_value = mean(.data[[yvar]], na.rm = TRUE),
      se_value = sd(.data[[yvar]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[yvar]]))),
      .groups = "drop"
    )
  
  p <- ggplot(summary_df, aes(
    x = round,
    y = mean_value,
    color = genotype,
    shape = bacteria,
    group = interaction(bacteria, genotype)
  )) +
    geom_line(size = 1) +
    geom_point(size = 2) +
    geom_ribbon(
      aes(ymin = mean_value - se_value, ymax = mean_value + se_value, fill = genotype),
      alpha = 0.2, color = NA
    ) +
    labs(
      title = paste0(parameter_name, label_suffix),
      x = "Round (time)",
      y = paste0("Mean ± SE", label_suffix)
    ) +
    theme_light() +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      legend.position = "bottom"
    )
  
  ggsave(
    filename = paste0(output_path, "/", parameter_name, if (normalized) "_normalized" else "", ".png"),
    plot = p,
    width = 7, height = 5, dpi = 300
  )
  
  return(p)
}


# Run script for all parameters -------------------------------------------

unique_params <- unique(master_norm$parameter)

for (param in unique_params) {
  plot_growth_over_time(master_norm, param, normalized = FALSE)
  plot_growth_over_time(master_norm, param, normalized = TRUE)
}
