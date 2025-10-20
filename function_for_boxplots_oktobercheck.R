#changed function to use ggpub graphs. Looks much better but you have to run the original script first to get the data.
#also, the labels have to be changed in the function, I did not automate that yet.
#so go to line 66 to correct for that. scale_x_discrete(labels = c(
library(DescTools)
library(tidyverse)
library(ggpubr)
library(readxl)
library(nlme)
library(lme4)

#Load and correct data
old_measurements <- read_csv("Hades_35_master_old_measurements.csv")
old_measurements <- old_measurements |> rename("Moment" = "moment")
metadata <- read_excel("NPEC file corected.xlsx")
metadata <- metadata |>  rename("potato_ID"  = "Plate")
old_merged_data <- left_join(old_measurements, metadata, by="potato_ID")

updated_data <- old_merged_data |> mutate(`Primary_length(mm)` = if_else(potato_ID == "potato_29" & Moment == 6,
                                 `Primary_length(mm)` + 70,
                                 `Primary_length(mm)`),
  `Total_length(mm)` = if_else(potato_ID == "potato_29" & Moment == 6,
                               `Total_length(mm)` + 70,
                               `Total_length(mm)`))

# Function for boxplots ---------------------------------------------------

                               
# Function that makes a boxplot of a spatial corrected and non corrected
# Boxplots_CSA_corrected(Data_CSA17_corrected,c("CSA_17_corrected"), c("Control", "Reijerscamp 5% Live", "Reijerscamp 5% Sterile"),
# "Reijerscamp","Figures_spatial_correction","Boxplot_Reijerscamp_CSA_17_corrected_fivePercent_v2.png")
boxplots_CSA_corrected <- function(Data_corrected,measured_variable,filter_genotype, filter_inoculation, filter_moment, folder, file_name) {
  library(ggplot2)
  library(tidyr)
  library(dplyr)
  library(rstatix)
  library(ggpubr)
  library(multcompView)  # Needed for multcompLetters4
  
  # Ensure the folder exists, if not create it
  if (!dir.exists(folder)) {
    dir.create(folder, recursive = TRUE)  # Creates parent directories if needed
  }
  
  # Construct full file path
  file_path <- file.path(folder, file_name)
  
  # ----- Select Inoculation and create long format dataframe
  Data_clean <- updated_data %>% 
    select(c(Moment, Inoculation, Genotype, Treatment, measured_variable)) %>% # remove extra columns
    drop_na() %>% 
    filter(Inoculation %in% c(filter_inoculation, "Control")) %>%
    filter(Genotype %in% c(filter_genotype)) |> 
    filter(Moment == filter_moment) |> 
    pivot_longer(
      cols = c(measured_variable),
      names_to = "Variable",
      values_to = 'y_value'
    )
  

  # Perform ANOVA and Tukey post-hoc test for each Variable
  Data_ANOVA <- Data_clean %>%
    group_by(Variable) %>%
    group_modify(~ {
      anova_result <- aov(y_value ~ Treatment, data = .x)
      tukey_result <- TukeyHSD(anova_result)
      tibble(Treatment = names(multcompLetters4(anova_result, tukey_result)$Treatment$Letters),
             groups = multcompLetters4(anova_result, tukey_result)$Treatment$Letters)
    }) %>%
    ungroup()
  
  # Compute median for each treatment to place labels correctly
  Data_summary <- Data_clean %>%
    group_by(Variable, Treatment) %>%
    summarise(median_value = median(y_value), .groups = "drop") %>%
    left_join(Data_ANOVA, by = c("Variable", "Treatment"))
  
  #order your treatments for the labeling
  Data_clean$Inoculation <- factor(Data_clean$Inoculation, levels=filter_inoculation)
  # Generate boxplot
  p <- ggbarplot(data = Data_clean, x = "Treatment", y = "y_value", fill = "Treatment",
                 add = c("mean_se", "jitter"))+
    geom_text(data = Data_summary, aes(x = Treatment, y = median_value +3, label = groups), size = 10)# +
  #stat_pwc(method = "tukey_hsd", label = "p.adj.signif") +
  #facet_wrap(~ Variable)
 
  pretty_label <- gsub("_", " ", measured_variable)               # Replace underscores
  pretty_label <- gsub("\\(", " (", pretty_label)
  treatment_label1 <- unique(updated_data$Treatment)
  
  clean_labels <- gsub("_", " ", treatment_label1)
  names(clean_labels) <- treatment_label1
  
  boxplot_gg <- ggpar(p,
                      main = pretty_label,
                      ylab = pretty_label,
                      legend = "none",
                      xlab = FALSE)+
    scale_x_discrete(labels = clean_labels)
  
  # Save the plot as PNG with user-defined file name
  png(file_path, res = 100)
  print(boxplot_gg)
  dev.off()
  
  # Return the plot for display in RStudio
  return(boxplot_gg)
}
#test total root length  
boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Total_length(mm)",
                         filter_genotype = c("HYB007", "RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Totalrootlength_moment_10.png")
  
boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Total_length(mm)",
                         filter_genotype = c("RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Totalrootlength_moment_10_RP043.png")
  
boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Total_length(mm)",
                         filter_genotype = c("HYB007"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Totalrootlength_moment_10_HYB007.png")

#Test leaf size
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Leaf_size(px)",
                         filter_genotype = c("HYB007", "RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Leafsize_moment_10.png")
  
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Leaf_size(px)",
                         filter_genotype = c("RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Leafsize_moment_10_RP043.png")
  
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Leaf_size(px)",
                         filter_genotype = c("HYB007"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Leafsize_moment_10_HYB007.png")
#Test lateral root count
  
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Lateral_root_count",
                         filter_genotype = c("HYB007", "RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Lateralrootcount_moment_10.png")
  
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Lateral_root_count",
                         filter_genotype = c("RP043"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Lateralrootcount_moment_10_RP043.png")
  
  boxplots_CSA_corrected(Data_corrected = updated_data, measured_variable = "Lateral_root_count",
                         filter_genotype = c("HYB007"), filter_inoculation = c("WCS358", "WCS417"), filter_moment = 10,
                         folder = "Figures_hades_35_oktobercheck", "Barplot_HADES35_Lateralrootcount_moment_10_HYB007.png")
  
  