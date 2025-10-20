library(readr)
library(readxl)
library(DescTools)
library(tidyverse)
library(ggpubr)

# Load data ---------------------------------------------------------------
Manual_annotation_moment_10_cleaned <- read_excel("Manual_annotation_moment_10_cleaned.xlsx")
head(Manual_annotation_moment_10_cleaned)

output_path <- "Figures_hades_35_oktobercheck"

# Forloop because it is way more efficient --------------------------------
parameter_list <- c(
  "Primary_length(px)",
  "Lateral_length(px)",
  "Total_length(px)",
  "Lateral_root_count" 
)


# loop over each parameter
for (filter_parameter in parameter_list) {
  
  # make the plot
  p4 <- ggplot(Manual_annotation_moment_10_cleaned, aes(
    x = interaction(Treatment, Genotype),       # <-- correct combination
    y = .data[[filter_parameter]],
    fill = interaction(Treatment, Genotype),   # <-- also correct
    color = interaction(Treatment, Genotype)
  )) +
    geom_boxplot(alpha = 0.2) + 
    geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
    labs(
      x = "Genotype and treatment",
      y = gsub("[^A-Za-z0-9()]", " ", filter_parameter),
      title = paste0(
        "Single timepoint manual annotation, ",
        gsub("[^A-Za-z0-9()]", " ", filter_parameter)
      )
    ) +
    theme_light()
  
  # save the plot
  ggsave(
    filename = paste0(
      output_path, "/",
      "Manual_annotation_single_timepoint_10_",
      gsub("[^A-Za-z0-9]", "_", filter_parameter), ".png"
    ),
    plot = p4,
    width = 8, height = 6, dpi = 300
  )
}

#statistics
df_HYB <- Manual_annotation_moment_10_cleaned |> 
  filter(Genotype == "HYB007")
df_RP <- Manual_annotation_moment_10_cleaned |> 
  filter(Genotype == "RP043")

DunnettTest(df_HYB$`Total_length(px)`, df_HYB$Treatment, control = c("Control"))
DunnettTest(df_HYB$`Primary_length(px)`, df_HYB$Treatment, control = c("Control"))
DunnettTest(df_HYB$`Lateral_length(px)`, df_HYB$Treatment, control = c("Control"))
DunnettTest(df_HYB$`Lateral_root_count`, df_HYB$Treatment, control = c("Control"))

DunnettTest(df_RP$`Total_length(px)`, df_RP$Treatment, control = c("Control"))
DunnettTest(df_RP$`Primary_length(px)`, df_RP$Treatment, control = c("Control"))
DunnettTest(df_RP$`Lateral_length(px)`, df_RP$Treatment, control = c("Control"))
DunnettTest(df_RP$`Lateral_root_count`, df_RP$Treatment, control = c("Control"))
