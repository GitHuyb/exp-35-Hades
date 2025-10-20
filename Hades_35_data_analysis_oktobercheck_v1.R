library(DescTools)
library(tidyverse)
library(ggpubr)
library(readxl)
library(nlme)
library(lme4)
library(lmerTest)
library(ggeffects)
library(merTools)
library(emmeans)
library(stringr)

# Load and order data -----------------------------------------------------
new_measurements <- read_csv("Hades_35_master_new_measurements.csv")
old_measurements <- read_csv("Hades_35_master_old_measurements.csv")
metadata <- read_excel("NPEC file corected.xlsx")
metadata <- metadata |>  rename("potato_ID"  = "Plate")

new_merged_data <- left_join(new_measurements, metadata, by="potato_ID")
old_merged_data <- left_join(old_measurements, metadata, by="potato_ID")
head(new_merged_data)
head(old_merged_data)

output_path <- "Figures_hades_35_oktobercheck"
# Some basic plots --------------------------------------------------------
#to check for outliers, you can look at a general
p1.n <- ggplot(new_merged_data, aes(x = moment, y = `Total_length(mm)`)) +
  #facet_grid(Treatment~.) +
  geom_line(aes(color=potato_ID), linewidth=0.3) + 
  theme_light() + labs(x = "Days", y = "Root length") + 
  scale_x_continuous(breaks = (unique(new_merged_data$moment)), limits = c())

p1.n

p1.o <- ggplot(old_merged_data, aes(x = moment, y = `Total_length(mm)`)) +
  #facet_grid(potato_ID~.) +
  geom_line(aes(color=potato_ID), linewidth=0.3) + 
  theme_light() + labs(x = "Days", y = "Root length") + 
  scale_x_continuous(breaks = (unique(old_merged_data$moment)), limits = c())

p1.o

#conclusie 1, gebruik old_measurements voor de data analyse.
#conclusie 2, de data van experiment 53 lijkt een sterk negatieve invloed te hebben gehad op de kwaliteit van annotatie in experiment 35.
#observatie: potato 29 moment 6 is niet zo lekker, dat ligt aan de meting van primary length. Verwijder die meting of +70.
#observatie: Zowel primary length als lateral length hebben veel fouten, maar die effenen uit als je kijkt naar Total length

filtered_data <- old_merged_data %>%
  filter(!(potato_ID == "potato_29" & moment == 6))

updated_data <- old_merged_data |> mutate(
  `Primary_length(mm)` = if_else(potato_ID == "potato_29" & moment == 6,
                                 `Primary_length(mm)` + 70,
                                 `Primary_length(mm)`),
  `Total_length(mm)` = if_else(potato_ID == "potato_29" & moment == 6,
                               `Total_length(mm)` + 70,
                               `Total_length(mm)`)
                                          )
p1.f <- ggplot(filtered_data, aes(x = moment, y = `Total_length(mm)`)) +
  #facet_grid(potato_ID~.) +
  geom_line(aes(color=potato_ID), linewidth=0.3) + 
  theme_light() + labs(x = "Days", y = "Root length") + 
  scale_x_continuous(breaks = (unique(filtered_data$moment)), limits = c())

p1.f


p1.ut <- ggplot(updated_data, aes(x = moment, y = `Primary_length(mm)`)) +
  #facet_grid(potato_ID~.) +
  geom_line(aes(color=potato_ID), linewidth=0.3) + 
  theme_light() + labs(x = "Days", y = "Primary Root length") + 
  scale_x_continuous(breaks = (unique(updated_data$moment)), limits = c())
p1.ut
ggsave(
  filename = paste0(output_path,"/", "Primary_root_length_individual_plants",".png"),
  plot = p1.ut,
  width = 8, height = 6, dpi = 300
)

p1.ul <- ggplot(updated_data, aes(x = moment, y = `Leaf_size(px)`)) +
  #facet_grid(potato_ID~.) +
  geom_line(aes(color=potato_ID), linewidth=0.3) + 
  theme_light() + labs(x = "Days", y = "Leaf size") + 
  scale_x_continuous(breaks = (unique(updated_data$moment)), limits = c())
p1.ul
ggsave(
  filename = paste0(output_path,"/", "Leaf_Area_individual_plants",".png"),
  plot = p1.ul,
  width = 8, height = 6, dpi = 300
)

# Plotting avg per treatment lineplot ------------------------------------

#this section we start working with averages of a whole treatment.
parameter <- "Lateral_root_count"
# "Primary_length(mm)" "Lateral_length(mm)" "Total_length(mm)"   "Leaf_size(px)"  "Lateral_root_count"

#Lets start with Total_length(mm)
df_mean <- updated_data %>%
  filter(!is.na(.data[[parameter]])) %>%
  filter(.data[[parameter]] > 0) |> 
  group_by(moment, Treatment, Genotype, Inoculation) %>%
  summarise(
    n = n(),
    mean = mean(.data[[parameter]], na.rm = TRUE),
    median = median(.data[[parameter]], na.rm = TRUE),
    sd = sd(.data[[parameter]], na.rm = TRUE),
    sem = sd / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(
    sd_lower = mean - sd,
    sd_upper = mean + sd,
    sem_lower = mean - sem,
    sem_upper = mean + sem,
    CI_lower = mean + qt((1 - 0.95) / 2, n - 1) * sem,
    CI_upper = mean - qt((1 - 0.95) / 2, n - 1) * sem
  )

df_mean
unique(df_mean$Treatment)

#plot
p2.u_total <- ggplot(df_mean, aes(x = moment, y = mean, color = Inoculation)) +
  geom_line(aes(group = Treatment, linetype = Genotype)) + 
  geom_ribbon(aes(ymin=sem_lower,ymax=sem_upper, group = Treatment, fill = Inoculation), color = NA, alpha=0.25) +
  #facet_grid(.~Treatment) + 
  theme_light() +
  labs(x = "Days after transplanting", y = parameter) +
  scale_x_continuous(breaks = (unique(df_mean$moment))) +
  scale_y_continuous(expand = c(0.001,0.001), limits = c()) + #limits 0.775, 0.85
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

p2.u_total
ggsave(
  filename = paste0(output_path,"/", "Average_all_treatments_", gsub("[^A-Za-z0-9]", "_", parameter), ".png"),
  plot = p2.u_total,
  width = 8, height = 6, dpi = 300
)

# Single timepoint comparison: Boxplot + Dunnett  -------------------------
df_single <- updated_data |> subset(moment == 10)
df_single

p3 <- ggplot(df_single, aes(x=Inoculation, y = `Total_length(mm)`, fill=Inoculation, color=Inoculation)) + 
  geom_boxplot(alpha=0.2) + geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
  facet_grid(.~Genotype) + 
  labs(title = "Total root length (mm)", y = "Total Root length (mm)") +
  theme_light() 
p3

df_HYB <- df_single |> 
  filter(Genotype == "HYB007")
df_RP <- df_single |> 
  filter(Genotype == "RP043")

DunnettTest(df_HYB$`Total_length(mm)`, df_HYB$Inoculation, control = c("Control"))
DunnettTest(df_RP$`Total_length(mm)`, df_RP$Inoculation, control = c("Control"))
DunnettTest(df_single$`Total_length(mm)`, df_single$Treatment, control = c("Control_HYB007", "Control_RP043"))

# Repeated measurements statistics; modelling -------------------------------------------------

# Create df for modelling, remove rows where y <= 0, perform log transformation.
df_model <- updated_data |> pivot_longer(cols = c(3,4,5,6,7), names_to = "parameter", values_to = "y", values_drop_na = TRUE)
df_model <- df_model[df_model$y > 0, ]
df_model$log_y <- log(df_model$y)
df_model$Treatment <- df_model$Treatment |> factor(levels = c("Control_RP043","WCS358_RP043","WCS417_RP043","Control_HYB007","WCS358_HYB007","WCS417_HYB007"))
df_model$Inoculation <- df_model$Inoculation |> factor(levels = c("Control","WCS358","WCS417"))
df_model$Genotype <- df_model$Genotype |> factor(levels = c("RP043", "HYB007"))
df_model <- df_model |> filter(parameter == "Leaf_size(px)")

#linear model
lin_lmer  <- lmer(y ~ Inoculation * Genotype * moment + (1 | potato_ID), data = df_model)
#log model
log_lmer <- lmer(log_y ~ Inoculation * Genotype * moment + (1 | potato_ID), data = df_model)
#exponential model
# Extract the levels of Plant.Info
plant_levels <- levels(df_model$Treatment)

# Get the number of levels of Plant.Info
num_levels <- length(plant_levels)

# Extract coefficients from log model for starting values
log_model_coeffs <- summary(log_lmer)$coefficients

# Generate starting values for each level of Plant.Info
start_a <- rep(exp(log_model_coeffs["(Intercept)", "Estimate"]), num_levels)  # Start values for 'a'
start_b <- rep(log_model_coeffs["moment", "Estimate"], num_levels)               # Start values for 'b'

# Combine into a named vector (this is what nlme expects)
start_vals <- c(start_a, start_b)
names(start_vals) <- c(paste0("a.", plant_levels), paste0("b.", plant_levels))

# Now fit the model with proper starting values
exp_model <- nlme(
  y ~ a * exp(b * moment),  # Exponential function
  fixed = a + b ~ Genotype * Inoculation,  # a and b vary by treatment (Plant.Info)
  random = a ~ 1 | potato_ID,  # Random effect for initial size by plant
  start = start_vals,  # Provide starting values for each level
  data = df_model
)
# Compare the best models to pick the best ones
# Compare AIC, BIC, logLik
AIC(lin_lmer, log_lmer, exp_model)
BIC(lin_lmer, log_lmer, exp_model)
logLik(lin_lmer)
logLik(log_lmer)
logLik(exp_model)


# Show the summary
summary(lin_lmer)
summary(log_lmer)
summary(exp_model)


# Plot the model -------------------------------------------------------
# Generate new data grid
new_data <- expand.grid(
  moment = seq(min(df_model$moment), max(df_model$moment), length.out = 100),
  Genotype = levels(df_model$Genotype),
  Inoculation = levels(df_model$Inoculation)
)
# Extract one valid potato_ID from your model
any_id <- unique(log_lmer@frame$potato_ID)[1]

# Add dummy potato_ID column to new_data
new_data$potato_ID <- any_id


# Predict using predictInterval to get CIs
preds <- predictInterval(
  merMod = log_lmer,
  newdata = new_data,
  level = 0.95,
  n.sims = 1000,
  stat = "median",
  type = "linear.prediction",  # stays on log scale
  include.resid.var = FALSE
)

# Combine with new_data
new_data <- bind_cols(new_data, preds)

# Back-transform all to original scale
new_data <- new_data %>%
  mutate(
    fit = exp(fit),
    upr = exp(upr),
    lwr = exp(lwr)
  )

# Plot with ribbons and raw data
ggplot(new_data, aes(x = moment, y = fit, color = Inoculation, linetype = Genotype)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr, fill = Inoculation), alpha = 0.2, color = NA) +
  geom_line(size = 1.2) +
  labs(
    title = "Model Predictions with 95% Confidence Intervals",
    x = "moment (Time)",
    y = "Size (Original Scale)"
  ) +
  theme_minimal() +
  theme(text = element_text(size = 14))
