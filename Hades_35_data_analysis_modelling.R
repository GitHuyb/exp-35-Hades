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
library(splines)

# Load and order data -----------------------------------------------------
new_measurements <- read_csv("Hades_35_master_new_measurements.csv")
old_measurements <- read_csv("Hades_35_master_old_measurements.csv")
metadata <- read_excel("NPEC file corected.xlsx")
metadata <- metadata |>  rename("potato_ID"  = "Plate")

new_merged_data <- left_join(new_measurements, metadata, by="potato_ID")
old_merged_data <- left_join(old_measurements, metadata, by="potato_ID")
head(new_merged_data)
head(old_merged_data)

updated_data <- old_merged_data |> mutate(
  `Primary_length(mm)` = if_else(potato_ID == "potato_29" & moment == 6,
                                 `Primary_length(mm)` + 70,
                                 `Primary_length(mm)`),
  `Total_length(mm)` = if_else(potato_ID == "potato_29" & moment == 6,
                               `Total_length(mm)` + 70,
                               `Total_length(mm)`)
                                          )

updated_data <- updated_data %>%
  group_by(potato_ID) %>%
  mutate(
    baseline_length = `Total_length(mm)`[moment == 3][1],  # take the first value at moment 1
    relative_growth = `Total_length(mm)` / baseline_length
  ) %>%
  ungroup()
# Prep data for new variable ----------------------------------------------

filter_parameter <- "relative_growth" 
#"Primary_length(mm)" "Lateral_length(mm)" "Total_length(mm)"   "Leaf_size(px)"  "Lateral_root_count"
output_path <- "Figures_hades_35_oktobercheck"
dir.create(output_path, showWarnings = FALSE)

# Repeated measurements statistics; modelling -------------------------------------------------

# Create df for modelling, remove rows where y <= 0, perform log transformation.
df_model <- updated_data |> pivot_longer(cols = c(3,4,5,6,7,12), names_to = "parameter", values_to = "y", values_drop_na = TRUE)
df_model <- df_model[df_model$y > 0, ]
df_model$log_y <- log(df_model$y)
df_model$Treatment <- df_model$Treatment |> factor(levels = c("Control_RP043","WCS358_RP043","WCS417_RP043","Control_HYB007","WCS358_HYB007","WCS417_HYB007"))
df_model$Inoculation <- df_model$Inoculation |> factor(levels = c("Control","WCS358","WCS417"))
df_model$Genotype <- df_model$Genotype |> factor(levels = c("RP043", "HYB007"))
df_model <- df_model |> filter(parameter == filter_parameter)
# "Primary_length(mm)" "Lateral_length(mm)" "Total_length(mm)"   "Leaf_size(px)"      "Lateral_root_count"

#linear model
lin_lmer  <- lmer(y ~ Inoculation * Genotype * moment + (1 | potato_ID), data = df_model)
#log model
log_lmer <- lmer(log_y ~ Inoculation * Genotype * moment + (1 | potato_ID), data = df_model)
#Splines model
log_lmer_spline_1 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 1) + (1 | potato_ID), data = df_model)
log_lmer_spline_2 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 2) + (1 | potato_ID), data = df_model)
log_lmer_spline_3 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 3) + (1 | potato_ID), data = df_model)
log_lmer_spline_4 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 4) + (1 | potato_ID), data = df_model)
log_lmer_spline_5 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 5) + (1 | potato_ID), data = df_model)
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
AIC(lin_lmer, log_lmer, exp_model, log_lmer_spline_1, log_lmer_spline_2, log_lmer_spline_3, log_lmer_spline_4, log_lmer_spline_5)
BIC(lin_lmer, log_lmer, exp_model, log_lmer_spline_1, log_lmer_spline_2, log_lmer_spline_3, log_lmer_spline_4, log_lmer_spline_5)
logLik(lin_lmer)
logLik(log_lmer)
logLik(exp_model)
logLik(log_lmer_spline_1)
logLik(log_lmer_spline_2)
logLik(log_lmer_spline_3)
logLik(log_lmer_spline_4)
logLik(log_lmer_spline_5)


# Show the summary
summary(lin_lmer)
summary(log_lmer)
summary(exp_model)
summary(log_lmer_spline_2)


# Plot the model -------------------------------------------------------
# Generate new data grid
new_data <- expand.grid(
  moment = seq(min(df_model$moment), max(df_model$moment), length.out = 100),
  Genotype = levels(df_model$Genotype),
  Inoculation = levels(df_model$Inoculation)
)
# Extract one valid potato_ID from your model
any_id <- unique(lin_lmer@frame$potato_ID)[1]

# Add dummy potato_ID column to new_data
new_data$potato_ID <- any_id


# Predict using predictInterval to get CIs
preds <- predictInterval(
  merMod = lin_lmer,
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
#new_data <- new_data %>%
#  mutate(
#    fit = exp(fit),
#    upr = exp(upr),
#    lwr = exp(lwr)
#  )

#knot_location <- attr(ns(df_model$moment, df = 2), "knots")

# Plot with ribbons and raw data
ggplot(new_data, aes(x = moment, y = fit, color = Inoculation, linetype = Genotype)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr, fill = Inoculation), alpha = 0.2, color = NA) +
  geom_line(size = 1.2) +
  labs(
    title = paste0("Model Predictions with 95% Confidence Intervals for ", gsub("[^A-Za-z0-9()]", " ", filter_parameter)),
    x = "moment (Time)",
    y = paste0(gsub("[^A-Za-z0-9()]", " ", filter_parameter))
  ) +
#  geom_vline(xintercept = knot_location, linetype = "dashed", color = "black") +
  #geom_point(data = df_model, aes(x = moment, y = y, color = Inoculation, shape = Medium), 
  #             inherit.aes = FALSE, alpha = 0.3, size = 2)+
  theme_pubr(base_size = 14)

ggsave(
  filename = paste0(output_path,"/", "Model_predictions_all_treatments_", gsub("[^A-Za-z0-9]", "_", filter_parameter), ".png"),
  plot = last_plot(),
  width = 8, height = 6, dpi = 300
)


# Modelling part 2, deepdive ----------------------------------------------


# Start with simple model
m1 <- lmer(log_y ~ ns(moment, 2) + (1|potato_ID), data = df_model)

# Add Genotype
m2 <- lmer(log_y ~ Genotype * ns(moment, 2) + (1|potato_ID), data = df_model)

# Add Inoculation
m3 <- lmer(log_y ~ Inoculation * ns(moment, 2) + (1|potato_ID), data = df_model)

# Add Inoculation and Genotype separately
m4 <- lmer(log_y ~ Inoculation * ns(moment, 2) + Genotype * ns(moment, 2) + (1|potato_ID), data = df_model)

# Full 3-way model
m5 <- lmer(log_y ~ Inoculation * Genotype * ns(moment, 2) + (1|potato_ID), data = df_model)


summary(m1)
summary(m2)
summary(m3)
summary(m4)
summary(m5)

#filter for only the effect of inoculation on HYB007

df_f1 <- df_model |> filter(Genotype == "HYB007")

fm1.1 <- lmer(log_y ~ ns(moment, 2) + (1|potato_ID), data = df_f1)
fm1.2 <- lmer(log_y ~ Inoculation * ns(moment, 2) + (1|potato_ID), data = df_f1)

summary(fm1.1)
summary(fm1.2)

#filter for only the effect of inoculation on RP043
df_f2 <- df_model |> filter(Genotype == "RP043")

fm2.1 <- lmer(log_y ~ ns(moment, 2) + (1|potato_ID), data = df_f2)
fm2.2 <- lmer(log_y ~ Inoculation * ns(moment, 2) + (1|potato_ID), data = df_f2)

summary(fm2.1)
summary(fm2.2)

# Plot for separate filters df_f1 -----------------------------------------------
new_data_f1 <- expand.grid(
  moment = seq(min(df_f1$moment), max(df_f1$moment), length.out = 100),
  Genotype = levels(df_f1$Genotype),
  Inoculation = levels(df_f1$Inoculation)
)
# Extract one valid potato_ID from your model
any_id <- unique(fm1.2@frame$potato_ID)[1]

# Add dummy potato_ID column to new_data_f1
new_data_f1$potato_ID <- any_id


# Predict using predictInterval to get CIs
preds <- predictInterval(
  merMod = fm1.2,
  newdata = new_data_f1,
  level = 0.95,
  n.sims = 1000,
  stat = "median",
  type = "linear.prediction",  # stays on log scale
  include.resid.var = FALSE
)

# Combine with new_data_f1
new_data_f1 <- bind_cols(new_data_f1, preds)

# Back-transform all to original scale
new_data_f1 <- new_data_f1 %>%
  mutate(
    fit = exp(fit),
    upr = exp(upr),
    lwr = exp(lwr)
  )
knot_location <- attr(ns(df_f1$moment, df = 2), "knots")

# Plot with ribbons and raw data
ggplot(new_data_f1, aes(x = moment, y = fit, color = Inoculation)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr, fill = Inoculation), alpha = 0.2, color = NA) +
  geom_line(size = 1.2) +
  labs(
    title = "Model Predictions with 95% Confidence Intervals",
    x = "moment (Time)",
    y = "Size (Original Scale)"
  ) +
  geom_vline(xintercept = knot_location, linetype = "dashed", color = "black") +
  theme_minimal() +
  theme(text = element_text(size = 14))




# Plot for separate filters df_f2 -----------------------------------------
new_data_f2 <- expand.grid(
  moment = seq(min(df_f2$moment), max(df_f2$moment), length.out = 100),
  Genotype = levels(df_f2$Genotype),
  Inoculation = levels(df_f2$Inoculation)
)
# Extract one valid potato_ID from your model
any_id <- unique(fm2.2@frame$potato_ID)[1]

# Add dummy potato_ID column to new_data_f2
new_data_f2$potato_ID <- any_id


# Predict using predictInterval to get CIs
preds <- predictInterval(
  merMod = fm2.2,
  newdata = new_data_f2,
  level = 0.95,
  n.sims = 1000,
  stat = "median",
  type = "linear.prediction",  # stays on log scale
  include.resid.var = FALSE
)

# Combine with new_data_f2
new_data_f2 <- bind_cols(new_data_f2, preds)

# Back-transform all to original scale
new_data_f2 <- new_data_f2 %>%
  mutate(
    fit = exp(fit),
    upr = exp(upr),
    lwr = exp(lwr)
  )
knot_location <- attr(ns(df_f2$moment, df = 2), "knots")

# Plot with ribbons and raw data
ggplot(new_data_f2, aes(x = moment, y = fit, color = Inoculation)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr, fill = Inoculation), alpha = 0.2, color = NA) +
  geom_line(size = 1.2) +
  labs(
    title = "Model Predictions with 95% Confidence Intervals",
    x = "moment (Time)",
    y = "Size (Original Scale)"
  ) +
  geom_vline(xintercept = knot_location, linetype = "dashed", color = "black") +
  theme_minimal() +
  theme(text = element_text(size = 14))


