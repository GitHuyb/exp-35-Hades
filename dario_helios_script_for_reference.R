# lots of useful code here

#In this script we take a look at Plant Growth Promotion (PGP) in the VNIR dataset. This means we do not look at the drought treatment!

library(DescTools)
library(tidyverse)
library(ggpubr)
library(readxl)
library(nlme)
library(lme4)


# Loading and prepping data -----------------------------------------------

#load data
metadata <- read.csv("metadata_plant_name_clean_treatment_fix.csv", header=T, sep= ';', na.strings = "#N/A")
head(metadata)

data_FC <- read.csv2("FC1/Analysis/Fc_Plant_merged.csv", na.strings="NaN")
head(data_FC)

data_FC <- data_FC[,-c(1,2,3,6,7,10,11,12)]



####These lines are temporarily on hold until I actually need to remove plants. Otherwise all plants are removed.
remove_plants <- c("J066","J256", "J253", "J343", "J345", "J168")  #"J256", "J253", "J343", "J345"
data_FC <- data_FC[-which(data_FC$Plant.Name %in% remove_plants),]


#Round orders to delete 
### Change the Round.Order at the end?
data_FC <- data_FC %>%
  mutate(across(5:97, ~ as.numeric(gsub(",", ".", .)))) |> 
  filter(!(Round.Order %in% c(25, 48, 75, 78))) |> 
  filter(!(Round.Order >= 60))
head(data_FC)

Dat_long <- pivot_longer(data = data_FC, cols = c(5:ncol(data_FC)), 
                         names_to = "Parameter", 
                         values_to = "y", 
                         values_drop_na = TRUE)
Dat_long <- left_join(x = Dat_long, y = metadata, by = "Plant.Name")

unique(data_FC$Round.Order)

#change round to hour
dates <- read_excel("round_dates_jochem.xlsx")

dates$Hour <- difftime(dates$Date.time, dates$Date.time[1], units = "hours") %>% round(digits = 0)
dates$Day <- difftime(dates$Date.time, dates$Date.time[1], units = "days") %>% round(digits = 1)

dates

Dat_longD <- left_join(x = Dat_long, y = dates[,4:6], by = "Round.Order")
Dat_longD 
Dat_longD <- Dat_longD[,-c(9,10,11,12)]
Dat_longD 

#from here on out, the datasets are complete, lets start the analysis


# Setting parameters ------------------------------------------------------


# Change the plantset here, if you add a # after == parameter) you stop the plantset subsetting.
#Set your tested group 
Plantset_1 <- c("Microp-live", "WCS358R" , " WCS358MUT " , "XSM" , "WCS417")
Plantset_2 <- c("Microp-live", "Microp-slurry-gamma" , "Microp-gamma")
Plantset_3 <- c("Reijers-live" , "Reijers-gamma" ,  "Reijers-slurry-gamma")
Plantset_4 <- c("Sand", "Microp-slurry-sand" ,"Reijers-slurry-sand")
Plantset_5 <- c("Microp-live", "Microp-gamma", "Reijers-live", "Reijers-gamma")
Plantset_6 <- c("Microp-live", "Microp-slurry-gamma", "Microp-slurry-sand", "Microp-gamma","Sand")
Plantset_7 <- c("Microp-slurry-gamma", "Microp-gamma", "Reijers-slurry-gamma", "Reijers-gamma")

parameter = "QY_max" #"QY_max" "Size" 
plantset <-  Plantset_4 #unique(Dat_longD$Plant.Info)
df_subD <- Dat_longD %>% subset(subset = Parameter == parameter) |> subset(Plant.Info %in% plantset)

Number_of_Round.Order <- df_subD %>%
  group_by(Round.Order) %>%
  summarise(count = n())
print(Number_of_Round.Order, n=41)

df_subD$Plant.Info <- df_subD$Plant.Info |>  factor(levels = plantset)
unique(df_subD$Plant.Info)

# Check data, individual plants lineplot ---------------------------------

#Timeline parameter ROUND
plot_D1.a <- ggplot(df_subD, aes(x = Round.Order, y = y)) +
  geom_line(aes(group = Plant.Name), linewidth=0.3) + facet_grid(Plant.Info~.) +
  theme_light() + scale_x_continuous(breaks = (unique(df_subD$Round.Order)), limits = c())+
  labs(x = "Round", y = parameter)

plot_D1.a

#Timeline parameter DAY
plot_D1.b <- ggplot(df_subD, aes(x = Day+8.2, y = y)) +
  geom_line(aes(group = Plant.Name), linewidth=0.3) + facet_grid(.~Plant.Info) +
  theme_light() + scale_x_continuous(breaks = (round(unique(df_subD$Day))+8)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  labs(x = "Day", y = parameter)

plot_D1.b+
  geom_vline(xintercept = c(28, 36))

#Timeline parameter HOUR
plot_1D.c <- ggplot(df_subD, aes(x = Hour+196, y = y)) +
  geom_line(aes(group = Plant.Name), size=0.3) + facet_grid(Plant.Info~.) +
  theme_light() + scale_x_continuous(breaks = (unique(df_subD$Hour)+196))+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  labs(x = "Hour", y = parameter)

plot_1D.c


# Plotting avg per treatment lineplot ------------------------------------

#this section we start working with averages of a whole treatment.
df_mean2D <- df_subD %>% filter(!is.na(y)) %>% 
  group_by(Round.Order,Hour,Day, Plant.Info) %>%
  summarise(n = n(), 
            mean=mean(y),
            median = median(y),
            sd = sd(y),
            sem = sd/sqrt(n)) %>%
  mutate(sd_lower = mean - sd,
         sd_upper = mean + sd,
         sem_lower = mean - sem,
         sem_upper = mean + sem,
         CI_lower = mean + qt((1-0.95)/2, n - 1) * sem,
         CI_upper = mean - qt((1-0.95)/2, n - 1) * sem)
df_mean2D
df_mean2D$Plant.Info <- df_mean2D$Plant.Info |>  factor(levels = plantset)
unique(df_mean2D$Plant.Info)

df_meanD3 <-  df_mean2D #%>% subset(subset = Plant.Info == "Microp-live")

#average per round
plot_2D.a <- ggplot(df_meanD3, aes(x = Round.Order, y = mean, color = Plant.Info)) +
  geom_line(aes(group = Plant.Info)) + 
  geom_ribbon(aes(ymin=sem_lower,ymax=sem_upper, group = Plant.Info, fill = Plant.Info), color = NA, alpha=0.25) +
  #facet_grid(.~Plant.Info) + 
  theme_light() +
  labs(x = "Round Order", y = paste0(parameter)) +
  scale_x_continuous(breaks = (unique(df_subD$Round.Order))) +
  scale_y_continuous(expand = c(0.001,0.001), limits = c()) + #limits 0.775, 0.85
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

plot_2D.a 

#average per day
plot_2D.b <- ggplot(df_meanD3, aes(x = Day+8.2, y = mean, color = Plant.Info)) +
  geom_line(aes(group = Plant.Info)) + 
  geom_ribbon(aes(ymin=sem_lower,ymax=sem_upper, group = Plant.Info, fill = Plant.Info), color = NA, alpha=0.25) +
  #facet_grid(.~Plant.Info) + 
  theme_light() +
  labs(x = "Day", y = paste0(parameter)) +
  scale_x_continuous(breaks = (round(unique(df_subD$Day))+8)) +
  scale_y_continuous(expand = c(0.001,0.001), limits = c()) + #limits 0.775, 0.85
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

plot_2D.b +
  geom_vline(xintercept = c(28))

# Single timepoint comparison: Boxplot + Dunnett  -------------------------
df_single <- df_subD |> subset(Round.Order == 44)
df_single

plot_3.a <- ggplot(df_single, aes(x=Plant.Info, y = y, fill=Plant.Info, color=Plant.Info)) + 
  geom_boxplot(alpha=0.2) + geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
  facet_grid(.~Round.Order) + 
  labs(title = paste0(parameter), y = parameter) +
  theme_light() 
plot_3.a

DunnettTest(df_single$y, df_single$Plant.Info, control = plantset)
# Area under the curve (AUC) Boxplot + Dunnett ------------------------------------

df_AUC <- df_subD %>% filter(!is.na(y)) %>% 
  group_by(Plant.Info, Plant.Name) %>%
  summarise(AUC = AUC(Hour,y))

df_AUC$Plant.Info <- df_AUC$Plant.Info |> factor(levels = plantset)

plot_3.c <- ggplot(df_AUC, aes(x=Plant.Info, y=AUC, fill=Plant.Info, color=Plant.Info)) + 
  geom_boxplot(alpha=0.2) + geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
  labs(title = paste0("AUC ",parameter)) +
  theme_light() 
plot_3.c

DunnettTest(df_AUC$AUC, df_AUC$Plant.Info, control = plantset)


# Growth rate (=slope) Boxplot + Dunnett ------------------------------------------

#Calculate growth rate absolute
df_rate <- df_subD %>% filter(!is.na(y)) %>% 
  filter(y != 0) |>
  group_by(Plant.Info, Plant.Name) %>%
  arrange(Hour) %>%
  mutate(Diff_h = as.numeric(Hour) - lag(as.numeric(Hour)),  # Difference in time (just in case there are gaps)
         Diff_size = y - lag(y), # Difference in route between years
         Rate_absolute = (Diff_size / Diff_h)) %>% # growth rate absolute
  summarise(Average_growth_abs = mean(Rate_absolute, na.rm = TRUE))
df_rate$Plant.Info <- df_rate$Plant.Info |> factor(levels = plantset)


plot_4.b <- ggplot(df_rate, aes(x=Plant.Info, y=Average_growth_abs, fill=Plant.Info, color=Plant.Info)) + 
  geom_boxplot(alpha=0.2) + geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
  facet_grid(.~Plant.Info, scales = "free") + theme_light()

plot_4.b


DunnettTest(Average_growth_abs ~ Plant.Info, data = df_rate, control = plantset)

#Calculatere relative growth rate per day (in percentage)
df_rate2 <- df_subD %>% filter(!is.na(y)) %>%
  filter(y != 0) |> 
  group_by(Plant.Info, Plant.Name) %>%
  arrange(Hour) %>%
  mutate(Diff_h = as.numeric(Day) - lag(as.numeric(Day)),  # Difference in time (just in case there are gaps)
         Diff_size = y - lag(y), # Difference in route between years
         Rate_percent = (Diff_size/y/ Diff_h * 100)) %>% # growth rate in percent
  summarise(Average_growth_rel = mean(Rate_percent, na.rm = TRUE))
df_rate$Plant.Info <- df_rate$Plant.Info |> factor(levels = plantset)


plot_5.b <- ggplot(df_rate2, aes(x=Plant.Info, y=Average_growth_rel, fill=Plant.Info, color=Plant.Info)) + 
  geom_boxplot(alpha=0.2) + geom_point(alpha = 0.5, position = position_jitterdodge(seed = 3633)) +
  facet_grid(.~Plant.Info, scales = "free") + theme_light()

plot_5.b


DunnettTest(Average_growth_rel ~ Plant.Info, data = df_rate2, control = plantset)


# Repeated measurements statistics; modelling -------------------------------------------------

# Create df for modelling, remove rows where y <= 0, perform log transformation.
df_model <- df_subD[df_subD$y > 0, ]
df_model$log_y <- log(df_model$y)
df_model$Day <- as.numeric(df_model$Day)

#linear model
lin_lmer  <- lmer(y ~ Plant.Info * Day + (1 | Plant.Name), data = df_model)
#log model
log_lmer <- lmer(log_y ~ Plant.Info * Day + (1 | Plant.Name), data = df_model)
#exponential model
# Extract the levels of Plant.Info
plant_levels <- levels(df_model$Plant.Info)

# Get the number of levels of Plant.Info
num_levels <- length(plant_levels)

# Extract coefficients from log model for starting values
log_model_coeffs <- summary(log_lmer)$coefficients

# Generate starting values for each level of Plant.Info
start_a <- rep(exp(log_model_coeffs["(Intercept)", "Estimate"]), num_levels)  # Start values for 'a'
start_b <- rep(log_model_coeffs["Day", "Estimate"], num_levels)               # Start values for 'b'

# Combine into a named vector (this is what nlme expects)
start_vals <- c(start_a, start_b)
names(start_vals) <- c(paste0("a.", plant_levels), paste0("b.", plant_levels))

# Now fit the model with proper starting values
exp_model <- nlme(
  y ~ a * exp(b * Day),  # Exponential function
  fixed = a + b ~ Plant.Info,  # a and b vary by treatment (Plant.Info)
  random = a ~ 1 | Plant.Name,  # Random effect for initial size by plant
  start = start_vals,  # Provide starting values for each level
  data = df_model
)

# Show the summary
summary(lin_lmer)
summary(log_lmer)
summary(exp_model)

