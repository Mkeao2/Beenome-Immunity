


#===========
#Fit GAMs -- DO NOT USE BELOW CODE - look at 03_GAM fits first
#===========

#pull out one species to test
xylocopa <- bee_gdd_filtered %>%
  filter(species == "Xylocopa sonorina") 

xylocopa_weekly <- xylocopa %>%
  count(year, week, name = "n") %>%
  arrange(year, week)

xylocopa_expanded <- xylocopa_weekly %>%
  uncount(n)


#look at histogram to make hypotheses
ggplot(xylocopa, aes(x = week)) +
  geom_histogram(binwidth = 1) +
  scale_x_continuous(breaks = seq(0, 52, 4)) +
  labs(
    x = "Week",
    y = "Number of observations",
    title = "Xylocopa sonorinia — weekly observations"
  ) +
  theme_classic()


#gaussian mixture model assuming equal split between groups, means of week 15 and week 28, and sigma of 1

set.seed(123)
xylocopa_mix2 <- normalmixEM(
  xylocopa_expanded$week,
  lambda = 0.5,
  mu = c(15, 28),
  sigma = 1
)

summary(xylocopa_mix2)

xylocopa_mix2$mu
xylocopa_mix2$sigma
xylocopa_mix2$lambda

#density plot of distributions
plot(xylocopa_mix2, which = 2)

#now repeat for other distributions and compare BIC for each. How to automate this? 
#make a dataframe of hypotheses to test and then automate it to run through all of them!

#make data frame with posterior probability of each data point belonging to each flight period
xylocopa_post <- as.data.frame(xylocopa_mix2$posterior)


#add year and week to data set of posterior probabilities for each observation belonging to each flight period
xylocopa_post$year <- xylocopa_expanded$year
xylocopa_post$week <- xylocopa_expanded$week


#filter to only observations with high probability of belonging to second flight period
xylocopa_second <- xylocopa_post %>%
  filter(comp.2 > 0.999)


xylocopa_week_summary <- xylocopa_post %>%
  group_by(week) %>%
  summarise(
    n = n(),
    mean_comp1 = mean(comp.1),
    mean_comp2 = mean(comp.2),
    min_comp2 = min(comp.2),
    max_comp2 = max(comp.2)
  ) %>%
  arrange(week)

xylocopa_week_summary



#=======================
#Test adapted from Fagard-Jenkins et al.
#=======================

# Note: this code has been modified from
# Fagard-Jenkin C (2022). rGAI: Generalised Abundance Index for Seasonal Invertibrates.
# R package version 1.0.
# https://github.com/calliste-fagard-jenkin/rGAI/tree/master/examples
#
# Modification:
# Model selection is now focused on 1, 2, or 3+ curves.
# B = 3 is used as the threshold for the 3+ category.
#
# Author E. B. Dennis

# Load packages
library(rGAI)
library(ggplot2)
library(dplyr)

# Read in example data for Small Copper
data("smallcopper_data")
head(smallcopper_data)


# ============================================================
# Summarise and plot observed count data
# ============================================================

count_summary <- smallcopper_data %>%
  group_by(occasion) %>%
  summarise(
    mean = mean(count, na.rm = TRUE),
    lower = quantile(count, 0.05, na.rm = TRUE),
    upper = quantile(count, 0.95, na.rm = TRUE)
  )

ggplot(count_summary, aes(occasion, mean)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper)) +
  geom_line() +
  ylab("Count") +
  xlab("Occasion (week)") +
  theme_classic() +
  theme(text = element_text(size = 18)) +
  scale_x_continuous(breaks = seq(0, 25, 5))


# ============================================================
# FIT MODELS
# ============================================================
#
# We are interested in:
#
#   B = 1  -> 1 curve
#   B = 2  -> 2 curves
#   B = 3  -> 3+ curves
#
# We retain the original Poisson models for B = 1, 2 and 3.
# We do NOT fit B = 4 or B = 5.
#
# ============================================================


# ------------------------------------------------------------
# 1. B = 1 curve, Poisson distribution
# ------------------------------------------------------------

starting_guesses1 <- list(
  mu = 13,
  sigma = 2
)

transformed_starting_guesses1 <- transform_starting_values(
  starting_values = starting_guesses1,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 1),
  DF = smallcopper_data
)

GAI_B1_P <- fit_GAI(
  start = transformed_starting_guesses1,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 1),
  verbose = TRUE,
  hessian = TRUE
)


# ------------------------------------------------------------
# 2. B = 2 curves, shared sigma, Poisson distribution
# ------------------------------------------------------------

starting_guesses2 <- list(
  mu = c(7, 20),
  sigma = 2,
  w = c(0.2, 0.8),
  shared_sigma = TRUE
)

transformed_starting_guesses2 <- transform_starting_values(
  starting_values = starting_guesses2,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 2, shared_sigma = TRUE),
  DF = smallcopper_data
)

GAI_B2_P <- fit_GAI(
  start = transformed_starting_guesses2,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 2, shared_sigma = TRUE),
  verbose = TRUE,
  hessian = TRUE
)


# ------------------------------------------------------------
# 3. B = 3 curves, shared sigma, Poisson distribution
# ------------------------------------------------------------
#
# B = 3 is used as the threshold for the "3+" category.
#
# ------------------------------------------------------------

starting_guesses3 <- list(
  mu = c(8, 17, 25),
  sigma = 2,
  w = c(0.3, 0.3, 0.4),
  shared_sigma = TRUE
)

transformed_starting_guesses3 <- transform_starting_values(
  starting_values = starting_guesses3,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 3, shared_sigma = TRUE),
  DF = smallcopper_data
)

GAI_B3_P <- fit_GAI(
  start = transformed_starting_guesses3,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "P",
  options = list(B = 3, shared_sigma = TRUE),
  verbose = TRUE,
  hessian = TRUE
)


# ============================================================
# OTHER DISTRIBUTIONS
# ============================================================
#
# These are retained from the original code because they test
# the distributional assumptions for the B = 3 model.
#
# They are NOT additional curve-number models.
#
# ============================================================


# ------------------------------------------------------------
# B = 3, Zero-inflated Poisson
# ------------------------------------------------------------

starting_guesses4 <- list(
  mu = c(8, 17, 25),
  sigma = 2,
  w = c(0.3, 0.3, 0.4),
  shared_sigma = TRUE
)

transformed_starting_guesses4 <- transform_starting_values(
  starting_values = starting_guesses4,
  a_choice = "mixture",
  dist_choice = "ZIP",
  options = list(B = 3, shared_sigma = TRUE),
  DF = smallcopper_data
)

GAI_B3_ZIP <- fit_GAI(
  start = transformed_starting_guesses4,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "ZIP",
  options = list(B = 3, shared_sigma = TRUE),
  verbose = TRUE,
  hessian = TRUE
)


# ------------------------------------------------------------
# B = 3, negative-binomial, shared sigma
# ------------------------------------------------------------

starting_guesses5 <- list(
  mu = c(8, 17, 25),
  sigma = 2,
  w = c(0.3, 0.3, 0.4),
  shared_sigma = TRUE
)

transformed_starting_guesses5 <- transform_starting_values(
  starting_values = starting_guesses5,
  a_choice = "mixture",
  dist_choice = "NB",
  options = list(B = 3, shared_sigma = TRUE),
  DF = smallcopper_data
)

GAI_B3_NB <- fit_GAI(
  start = transformed_starting_guesses5,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "NB",
  options = list(B = 3, shared_sigma = TRUE),
  verbose = TRUE,
  hessian = TRUE
)


# ------------------------------------------------------------
# B = 3, negative-binomial, separate sigma
# ------------------------------------------------------------

starting_guesses6 <- list(
  mu = c(8, 17, 25),
  sigma = c(2, 2, 2),
  w = c(0.3, 0.3, 0.4),
  shared_sigma = FALSE
)

transformed_starting_guesses6 <- transform_starting_values(
  starting_values = starting_guesses6,
  a_choice = "mixture",
  dist_choice = "NB",
  options = list(B = 3, shared_sigma = FALSE),
  DF = smallcopper_data
)

GAI_B3_NB_sig <- fit_GAI(
  start = transformed_starting_guesses6,
  DF = smallcopper_data,
  a_choice = "mixture",
  dist_choice = "NB",
  options = list(B = 3, shared_sigma = FALSE),
  verbose = TRUE,
  hessian = TRUE
)


# ============================================================
# MODEL COMPARISON
# ============================================================
#
# First compare the number of curves using the Poisson models.
#
# 1 = one curve
# 2 = two curves
# 3 = three or more curves
#
# ============================================================

curve_comparison <- data.frame(
  curves = c("1", "2", "3+"),
  npar = c(
    length(GAI_B1_P$par),
    length(GAI_B2_P$par),
    length(GAI_B3_P$par)
  ),
  AIC = c(
    AIC(GAI_B1_P),
    AIC(GAI_B2_P),
    AIC(GAI_B3_P)
  )
)

curve_comparison$deltaAIC <-
  curve_comparison$AIC - min(curve_comparison$AIC)

curve_comparison


# ============================================================
# Determine the preferred number-of-curve category
# ============================================================

best_curve_category <-
  curve_comparison$curves[
    which.min(curve_comparison$AIC)
  ]

best_curve_category


# ============================================================
# Compare distributions for the selected 3-curve model
# ============================================================
#
# This part is retained from the original analysis.
#
# ============================================================

distribution_comparison <- data.frame(
  model = c(
    "B = 3 Poisson",
    "B = 3 ZIP",
    "B = 3 NB shared sigma",
    "B = 3 NB separate sigma"
  ),
  npar = c(
    length(GAI_B3_P$par),
    length(GAI_B3_ZIP$par),
    length(GAI_B3_NB$par),
    length(GAI_B3_NB_sig$par)
  ),
  AIC = c(
    AIC(GAI_B3_P),
    AIC(GAI_B3_ZIP),
    AIC(GAI_B3_NB),
    AIC(GAI_B3_NB_sig)
  )
)

distribution_comparison$deltaAIC <-
  distribution_comparison$AIC -
  min(distribution_comparison$AIC)

distribution_comparison


# ============================================================
# Best model
# ============================================================
#
# If the B = 3 NB model with separate sigma is the preferred
# biological/distributional model, use GAI_B3_NB_sig below.
#
# ============================================================

best_model <- GAI_B3_NB_sig

summary(best_model)

plot(best_model)

transform_output(best_model)


# ============================================================
# Parametric bootstrap
# ============================================================

best_GAI_boot <- bootstrap(
  best_model,
  R = 500,
  refit = FALSE,
  alpha = 0.05
)

best_GAI_boot$par


# ============================================================
# Predicted average count per occasion
# ============================================================

best_GAI_wcount <- data.frame(
  Week = 1:26,
  avcount =
    transform_output(
      best_model,
      DF = smallcopper_data[1, ],
      provide_A = TRUE
    )$A[1, ] *
    mean(best_model$N)
)


# Add 5% and 95% quantiles for predicted counts

best_GAI_wcount$predcount_upper <-
  apply(
    best_model$N * best_model$A,
    2,
    quantile,
    0.95
  )

best_GAI_wcount$predcount_lower <-
  apply(
    best_model$N * best_model$A,
    2,
    quantile,
    0.05
  )


# ============================================================
# Final plot
# ============================================================

ggplot(count_summary, aes(occasion, mean)) +
  geom_point(size = 2) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper)
  ) +
  geom_line(
    aes(Week, avcount),
    data = best_GAI_wcount,
    col = "blue",
    size = 1
  ) +
  geom_ribbon(
    aes(
      Week,
      avcount,
      ymin = predcount_lower,
      ymax = predcount_upper
    ),
    alpha = 0.3,
    fill = "blue",
    data = best_GAI_wcount
  ) +
  ylab("Count") +
  xlab("Occasion (week)") +
  theme_classic() +
  theme(text = element_text(size = 18)) +
  scale_x_continuous(
    breaks = seq(0, 25, 5)
  )






  
  


  