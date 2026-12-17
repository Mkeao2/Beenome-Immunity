#=========================
#set up and data filtering
#=========================
setwd("~/Downloads/Beenome projects")

library(tidyverse)
library(brms)
library(dplyr)
library(data.table)
library(ape)
library(geiger)
library(cmdstanr)

sociality_data <- fread("Voltinism analysis/Source data files/Social_traits.csv")
voltinism_data <- fread("Voltinism analysis/Source data files/Published_voltinism.csv")
social_ogs <- fread("Immune analyses/Source data/Social_OGs.csv") 
ortho_counts <- fread("Immune analyses/Source data/Orthogroups.GeneCountbyTaxa.tsv")
tree <- read.tree("Voltinism analysis/Output data files/trimmed_tree.tre")

#filter all orthogroups file to just social orthogroup counts
#filtered_ortho_counts <- ortho_counts %>%
 # filter(Orthogroup %in% social_ogs$Orthogroup)

# Pivot from wide (orthogroups x species) to long (one row per observation)
filtered_ortho_counts_long <- ortho_counts %>%
  pivot_longer(
    cols = -Orthogroup,
    names_to = "Species",
    values_to = "ortho_count"
  )

# Join counts with species-level trait data, only keeping rows for species with trait data
model_df <- filtered_ortho_counts_long %>%
  inner_join(sociality_data, by = "Species", na_matches = "never") %>%
  mutate(
    Species = Species,                      # Duplicate column for phylogenetic covariance
    Orthogroup = as.factor(Orthogroup),
    Species = as.factor(Species),
    Sociality = as.factor(Sociality_simplified)
  )

#Remove orthogroups with zero variance 
model_df <- model_df %>%
  group_by(Orthogroup) %>%
  filter(var(ortho_count) > 0) %>%
  ungroup() %>%
  droplevels()

#remove Unknown values
model_df <- model_df %>%
  filter(Sociality!= "Unknown")

model_df$Sociality <- droplevels(model_df$Sociality)

# Remove species from the data that are absent from the tree
model_df <- model_df %>%
  filter(Species %in% tree$tip.label) %>%
  droplevels()

# Remove species from the tree that are absent from the data
species_to_drop <- setdiff(
  tree$tip.label,
  unique(model_df$Species)
)

trimmed_tree <- drop.tip(tree, species_to_drop)

# Generate phylogenetic correlation matrix
A <- ape::vcv.phylo(trimmed_tree, corr = TRUE)

# Match factor levels to the correlation matrix
model_df$Species <- factor(
  model_df$Species,
  levels = rownames(A)
)

#=================
#Bayes modeling - Is orthogroup count related to categorical traits?
#=================

# Fit hurdle poisson model
priors_hurdle <- c(
  prior(normal(-2, 1), class = "Intercept"),
  prior(normal(0, 0.5), class = "b"),
  prior(exponential(2), class = "sd"),
  prior(lkj(2), class = "cor"),
  
  prior(normal(-3, 1), class = "Intercept", dpar = "hu"),
  prior(normal(0, 0.5), class = "b", dpar = "hu")
)

fit_hurdle <- brm(
  formula = brms::bf(
    ortho_count ~ 1 + Sociality_simplified +
      (1 + Sociality_simplified | Orthogroup) +
      (1 | gr(Species, cov = A)),
    
    hu ~ 1 + Sociality_simplified +
      (1 | Orthogroup) +
      (1 | gr(Species, cov = A))
  ),
  data = model_df,
  data2 = list(A = A),
  family = hurdle_poisson(),
  prior = priors_hurdle,
  iter = 2000,
  warmup = 1000,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 12
  ),
  backend = "cmdstanr",
  seed = 123
)

#=================
#Check model fit and view top orthogroup slopes
#=================

#Check rootogram
pp_check(fit_hurdle, type = "rootogram") 

#Check summary & extract per-orthogroup slopes
summary(fit_hurdle)

og_effects <- coef(fit_hurdle)$Orthogroup[
  , , "voltinism_cont"
] %>%
  as.data.frame() %>%
  rownames_to_column("Orthogroup") %>%
  mutate(
    rate_ratio = exp(Estimate),
    lower_ratio = exp(Q2.5),
    upper_ratio = exp(Q97.5),
    supported = Q2.5 > 0 | Q97.5 < 0
  ) %>%
  arrange(desc(abs(Estimate)))



