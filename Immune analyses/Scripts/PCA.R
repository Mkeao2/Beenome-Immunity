
library(tidyverse)
library(dplyr)
library(readr)
library(vegan)


# Read orthogroup totals
og_counts <- read.csv("Data Files/orthogroup_counts.csv")
orthogroups <- read_tsv("Data Files/OLD data/Orthogroups.tsv")

family_map <- read.csv("Data Files/Familiesm.csv")
diet_map <- read.csv("Data Files/Trait Data/Diet.csv")
nesting_map <- read.csv("Data Files/Trait Data/Nesting_Position.csv")
sociality_map <- read.csv("Data Files/Trait Data/Traitdata10.26.csv")


immune_og <- read_csv("Data Files/Immune_OGs.csv")

#note : wont read in properly. Do it manually by point and click
orthogroups_species_matrix <- ("Data Files/Orthogroups.GeneCountbyTaxa.tsv")


# -------------------------------------------
# Transform counts to presence/absence matrix
# -------------------------------------------

OGs <- immune_og[,1]
names(OGs)[names(OGs) == "Orthogroups"] <- "Orthogroup"

filtered_immune_OGs <- orthogroups_species_matrix %>%
  filter(.data$Orthogroup %in% unlist(.env$OGs))


#remove outliers and ref species
#presence_mat <- presence_mat[!rownames(presence_mat) %in% c("Drosophila_melanogaster"), ]

# Remove Orthogroup column and convert all counts to numeric
og_matrix <- filtered_immune_OGs %>%
  select(-Orthogroup) %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# Transpose so species are rows and orthogroups are columns
rownames(og_matrix) <- filtered_immune_OGs$Orthogroup
og_matrix <- t(og_matrix)

# Calculate Bray-Curtis dissimilarity
bray_dist <- vegdist(og_matrix, method = "bray")


# ----------------------------
# PCoA
# ----------------------------
pcoa <- cmdscale(bray_dist, eig = TRUE, k = 2)

# Extract scores
scores <- as.data.frame(pcoa$points)
scores$Species <- rownames(scores)
colnames(scores)[1:2] <- c("PCoA1", "PCoA2")

scores2 <- left_join(scores, sociality_map, by = "Species")

#remove non-bee species
scores3 <- scores2[-c(256, 90, 17, 233, 55), ]

# Variance explained# Variance explainedSociality
var_exp <- round(pcoa$eig / sum(pcoa$eig) * 100, 1)

# ----------------------------
# PERMANOVA
# ----------------------------
# Distance matrix in ordination space
ord_dist <- dist(scores3[, c("PCoA1", "PCoA2")])

# PERMANOVA
adonis2(ord_dist ~ sociality_map, data = scores3, permutations = 999)

# ----------------------------
# Plot
# ----------------------------
  
ggplot(scores3, aes(PCoA1, PCoA2, color = flagship_sociality, label = flagship_sociality)) +
  geom_point(size = 2) +
  #geom_text(vjust = -0.6, size = 3) +
  theme_bw() +
  labs(
    title = "PCoA of Gene Overlap by Sociality - Immune Orthogroups",
    x = paste0("PCoA1 (", var_exp[1], "%)"),
    y = paste0("PCoA2 (", var_exp[2], "%)"),
    color = "Nesting Substrate"
  ) + 
  annotate("text", x = 0.020, y = 0.05,
           label = "R^2 == 0.02", 
           parse = TRUE) +
  annotate("text", x = 0.020, y = 0.037,
           label = "P == 0.77", 
           parse = TRUE)
           hjust = 0.1, vjust = 1)


#Zoom in on clusters
ggplot(scores2, aes(PCoA1, PCoA2, color = Family)) +
  geom_point(size = 2) +
  coord_cartesian(xlim = c(-0.02, 0.01), ylim = c(-0.05, 0.04)) +
  theme_bw() +
  labs(
    title = "PCoA of Gene Overlap by Sociality",
    x = paste0("PCoA1 (", var_exp[1], "%)"),
    y = paste0("PCoA2 (", var_exp[2], "%)"),
    color = "Sociality"
  ) 




