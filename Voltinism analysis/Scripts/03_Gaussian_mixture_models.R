# ================================
# VOLTINISM ANALYSIS PIPELINE
#================================
library(dplyr)
library(lubridate)
library(mgcv)
library(ggplot2)

#-------------------------------
#combine GDD and GIBIF data
#-------------------------------
# Load complete GBIF dataset
gbif <- fread("BeeDBC_Filtered.csv")

# Assign the same row IDs used by the GDD script
gbif[, observation_id := .I]

# Read all annual GDD files
gdd_files <- list.files(
  "GDD_data_updated",
  pattern = "^bee_gdd_[0-9]{4}\\.csv$",
  full.names = TRUE
)

# Read only the columns needed for joining
gdd <- rbindlist(
  lapply(gdd_files, function(f) {
    fread(
      f,
      select = c(
        "observation_id",
        "cumulative_gdd",
        "gdd_status"
      )
    )
  })
)

# Join GDD onto the complete GBIF dataset
gbif <- merge(
  gbif,
  gdd,
  by = "observation_id",
  all.x = TRUE,
  sort = FALSE
)

# Save combined dataset
fwrite(
  gbif,
  "GBIF_with_GDD.csv"
)

#filter observations to +/-5 longitudinal degrees of samples.
#we also need to filter out samples that do not have GDD data

GBIF_GDD <- fread("GBIF_with_GDD.csv")

Beenome_lat_long <- read.csv2("Source data files/beenome_latlong.csv", sep = ',')

#create geographic boundaries
sample_coordinates <- Beenome_lat_long %>%
  select(
    species,
    sample_lat = sample_lat,
    sample_long = longitude
  ) %>%
 distinct() %>%
  mutate(
    sample_lat = as.numeric(sample_lat),
    sample_long = as.numeric(sample_long),
    lat_min = sample_lat - 5,
    lat_max = sample_lat + 5,
    lon_min = sample_long - 5,
    lon_max = sample_long + 5
  )

# Keep GBIF observations within 5 degrees
# of at least one Beenome sample of the same species
bee_geo_filtered <- GBIF_GDD %>%
  semi_join(
    sample_coordinates,
    by = join_by(
      species,
      between(decimalLatitude, lat_min, lat_max),
      between(decimalLongitude, lon_min, lon_max)
    )
  )

# Keep only observations with valid GDD
bee_gdd_filtered <- bee_geo_filtered %>%
  filter(
    gdd_status == "ok",
    !is.na(cumulative_gdd),
    is.finite(cumulative_gdd)
  )

# Remove duplicate occurrence IDs
bee_gdd_filtered <- bee_gdd_filtered %>%
  mutate(
    occurrenceID = na_if(trimws(occurrenceID), "")
  ) %>%
  filter(is.na(occurrenceID) | !duplicated(occurrenceID))

# Check remaining observations and species
bee_gdd_filtered %>%
  summarise(
    observations = n(),
    species = n_distinct(species),
    min_gdd = min(cumulative_gdd),
    max_gdd = max(cumulative_gdd)
  )

fwrite(bee_gdd_filtered, "Bee_GDD_data_geofiltered.csv")

#-------------------------------
#Group by basis of record
#-------------------------------

bee_gdd_filtered %>%
  count(basisOfRecord, sort = TRUE) %>%
  mutate(percent = round(100 * n / sum(n), 2))


#make new column grouping Material_sample, occurrence, and preserved specimen
#filter out material_citation
#human_observation is it's own category, making the new column binary
bee_gdd_filtered <- bee_gdd_filtered %>%
  filter(
    is.na(basisOfRecord) |
      toupper(trimws(basisOfRecord)) != "MATERIAL_CITATION"
  ) %>%
  mutate(
    record_type = case_when(
      toupper(trimws(basisOfRecord)) %in% c(
        "OCCURRENCE",
        "MATERIAL_SAMPLE",
        "PRESERVED_SPECIMEN"
      ) ~ "Specimen_Occurrence",
      TRUE ~ as.character(basisOfRecord)
    )
  )

# Check the new distribution
bee_gdd_filtered %>%
  count(record_type, sort = TRUE) %>%
  mutate(percent = round(100 * n / sum(n), 2))


#------------------------------------------------------
#make histograms for sanity checks
#------------------------------------------------------

species_list <- sort(unique(na.omit(bee_gdd_filtered$species)))

pdf("bee_GDD_histograms.pdf", width = 9, height = 6)

for (sp in species_list) {
  
  species_data <- bee_gdd_filtered %>%
    filter(
      species == sp,
      is.finite(cumulative_gdd)
    )
  
  p <- ggplot(species_data, aes(x = cumulative_gdd)) +
    geom_histogram(
      binwidth = 50,
      fill = "steelblue",
      color = "white"
    ) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 10)
    ) +
    labs(
      x = "Cumulative growing degree days (°C-days)",
      y = "Number of observations",
      title = paste(sp, "— GDD distribution")
    ) +
    theme_classic()
  
  print(p)
}

dev.off()

#--------------------------------------------------
# Is the data multimodal? Simple test before modeling
#--------------------------------------------------

set.seed(123)

modality_results <- Bee_GDD_data_geofiltered %>%
  filter(!is.na(cumulative_gdd)) %>%
  group_by(species) %>%
  summarise(
    n = n(),
    p_value = if (n() >= 30 && n_distinct(cumulative_gdd) > 2) {
      modetest(cumulative_gdd, mod0 = 1, B = 500)$p.value
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(
    modality = case_when(
      is.na(p_value) ~ "Not tested",
      p_value < 0.05 ~ "Multimodal",
      TRUE ~ "Unimodal"
    )
  )

modality_results <- modality_results %>%
  mutate(
    p_adjusted = p.adjust(p_value, method = "BH"),
    modality_adjusted = case_when(
      is.na(p_adjusted) ~ "Not tested",
      p_adjusted < 0.05 ~ "Multimodal",
      TRUE ~ "No evidence of multimodality"
    )
  )

modality_results %>%
  count(modality_adjusted)


#===========
#Fit GMMs 
#===========
library(dplyr)
library(tidyr)
library(purrr)
library(mclust)
library(readr)

set.seed(123)

# --------------------------------------------------
# 1. Settings
# --------------------------------------------------

min_support <- 0.0
trim_tails <- FALSE  # Change to TRUE to remove extreme observations
trim_fraction <- 0.00

# --------------------------------------------------
# 2. Prepare data
# --------------------------------------------------

bee_model_data <- bee_gdd_filtered %>%
  dplyr::filter(
    !is.na(species),
    is.finite(cumulative_gdd),
    basisOfRecord == "PRESERVED_SPECIMEN"
  )


# Optional: trim earliest and latest observations
if (trim_tails) {
  bee_model_data <- bee_model_data %>%
    dplyr::group_by(species) %>%
    dplyr::filter(
      cumulative_gdd >= quantile(cumulative_gdd, trim_fraction),
      cumulative_gdd <= quantile(cumulative_gdd, 1 - trim_fraction)
    ) %>%
    dplyr::ungroup()
}

# Standardize GDD within each species
bee_model_data <- bee_model_data %>%
  dplyr::group_by(species) %>%
  dplyr::mutate(
    scaled_gdd = as.numeric(scale(cumulative_gdd))
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(is.finite(scaled_gdd))

# --------------------------------------------------
# 3. Fit models and calculate component support
# --------------------------------------------------

fit_bee_models <- function(x) {
  
  x <- x[is.finite(x)]
  
  if (length(x) < 10 || length(unique(x)) < 3) {
    return(NULL)
  }
  
  # Fit all candidate models and obtain BIC matrix
  bic_fit <- tryCatch(
    mclust::mclustBIC(
      x,
      G = 1:3,
      modelNames = c("E", "V"),
      verbose = FALSE
    ),
    error = function(e) {
      message("mclustBIC error: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(bic_fit)) return(NULL)
  
  # Rows = component counts; columns = E/V
  bic <- as.data.frame(as.table(bic_fit))
  
  names(bic) <- c(
    "components",
    "variance_model",
    "BIC"
  )
  
  bic <- bic %>%
    dplyr::mutate(
      components = as.integer(as.character(components)),
      variance_model = as.character(variance_model),
      BIC = as.numeric(BIC)
    ) %>%
    dplyr::filter(
      !is.na(components),
      is.finite(BIC)
    )
  
  if (nrow(bic) == 0) return(NULL)
  
  # Calculate minimum component proportion
  bic$min_component_support <- purrr::map2_dbl(
    bic$components,
    bic$variance_model,
    function(k, variance_type) {
      
      candidate <- tryCatch(
        mclust::Mclust(
          x,
          G = k,
          modelNames = variance_type,
          verbose = FALSE
        ),
        error = function(e) {
          message(
            "Candidate fit failed (G=", k,
            ", model=", variance_type, "): ",
            conditionMessage(e)
          )
          NULL
        }
      )
      
      if (is.null(candidate)) return(NA_real_)
      
      min(candidate$parameters$pro)
    }
  )
  
  # Apply minimum component support
  bic <- bic %>%
    dplyr::mutate(
      supported = is.finite(min_component_support) &
        min_component_support >= min_support,
      
      # Higher BIC is better in mclust
      delta_BIC = max(BIC) - BIC,
      
      best_supported_model = FALSE
    )
  
  # Select highest-BIC supported model
  if (any(bic$supported)) {
    
    best_row <- which.max(
      replace(
        bic$BIC,
        !bic$supported,
        -Inf
      )
    )
    
    bic$best_supported_model[best_row] <- TRUE
  }
  
  bic
}

# --------------------------------------------------
# 4. Fit models for every species
# --------------------------------------------------

bee_models <- bee_model_data %>%
  dplyr::group_by(species) %>%
  tidyr::nest() %>%
  dplyr::mutate(
    n = purrr::map_int(data, nrow),
    
    bic_comparison = purrr::map2(
      data,
      species,
      ~ {
        result <- fit_bee_models(.x$scaled_gdd)
        
        if (is.null(result)) {
          message("No usable models for: ", .y)
        }
        
        result
      }
    )
  ) %>%
  dplyr::ungroup()

# Check how many species produced results
cat(
  "Species analyzed:", nrow(bee_models), "\n",
  "Species with model results:",
  sum(!purrr::map_lgl(bee_models$bic_comparison, is.null)),
  "\n"
)

# Stop with an informative message if all models failed
if (all(purrr::map_lgl(bee_models$bic_comparison, is.null))) {
  stop(
    "All species returned NULL. Check the mclust error messages above."
  )
}

# --------------------------------------------------
# 5. Extract all BIC comparisons
# --------------------------------------------------

bee_BIC_results <- bee_models %>%
  dplyr::select(species, n, bic_comparison) %>%
  tidyr::unnest(bic_comparison) %>%
  dplyr::arrange(species, components, variance_model)

print(bee_BIC_results, n = Inf)

# --------------------------------------------------
# 6. Select best supported model for each species
# --------------------------------------------------

bee_model_results <- bee_BIC_results %>%
  dplyr::filter(best_supported_model) %>%
  dplyr::transmute(
    species,
    n,
    best_components = components,
    variance_model,
    BIC,
    delta_BIC,
    min_component_support
  ) %>%
  dplyr::arrange(species)

print(bee_model_results, n = Inf)

# --------------------------------------------------
# 7. Save BIC results
# --------------------------------------------------

write.csv(
  bee_BIC_results,
  "bee_BIC_results_with_support.csv",
  row.names = FALSE
)

write.csv(
  bee_model_results,
  "bee_model_results_with_support.csv",
  row.names = FALSE
)

# --------------------------------------------------
# 8. Load published voltinism data
# --------------------------------------------------

published <- readr::read_csv(
  "Source data files/published_data.csv",
  show_col_types = FALSE
) %>%
  dplyr::mutate(
    `Published data` = trimws(`Published data`),
    Voltinism = trimws(Voltinism),
    Voltinism = dplyr::case_when(
      tolower(Voltinism) == "univoltine" ~ "Univoltine",
      tolower(Voltinism) %in% c(
        "bivoltine",
        "trivoltine",
        "multivoltine"
      ) ~ "Multivoltine",
      TRUE ~ NA_character_
    )
  )

# --------------------------------------------------
# 9. Compare models with published voltinism
# --------------------------------------------------

comparison <- bee_model_results %>%
  dplyr::mutate(
    species = trimws(species),
    
    predicted_voltinism = dplyr::case_when(
      best_components == 1 ~ "Univoltine",
      best_components >= 2 ~ "Multivoltine",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::inner_join(
    published,
    by = c("species" = "Published data")
  ) %>%
  dplyr::mutate(
    agreement = dplyr::case_when(
      is.na(predicted_voltinism) | is.na(Voltinism) ~ NA_character_,
      predicted_voltinism == Voltinism ~ "Yes",
      TRUE ~ "No"
    )
  ) %>%
  dplyr::select(
    species,
    Voltinism,
    predicted_voltinism,
    best_components,
    min_component_support,
    agreement
  ) %>%
  dplyr::arrange(species)

print(comparison, n = Inf)

# --------------------------------------------------
# 10. Overall agreement
# --------------------------------------------------

agreement_summary <- comparison %>%
  dplyr::summarise(
    total_species = n(),
    agree = sum(agreement == "Yes", na.rm = TRUE),
    disagree = sum(agreement == "No", na.rm = TRUE),
    percent_agreement = if (sum(!is.na(agreement)) > 0) {
      round(100 * mean(agreement == "Yes", na.rm = TRUE), 2)
    } else {
      NA_real_
    }
  )


# --------------------------------------------------
# 11. Save comparison
# --------------------------------------------------

write.csv(
  comparison,
  "voltinism_comparison_with_support.csv",
  row.names = FALSE
)

# --------------------------------------------------
# 12. Diagnostics
# --------------------------------------------------

cat(
  "\nSpecies analyzed:", nrow(bee_models),
  "\nSpecies with selected models:", nrow(bee_model_results),
  "\nSpecies matched to published data:", nrow(comparison),
  "\nCandidate models passing support threshold:",
  sum(bee_BIC_results$supported),
  "\n"
)

# Published species without selected models
unmatched_published <- published %>%
  dplyr::anti_join(
    bee_model_results,
    by = c("Published data" = "species")
  )

print(unmatched_published, n = Inf)

