# ================================
# VOLTINISM ANALYSIS PIPELINE
#================================
library(dplyr)
library(lubridate)
library(mgcv)
library(ggplot2)
library(data.table)
library(readr)
library(arrow)
library(purrr)
library(tibble) 
library(sf)
library(broom)
library(yardstick)

setwd("~/Downloads/Beenome projects")
obs_final <- fread(file = "Voltinism analysis/Output data files/04_Bee_obs_GDD.csv")
voltinism <- fread(file = "Voltinism analysis/Source data files/Published_voltinism.csv")
species_list <- fread(file = "Voltinism analysis/Source data files/Social_traits.csv")


# Keep only observations with valid GDD 
bee_gdd_filtered <- obs_final %>%
  filter(
    era5_status == "ok", 
    is.finite(era5_gdd_c_days)
  ) %>%
  rename(cumulative_gdd = era5_gdd_c_days)

# Remove duplicate occurrence IDs
bee_gdd_filtered <- bee_gdd_filtered %>%
  mutate(
    occurrenceID = na_if(trimws(occurrenceID), "")
  ) %>%
  filter(is.na(occurrenceID) | !duplicated(occurrenceID))


#====================
#Fit GAMs
#====================

# Calculate data availability metrics to create cuttoff points
bin_width <- 25

species_data_quality <- bee_gdd_filtered %>%
  filter(is.finite(cumulative_gdd)) %>%
  mutate(
    collection_date = make_date(year, month, day),
    gdd_bin = floor(cumulative_gdd / bin_width) * bin_width + (bin_width / 2)
  ) %>%
  group_by(species) %>%
  summarise(
    total_observations = n(),
    unique_dates = n_distinct(collection_date, na.rm = TRUE),
    unique_years = n_distinct(year, na.rm = TRUE),
    unique_gdd_bins = n_distinct(gdd_bin),
    max_count = max(table(gdd_bin)),
    bins_with_5 = sum(table(gdd_bin) >= 5),
    .groups = "drop"
  ) %>%
  filter(                  
    total_observations >= 75,
    unique_gdd_bins >= 20,
    max_count >= 20,
    bins_with_5 >= 5
  )

tropical_summary <- bee_gdd_filtered %>%
  filter(is.finite(decimalLatitude)) %>%
  group_by(species) %>%
  summarise(
    total_observations = n(),
    tropical_observations = sum(abs(decimalLatitude) <= 23.44),
    tropical_proportion = mean(abs(decimalLatitude) <= 23.44),
    .groups = "drop"
  ) %>%
  mutate(
    distribution = case_when(
      tropical_proportion >= 0.90 ~ "Predominantly tropical",
      tropical_proportion >= 0.10 ~ "Mixed",
      TRUE ~ "Predominantly extratropical"
    )
  ) %>%
  arrange(desc(tropical_proportion))

# Identify species with more than 30% tropical observations
tropical_species <- tropical_summary %>%
  filter(tropical_proportion > 0.30) %>%
  pull(species)

# Remove tropical species and species failing quality criteria
bee_gdd_filtered_temperate <- bee_gdd_filtered %>%
  filter(
    is.finite(cumulative_gdd),
    species %in% species_data_quality$species,
    !species %in% tropical_species
  )

fwrite(bee_gdd_filtered_temperate, "Voltinism analysis/Output data files/05_Temperate_filtered_species.csv")
#--------------------------
# Aggregate observations into 25 GDD bins
#--------------------------
bee_gdd_filtered_temperate <- fread("Voltinism analysis/Output data files/05_Temperate_filtered_species.csv")

set.seed(123)
bin_width <- 25

exact_coords_gdd <- bee_gdd_filtered_temperate %>%
  filter(!is.na(cumulative_gdd), !is.na(species)) %>%
  mutate(
    gdd_bin = floor(cumulative_gdd / bin_width) *
      bin_width + (bin_width / 2)
  ) %>%
  group_by(species, gdd_bin) %>%
  summarise(
    density = n(),
    .groups = "drop"
  ) %>%
  rename(cumulative_gdd = gdd_bin)


#--------------------------
# Adaptive k settings
#--------------------------

k_values <- c(5, 10, 15, 20, 25, 30)

edf_threshold <- 0.90
k_p_threshold <- 0.05
k_index_threshold <- 1

gamma_value <- 1
n_repetitions <- 1000


#--------------------------
# Peak detection settings
#--------------------------

min_density_threshold <- 0.10
min_prominence_threshold <- 0.10
gdd_window <- 100


#--------------------------
# Function for adaptive GAM fitting
#--------------------------

fit_adaptive_gam <- function(sp_raw, sp) {
  
  # Restrict maximum k based on available data
  max_k <- min(
    max(k_values),
    n_distinct(sp_raw$cumulative_gdd),
    nrow(sp_raw) - 1
  )
  
  candidate_k <- sort(unique(c(
    k_values[k_values <= max_k],
    max_k
  )))
  
  final_result <- NULL
  
  for (k in candidate_k) {
    
    # Fit GAM
    sp_model <- tryCatch({
      
      mgcv::gam(
        log1p(density) ~ s(cumulative_gdd, bs = "cr", k = k),
        data = sp_raw,
        family = mgcv::scat(),
        method = "REML",
        gamma = gamma_value
      )
      
    }, error = function(e) {
      
      message(
        "Model failed for ", sp,
        " at k = ", k, ": ", e$message
      )
      
      NULL
    })
    
    if (is.null(sp_model)) next
    
    if (!isTRUE(sp_model$converged)) next
    
    # Evaluate basis dimension
    diagnostics <- mgcv::k.check(
      sp_model,
      n.rep = n_repetitions
    )
    
    k_prime <- diagnostics[1, "k'"]
    edf <- diagnostics[1, "edf"]
    k_index <- diagnostics[1, "k-index"]
    k_p <- diagnostics[1, "p-value"]
    
    edf_fraction <- edf / k_prime
    
    # Determine whether k is adequate
    adequate_k <- isTRUE(
      edf_fraction < edf_threshold &&
        !(k_p < k_p_threshold &&
            k_index < k_index_threshold)
    )
    
    # Store most recent successful model
    final_result <- list(
      model = sp_model,
      selected_k = k,
      k_prime = k_prime,
      EDF = edf,
      edf_fraction = edf_fraction,
      k_index = k_index,
      k_p = k_p,
      adequate_k = adequate_k,
      deviance_explained = summary(sp_model)$dev.expl
    )
    
    # Stop increasing k if criteria are satisfied
    if (adequate_k) break
  }
  
  return(final_result)
}


#--------------------------
# Function to calculate peak prominence
#--------------------------

calculate_prominence <- function(i, y) {
  
  # Find nearest higher point to the left
  left_higher <- which(
    y[seq_len(i - 1)] > y[i]
  )
  
  left_boundary <- if (length(left_higher) > 0) {
    max(left_higher)
  } else {
    1
  }
  
  # Find nearest higher point to the right
  right_higher <- which(
    y[(i + 1):length(y)] > y[i]
  )
  
  right_boundary <- if (length(right_higher) > 0) {
    i + min(right_higher)
  } else {
    length(y)
  }
  
  # Identify minimum height on each side
  left_min <- min(y[left_boundary:i])
  right_min <- min(y[i:right_boundary])
  
  # Calculate prominence relative to the higher valley
  prominence <- y[i] - max(left_min, right_min)
  
  return(prominence)
}


#--------------------------
# Fit GAMs for each species
#--------------------------

corrected_pred_grid <- tibble(
  cumulative_gdd = numeric(),
  species = character(),
  predicted_fit = numeric()
)

corrected_peaks <- corrected_pred_grid

gam_models <- list()
gam_diagnostics <- list()

all_species_list <- unique(exact_coords_gdd$species)

for (sp in all_species_list) {
  
  sp_raw <- exact_coords_gdd %>%
    filter(species == sp) %>%
    arrange(cumulative_gdd)
  
  # Skip species with fewer than 8 occupied GDD bins
  if (nrow(sp_raw) < 8) next
  
  # Fit GAM using adaptive k
  result <- fit_adaptive_gam(sp_raw, sp)
  
  if (is.null(result)) next
  
  sp_model <- result$model
  
  # Store fitted model
  gam_models[[as.character(sp)]] <- sp_model
  
  # Store model diagnostics
  gam_diagnostics[[as.character(sp)]] <- tibble(
    species = sp,
    selected_k = result$selected_k,
    k_prime = result$k_prime,
    EDF = result$EDF,
    edf_fraction = result$edf_fraction,
    k_index = result$k_index,
    k_p = result$k_p,
    adequate_k = result$adequate_k,
    deviance_explained = result$deviance_explained
  )
  
  # Print model fitting progress
  message(
    sp,
    " | k = ", result$selected_k,
    " | EDF = ", round(result$EDF, 2),
    " | k-index = ", round(result$k_index, 3),
    " | Adequate k = ", result$adequate_k
  )
  
  # Predict across the observed GDD range
  sp_grid <- data.frame(
    cumulative_gdd = seq(
      min(sp_raw$cumulative_gdd),
      max(sp_raw$cumulative_gdd),
      length.out = 500
    )
  )
  
  sp_grid$species <- sp
  
  sp_grid$predicted_fit <- pmax(
    0, 
    expm1(
      predict(
        sp_model,
        newdata = sp_grid,
        type = "response"
      )
    )
  )
  
  corrected_pred_grid <- bind_rows(
    corrected_pred_grid,
    sp_grid
  )
  
  
  #---------------------------
  # Detect peaks systematically
  #---------------------------
  
  max_height <- max(
    sp_grid$predicted_fit,
    na.rm = TRUE
  )
  
  if (!is.finite(max_height) || max_height <= 0) next
  
  y <- sp_grid$predicted_fit
  x <- sp_grid$cumulative_gdd
  
  # Identify interior local maxima
  peak_indices <- which(
    diff(sign(diff(y))) == -2
  ) + 1
  
  # Require peaks to reach at least 10% of maximum height
  peak_indices <- peak_indices[
    y[peak_indices] >=
      max_height * min_density_threshold
  ]
  
  # Calculate prominence for all candidate peaks
  peak_prominences <- vapply(
    peak_indices,
    calculate_prominence,
    numeric(1),
    y = y
  )
  
  # Require prominence of at least 10% of maximum height
  peak_indices <- peak_indices[
    peak_prominences >=
      max_height * min_prominence_threshold
  ]
  
  # Prioritize highest peaks
  peak_indices <- peak_indices[
    order(y[peak_indices], decreasing = TRUE)
  ]
  
  selected_peaks <- integer(0)
  
  # Require peaks to be at least 100 GDD apart
  for (i in peak_indices) {
    
    if (
      length(selected_peaks) == 0 ||
      all(abs(x[i] - x[selected_peaks]) >= gdd_window)
    ) {
      
      selected_peaks <- c(selected_peaks, i)
      
    }
  }
  
  # Store retained peaks
  if (length(selected_peaks) > 0) {
    
    sp_peaks <- sp_grid[selected_peaks, ]
    
    corrected_peaks <- bind_rows(
      corrected_peaks,
      sp_peaks
    )
  }
}

#-----------------------------
# Model diagnostics summary
#-----------------------------
k_summary <- bind_rows(gam_diagnostics)

#-----------------------------
# Peak summary
#-----------------------------

peak_summary <- data.frame(
  species = names(gam_models)
) %>%
  left_join(
    corrected_peaks %>%
      count(species, name = "n_peaks"),
    by = "species"
  ) %>%
  mutate(
    n_peaks = coalesce(n_peaks, 0L),
    inferred_voltinism = case_when(
      n_peaks == 1 ~ "Univoltine",
      n_peaks == 2 ~ "Bivoltine",
      n_peaks >= 3 ~ "Multivoltine",
      TRUE ~ "No interior peak detected"
    )
  ) %>%
  left_join(
    voltinism %>%
      select(species, published_voltinism = Voltinism) %>%
      distinct(),
    by = "species"
  ) %>%
  left_join(
    k_summary,
    by = "species"
  )

View(peak_summary)


#-----------------------------
# Generate PDF report
#-----------------------------

output_file <- file.path(
  path.expand("~/Downloads"),
  "bee_phenology_GAM_report_log_transformed.pdf"
)

pdf(output_file, width = 11, height = 8.5)

for (sp in unique(corrected_pred_grid$species)) {
  
  sp_curves <- corrected_pred_grid %>%
    filter(species == sp)
  
  sp_peaks <- corrected_peaks %>%
    filter(species == sp)
  
  sp_raw <- exact_coords_gdd %>%
    filter(species == sp)
  
  # Retrieve sociality classification
  sp_sociality <- species_list %>%
    filter(species == sp) %>%
    pull(flagship_sociality_highest) %>%
    na.omit() %>%
    unique()
  
  # Retrieve published voltinism classification
  sp_voltinism <- voltinism %>%
    filter(species == sp) %>%
    pull(Voltinism) %>%
    na.omit() %>%
    unique()
  
  # Handle missing classifications
  sp_sociality <- if (length(sp_sociality) == 0) {
    "Unknown"
  } else {
    paste(sp_sociality, collapse = ", ")
  }
  
  sp_voltinism <- if (length(sp_voltinism) == 0) {
    "Unknown"
  } else {
    paste(sp_voltinism, collapse = ", ")
  }
  
  max_curve_height <- max(
    sp_curves$predicted_fit,
    na.rm = TRUE
  )
  
  y_upper_boundary <- max(
    max_curve_height * 1.5,
    max(sp_raw$density, na.rm = TRUE) * 1.1,
    5
  )
  
  p <- ggplot() +
    
    geom_point(
      data = sp_raw,
      aes(x = cumulative_gdd, y = density),
      color = "grey50",
      alpha = 0.5,
      size = 2.5
    ) +
    
    geom_line(
      data = sp_curves,
      aes(x = cumulative_gdd, y = predicted_fit),
      color = "blue",
      linewidth = 1.3
    ) +
    
    geom_point(
      data = sp_peaks,
      aes(x = cumulative_gdd, y = predicted_fit),
      color = "black",
      size = 4,
      shape = 21,
      fill = "gold",
      stroke = 1.5
    ) +
    
    geom_text(
      data = sp_peaks,
      aes(
        x = cumulative_gdd,
        y = predicted_fit,
        label = round(cumulative_gdd, 0)
      ),
      vjust = -1.3,
      fontface = "bold",
      size = 4.5
    ) +
    
    coord_cartesian(
      ylim = c(0, y_upper_boundary)
    ) +
    
    labs(
      title = paste("Bee phenology:", sp),
      
      subtitle = paste0(
        "Negative binomial GAM with cyclic cubic spline",
        "\nSociality: ", sp_sociality,
        " | Published voltinism: ", sp_voltinism,
        " | Detected peaks: ", nrow(sp_peaks)
      ),
      
      x = "Cumulative Growing Degree Days (GDD)",
      y = "Observation Count per 25-GDD Bin"
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      plot.title = element_text(face = "bold", size = 18),
      panel.grid.minor = element_blank()
    )
  
  print(p)
}

dev.off()

cat("PDF saved to:", output_file, "\n")







#========================
#Fit with DOY for comparison
#========================

library(dplyr)
library(lubridate)
library(ggplot2)
library(mgcv)
library(patchwork)

set.seed(123)

#-----------------------------
# DOY settings
#-----------------------------

doy_bin_width <- 2
doy_window <- 20

#-----------------------------
# Aggregate observations by DOY
#-----------------------------

exact_coords_doy <- bee_gdd_filtered_temperate %>%
  filter(
    is.finite(cumulative_gdd),
    !is.na(species)
  ) %>%
  mutate(
    date = make_date(year, month, day),
    doy = yday(date)
  ) %>%
  filter(!is.na(doy)) %>%
  mutate(
    doy_bin = floor((doy - 1) / doy_bin_width) *
      doy_bin_width + (doy_bin_width + 1) / 2
  ) %>%
  group_by(species, doy_bin) %>%
  summarise(
    density = n(),
    .groups = "drop"
  ) %>%
  rename(doy = doy_bin)

#-----------------------------
# Initialize DOY model outputs
#-----------------------------

doy_pred_grid <- tibble(
  doy = numeric(),
  species = character(),
  predicted_fit = numeric()
)

doy_peaks <- doy_pred_grid

doy_models <- list()
doy_diagnostics <- list()

# Only model species with existing GDD models
all_species_doy <- names(gam_models)

#-----------------------------
# Fit DOY GAMs
#-----------------------------

for (sp in all_species_doy) {
  
  sp_raw <- exact_coords_doy %>%
    filter(species == sp) %>%
    arrange(doy)
  
  # Skip species with fewer than 8 occupied bins
  if (nrow(sp_raw) < 8) next
  
  # Reuse existing adaptive GAM function
  model_data <- sp_raw %>%
    rename(cumulative_gdd = doy)
  
  result <- fit_adaptive_gam(model_data, sp)
  
  if (is.null(result)) next
  
  sp_model <- result$model
  
  # Store fitted model
  doy_models[[sp]] <- sp_model
  
  # Store model diagnostics
  doy_diagnostics[[sp]] <- tibble(
    species = sp,
    selected_k = result$selected_k,
    k_prime = result$k_prime,
    EDF = result$EDF,
    edf_fraction = result$edf_fraction,
    k_index = result$k_index,
    k_p = result$k_p,
    adequate_k = result$adequate_k,
    deviance_explained = result$deviance_explained
  )
  
  message(
    sp,
    " | DOY model",
    " | k = ", result$selected_k,
    " | EDF = ", round(result$EDF, 2),
    " | k-index = ", round(result$k_index, 3),
    " | Adequate k = ", result$adequate_k
  )
  
  #-----------------------------
  # Predict across observed DOY
  #-----------------------------
  
  sp_grid <- data.frame(
    doy = seq(
      min(sp_raw$doy),
      max(sp_raw$doy),
      length.out = 500
    )
  )
  
  sp_grid$species <- sp
  
  sp_grid$predicted_fit <- pmax(
    0,
    expm1(
      predict(
        sp_model,
        newdata = data.frame(
          cumulative_gdd = sp_grid$doy
        ),
        type = "response"
      )
    )
  )
  
  doy_pred_grid <- bind_rows(
    doy_pred_grid,
    sp_grid
  )
  
  #-----------------------------
  # Detect peaks
  #-----------------------------
  
  max_height <- max(
    sp_grid$predicted_fit,
    na.rm = TRUE
  )
  
  if (!is.finite(max_height) || max_height <= 0) next
  
  y <- sp_grid$predicted_fit
  x <- sp_grid$doy
  
  # Identify interior local maxima
  peak_indices <- which(
    diff(sign(diff(y))) == -2
  ) + 1
  
  # Minimum relative peak height
  peak_indices <- peak_indices[
    y[peak_indices] >=
      max_height * min_density_threshold
  ]
  
  # Calculate peak prominence
  peak_prominences <- vapply(
    peak_indices,
    calculate_prominence,
    numeric(1),
    y = y
  )
  
  # Minimum relative prominence
  peak_indices <- peak_indices[
    peak_prominences >=
      max_height * min_prominence_threshold
  ]
  
  # Prioritize highest peaks
  peak_indices <- peak_indices[
    order(y[peak_indices], decreasing = TRUE)
  ]
  
  selected_peaks <- integer(0)
  
  # Require peaks to be at least 20 days apart
  for (i in peak_indices) {
    
    if (
      length(selected_peaks) == 0 ||
      all(abs(x[i] - x[selected_peaks]) >= doy_window)
    ) {
      
      selected_peaks <- c(selected_peaks, i)
      
    }
  }
  
  # Store retained peaks
  if (length(selected_peaks) > 0) {
    
    doy_peaks <- bind_rows(
      doy_peaks,
      sp_grid[selected_peaks, ]
    )
  }
}

doy_k_summary <- bind_rows(doy_diagnostics)

#-----------------------------
# Compare model results
#-----------------------------

phenology_comparison <- tibble(
  species = names(gam_models)
) %>%
  left_join(
    corrected_peaks %>%
      count(species, name = "gdd_peaks"),
    by = "species"
  ) %>%
  left_join(
    doy_peaks %>%
      count(species, name = "doy_peaks"),
    by = "species"
  ) %>%
  mutate(
    gdd_peaks = coalesce(gdd_peaks, 0L),
    
    doy_peaks = if_else(
      species %in% names(doy_models),
      coalesce(doy_peaks, 0L),
      NA_integer_
    ),
    
    gdd_voltinism = case_when(
      gdd_peaks == 1 ~ "Univoltine",
      gdd_peaks == 2 ~ "Bivoltine",
      gdd_peaks >= 3 ~ "Multivoltine",
      TRUE ~ "No interior peak detected"
    ),
    
    doy_voltinism = case_when(
      is.na(doy_peaks) ~ NA_character_,
      doy_peaks == 1 ~ "Univoltine",
      doy_peaks == 2 ~ "Bivoltine",
      doy_peaks >= 3 ~ "Multivoltine",
      TRUE ~ "No interior peak detected"
    ),
    
    peak_agreement = gdd_peaks == doy_peaks,
    
    voltinism_agreement = gdd_voltinism == doy_voltinism
  ) %>%
  left_join(
    voltinism %>%
      select(
        species,
        published_voltinism = Voltinism
      ) %>%
      distinct(),
    by = "species"
  )

View(phenology_comparison)

#-----------------------------
# Generate comparison PDF
#-----------------------------

output_file <- file.path(
  path.expand("~/Downloads"),
  "bee_phenology_GDD_vs_DOY.pdf"
)

pdf(output_file, width = 14, height = 7.5)

for (sp in names(gam_models)) {
  
  #-----------------------------
  # Retrieve GDD data
  #-----------------------------
  
  sp_gdd_raw <- exact_coords_gdd %>%
    filter(species == sp)
  
  sp_gdd_curves <- corrected_pred_grid %>%
    filter(species == sp)
  
  sp_gdd_peaks <- corrected_peaks %>%
    filter(species == sp)
  
  #-----------------------------
  # Retrieve DOY data
  #-----------------------------
  
  sp_doy_raw <- exact_coords_doy %>%
    filter(species == sp)
  
  sp_doy_curves <- doy_pred_grid %>%
    filter(species == sp)
  
  sp_doy_peaks <- doy_peaks %>%
    filter(species == sp)
  
  #-----------------------------
  # Retrieve classifications
  #-----------------------------
  
  sp_sociality <- species_list %>%
    filter(species == sp) %>%
    pull(flagship_sociality_highest) %>%
    na.omit() %>%
    unique()
  
  sp_voltinism <- voltinism %>%
    filter(species == sp) %>%
    pull(Voltinism) %>%
    na.omit() %>%
    unique()
  
  sp_sociality <- if (length(sp_sociality) == 0) {
    "Unknown"
  } else {
    paste(sp_sociality, collapse = ", ")
  }
  
  sp_voltinism <- if (length(sp_voltinism) == 0) {
    "Unknown"
  } else {
    paste(sp_voltinism, collapse = ", ")
  }
  
  #-----------------------------
  # Retrieve selected k
  #-----------------------------
  
  gdd_k <- k_summary %>%
    filter(species == sp) %>%
    pull(selected_k)
  
  doy_k <- doy_k_summary %>%
    filter(species == sp) %>%
    pull(selected_k)
  
  #-----------------------------
  # Set independent y-axis limits
  #-----------------------------
  
  gdd_y_upper <- max(
    sp_gdd_curves$predicted_fit * 1.5,
    sp_gdd_raw$density * 1.1,
    5,
    na.rm = TRUE
  )
  
  doy_y_upper <- max(
    sp_doy_curves$predicted_fit * 1.5,
    sp_doy_raw$density * 1.1,
    5,
    na.rm = TRUE
  )
  
  #-----------------------------
  # GDD plot
  #-----------------------------
  
  p_gdd <- ggplot() +
    
    geom_point(
      data = sp_gdd_raw,
      aes(x = cumulative_gdd, y = density),
      color = "grey50",
      alpha = 0.5,
      size = 2.5
    ) +
    
    geom_line(
      data = sp_gdd_curves,
      aes(x = cumulative_gdd, y = predicted_fit),
      color = "blue",
      linewidth = 1.3
    ) +
    
    geom_point(
      data = sp_gdd_peaks,
      aes(x = cumulative_gdd, y = predicted_fit),
      color = "black",
      fill = "gold",
      shape = 21,
      size = 4,
      stroke = 1.5
    ) +
    
    geom_text(
      data = sp_gdd_peaks,
      aes(
        x = cumulative_gdd,
        y = predicted_fit,
        label = round(cumulative_gdd)
      ),
      vjust = -1.3,
      fontface = "bold",
      size = 4
    ) +
    
    coord_cartesian(
      ylim = c(0, gdd_y_upper)
    ) +
    
    labs(
      title = "GDD-based phenology",
      subtitle = paste0(
        "Detected peaks: ", nrow(sp_gdd_peaks),
        " | k = ", gdd_k
      ),
      x = "Cumulative Growing Degree Days",
      y = "Observation Count per 25-GDD Bin"
    ) +
    
    theme_classic(base_size = 13)
  
  #-----------------------------
  # DOY plot
  #-----------------------------
  
  if (sp %in% names(doy_models)) {
    
    p_doy <- ggplot() +
      
      geom_point(
        data = sp_doy_raw,
        aes(x = doy, y = density),
        color = "grey50",
        alpha = 0.5,
        size = 2.5
      ) +
      
      geom_line(
        data = sp_doy_curves,
        aes(x = doy, y = predicted_fit),
        color = "darkgreen",
        linewidth = 1.3
      ) +
      
      geom_point(
        data = sp_doy_peaks,
        aes(x = doy, y = predicted_fit),
        color = "black",
        fill = "gold",
        shape = 21,
        size = 4,
        stroke = 1.5
      ) +
      
      geom_text(
        data = sp_doy_peaks,
        aes(
          x = doy,
          y = predicted_fit,
          label = paste0("DOY ", round(doy))
        ),
        vjust = -1.3,
        fontface = "bold",
        size = 4
      ) +
      
      scale_x_continuous(
        breaks = seq(1, 366, by = 30)
      ) +
      
      coord_cartesian(
        xlim = c(1, 366),
        ylim = c(0, doy_y_upper)
      ) +
      
      labs(
        title = "DOY-based phenology",
        subtitle = paste0(
          "Detected peaks: ", nrow(sp_doy_peaks),
          " | k = ", doy_k
        ),
        x = "Day of Year",
        y = paste0(
          "Observation Count per ",
          doy_bin_width,
          "-Day Bin"
        )
      ) +
      
      theme_classic(base_size = 13)
    
  } else {
    
    p_doy <- ggplot() +
      annotate(
        "text",
        x = 0,
        y = 0,
        label = "No successful DOY model"
      ) +
      theme_void()
  }
  
  #-----------------------------
  # Combine plots
  #-----------------------------
  
  combined_plot <- (p_gdd | p_doy) +
    
    plot_annotation(
      title = paste("Bee phenology:", sp),
      
      subtitle = paste0(
        "Sociality: ", sp_sociality,
        " | Published voltinism: ", sp_voltinism,
        "\nScaled-t GAMs with log-transformed counts ",
        "and adaptive cubic regression splines"
      ),
      
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 20
        ),
        plot.subtitle = element_text(
          size = 12
        )
      )
    )
  
  print(combined_plot)
}

dev.off()

cat("PDF saved to:", output_file, "\n")


#===============================
#Compare classification accuracy
#===============================
# -------------------------------
# 1. Compare GAM fit statistics
# -------------------------------

model_comparison <- list(
  GDD = gam_models,
  DOY = doy_models
) %>%
  map_dfr(
    ~ imap_dfr(.x, function(model, sp) {
      s <- summary(model)
      
      tibble(
        species = sp,
        r.sq = s$r.sq,
        dev.expl = s$dev.expl,
        AIC = AIC(model),
        BIC = BIC(model),
        EDF = sum(model$edf),
        n_bins = nobs(model)
      )
    }),
    .id = "Model"
  ) %>%
  filter(
    species %in% intersect(names(gam_models), names(doy_models))
  )

View(model_comparison)

# Summarise model fit
model_comparison %>%
  group_by(Model) %>%
  summarise(
    n_species = n(),
    mean_R2 = mean(r.sq, na.rm = TRUE),
    mean_deviance = mean(dev.expl, na.rm = TRUE),
    median_R2 = median(r.sq, na.rm = TRUE),
    median_deviance = median(dev.expl, na.rm = TRUE)
  )

# Plot model fit
model_comparison %>%
  pivot_longer(c(r.sq, dev.expl), names_to = "Metric") %>%
  ggplot(aes(Model, value, fill = Model)) +
  geom_boxplot() +
  facet_wrap(~ Metric) +
  theme_classic()

# Paired statistical comparisons
fit_wide <- model_comparison %>%
  select(species, Model, r.sq, dev.expl) %>%
  pivot_wider(names_from = Model, values_from = c(r.sq, dev.expl))

wilcox.test(fit_wide$r.sq_GDD, fit_wide$r.sq_DOY,
            paired = TRUE)

wilcox.test(fit_wide$dev.expl_GDD, fit_wide$dev.expl_DOY,
            paired = TRUE)

# -------------------------------
# 2. Compare published and predicted voltinism
# -------------------------------

classes <- c("Univoltine", "Bivoltine", "Multivoltine")

validation <- phenology_comparison %>%
  mutate(
    Published = str_to_title(str_trim(published_voltinism))
  ) %>%
  filter(
    Published %in% classes,
    species %in% intersect(names(gam_models), names(doy_models))
  ) %>%
  select(species, Published, gdd_peaks, doy_peaks) %>%
  pivot_longer(
    c(gdd_peaks, doy_peaks),
    names_to = "Model",
    values_to = "Peaks"
  ) %>%
  mutate(
    Model = toupper(str_remove(Model, "_peaks")),
    Predicted = case_when(
      Peaks == 1 ~ "Univoltine",
      Peaks == 2 ~ "Bivoltine",
      Peaks >= 3 ~ "Multivoltine",
      TRUE ~ "Unclassified"
    ),
    Correct = Published == Predicted
  )

# Overall classification accuracy
validation %>%
  group_by(Model) %>%
  summarise(
    n_species = n(),
    accuracy = mean(Correct),
    unclassified = sum(Predicted == "Unclassified")
  )

# Accuracy by voltinism category
category_accuracy <- validation %>%
  group_by(Model, Published) %>%
  summarise(
    n_species = n(),
    accuracy = mean(Correct),
    .groups = "drop"
  )

View(category_accuracy)

# Balanced accuracy (mean recall across categories)
category_accuracy %>%
  group_by(Model) %>%
  summarise(balanced_accuracy = mean(accuracy))

# -------------------------------
# 3. Confusion matrices using yardstick
# -------------------------------

confusion <- validation %>%
  mutate(
    Published = factor(Published,
                       levels = c(classes, "Unclassified")),
    Predicted = factor(Predicted,
                       levels = c(classes, "Unclassified"))
  ) %>%
  group_by(Model) %>%
  conf_mat(truth = Published, estimate = Predicted)

print(confusion)

#-------------------------------
# 4. Compare classification accuracy statistically
#-------------------------------

validation_wide <- validation %>%
  select(species, Model, Correct) %>%
  pivot_wider(names_from = Model, values_from = Correct)

mcnemar.test(table(
  factor(validation_wide$GDD, levels = c(FALSE, TRUE)),
  factor(validation_wide$DOY, levels = c(FALSE, TRUE))
))

# -------------------------------
# 5. Plot classification accuracy
# -------------------------------

ggplot(category_accuracy,
       aes(Published, accuracy, fill = Model)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = scales::label_percent()) +
  theme_classic() +
  labs(
    x = "Published voltinism",
    y = "Classification accuracy"
  )