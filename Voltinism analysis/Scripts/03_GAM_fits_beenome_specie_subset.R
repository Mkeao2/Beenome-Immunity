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

setwd("~/Downloads/Beenome projects")

species_list <- fread("Voltinism analysis/Source data files/Species_list_12.15.26.csv")
obs_final <- fread("Voltinism analysis/Output data files/Bee_obs_GDD_04.csv")
voltinism <- fread("Voltinism analysis/Source data files/Published_voltinism.csv")
beenome_sites <- fread("Voltinism analysis/Source data files/beenome_latlong.csv")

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

#filter to species of interest
species_of_interest <- bee_gdd_filtered %>%
  filter(species %in% species_list$species)

#filter by geography

degree_window <- 1

occ_data <- species_of_interest %>%
  filter(
    !is.na(decimalLatitude),
    !is.na(decimalLongitude),
    !is.na(species)
  )

# Prepare Beenome sampling sites
site_data <- beenome_sites %>%
  filter(
    !is.na(decimalLatitude),
    !is.na(decimalLongitude),
    !is.na(species)
  ) %>%
  distinct(species, decimalLatitude, decimalLongitude)

# Split row indices by species
occ_indices <- split(seq_len(nrow(occ_data)), occ_data$species)
site_indices <- split(seq_len(nrow(site_data)), site_data$species)

shared_species <- intersect(
  names(occ_indices),
  names(site_indices)
)

keep <- rep(FALSE, nrow(occ_data))

for (i in seq_along(shared_species)) {
  
  sp <- shared_species[i]
  
  message(
    "Processing ", i, " of ", length(shared_species),
    ": ", sp
  )
  
  oi <- occ_indices[[sp]]
  si <- site_indices[[sp]]
  
  sp_lat <- occ_data$decimalLatitude[oi]
  sp_lon <- occ_data$decimalLongitude[oi]
  
  sp_keep <- rep(FALSE, length(oi))
  
  for (j in si) {
    
    lat_diff <- abs(
      sp_lat - site_data$decimalLatitude[j]
    )
    
    lon_diff <- abs(
      sp_lon - site_data$decimalLongitude[j]
    )
    
    # Account for international date line
    lon_diff <- pmin(lon_diff, 360 - lon_diff)
    
    sp_keep <- sp_keep | (
      lat_diff <= degree_window &
        lon_diff <= degree_window
    )
  }
  
  keep[oi] <- sp_keep
  
  message(
    "Retained ", sum(sp_keep),
    " of ", length(oi), " observations"
  )
}


filtered_occurrences_1deg <- occ_data[keep, ]

write_parquet(filtered_occurrences_1deg, "BEENOME_filtered_occurrences_1deg_05_parkquet")
#====================
#Fit GAMs
#====================

# Calculate data availability metrics to create cuttoff points
bin_width <- 25

species_data_quality <- filtered_occurrences_1deg %>%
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
  filter(                  #add filter here to exclude species
    total_observations >= 75,
    unique_dates >= 20,
    unique_gdd_bins >= 20,
    max_count >= 20,
    bins_with_5 >= 5
  )

#filter species to only those that made the cutoff
filtered_occurrences2 <- filtered_occurrences_1deg %>%
  filter(species %in% species_data_quality$species)

#--------------------------
# Aggregate observations into 25 GDD bins
#--------------------------

set.seed(123)
bin_width <- 25

exact_coords_gdd <- filtered_occurrences2 %>%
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

k_values <- c(6, 10, 15, 20)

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
        density ~ s(cumulative_gdd, bs = "cr", k = k),
        data = sp_raw,
        family = mgcv::nb(),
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
  
  sp_grid$predicted_fit <- predict(
    sp_model,
    newdata = sp_grid,
    type = "response"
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
  "bee_phenology_GAM_report_adaptive_k_geofiltered.pdf"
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
  sp_sociality <- species_list%>%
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