#====================================
#OPTION 1 - Download occurence data from GBIF
#====================================

library(rgbif)
library(stringr)

Sys.setenv(
  GBIF_USER = "mkeao",
  GBIF_PWD = "Paramedic12!",
  GBIF_EMAIL = "makayleekcrone@gmail.com"
)

# ---- STEP 1: Read species list from .txt ----
# Example file format:
# Bombus impatiens, Apis mellifera, Andrena fulva

species_text <- readLines("Source data files//species_list.txt")

# If everything is on one line separated by commas:
species_list <- unlist(str_split(species_text, ","))

# Clean whitespace
species_list <- str_trim(species_list)

# Remove any empty entries
species_list <- species_list[species_list != ""]

# ---- STEP 2: Get GBIF taxon keys ----
keys <- sapply(species_list, function(x) {
  res <- name_backbone(name = x)
  if (!is.null(res$usageKey)) {
    return(res$usageKey)
  } else {
    return(NA)
  }
})

# Remove species that didn't match
keys <- keys[!is.na(keys)]

# ---- STEP 3: Download with filters ----
res <- occ_download(
  pred_in("taxonKey", keys),
  
  # Data quality filters
  pred("hasCoordinate", TRUE),
  pred("hasGeospatialIssue", FALSE),
  pred_notnull("eventDate"),
  pred("occurrenceStatus", "PRESENT"),
  
  # No basisOfRecord restriction
  
  format = "DWCA"
)

occ_download_wait(res)
occ_download_get(res, overwrite = TRUE)


unzip("0008941-261023074918325.zip")

#output file you want to keep is occurrence.txt, which we transformed to 01_gbif_occurrences.csv

#-------------------------------------------------
#PREBeeBDC data cleaning
#-------------------------------------------------
library("taxadb")
library("BeeBDC")
library("terra")
library("sf")
library("dplyr")
library("lubridate")
library("tidyr")
library("ggplot2")
library("mgcv")
library("purrr")
library("mixtools")

gbif_fixed <- fread(
  "Voltinism analysis/Output data files/01_gbif_occurrences.csv",
  select = c(
    "species",
    "decimalLatitude",
    "decimalLongitude",
    "eventDate",
    "basisOfRecord",
    "occurrenceID",
    "sex"
  ),
  showProgress = TRUE
)

#Extract rows with a date
occ_norange <- gbif_fixed[!grepl("/", gbif_fixed$eventDate), ]

#filter out observations that do not have an exact date
occ_norange2 <- occ_norange %>% 
  filter(grepl("-", eventDate))

occ_norange3 <- occ_norange2 %>%
  mutate(
    decimalLatitude = as.numeric(decimalLatitude),
    decimalLongitude = as.numeric(decimalLongitude),
    
    # Convert GBIF eventDate to Date format
    eventDate = as.Date(substr(eventDate, 1, 10)),
    
    # Extract date components
    year = year(eventDate),
    month = month(eventDate),
    day = day(eventDate),
    doy = yday(eventDate)
  )

occ_norange4  <- occ_norange3  %>%
  mutate(
    eventDate = ifelse(
      !is.na(year) & !is.na(month) & !is.na(day),
      sprintf("%04d-%02d-%02d", year, month, day),
      NA
    ),
    eventDate = as.Date(eventDate)
  )

#Export data for BeeDBC
fwrite(occ_norange4, file = "Voltinism analysis/Output data files/02_BeeBDC_ready.csv")

#-------------------------------------------------
#BeeDBC Pipeline
#--------------------------------------------------

gbif_beebdc <- fread("Voltinism analysis/Output data files/02_BeeBDC_ready.csv")

gbif_beebdc <- bdc::bdc_coordinates_empty(data = gbif_beebdc, lat = "decimalLatitude",
                                     lon = "decimalLongitude")
gbif_beebdc <- bdc::bdc_coordinates_outOfRange(data = gbif_beebdc, lat = "decimalLatitude",
                                          lon = "decimalLongitude")
gbif_beebdc <- bdc::bdc_basisOfRecords_notStandard(
  data = gbif_beebdc,
  basisOfRecord = "basisOfRecord",
  names_to_keep = c(
    # Keep all plus some at the bottom.
    "Event",
    "HUMAN_OBSERVATION",
    "HumanObservation",
    "LIVING_SPECIMEN",
    "LivingSpecimen",
    "MACHINE_OBSERVATION",
    "MachineObservation",
    "MATERIAL_SAMPLE",
    "O",
    "Occurrence",
    "MaterialSample",
    "OBSERVATION",
    "Preserved Specimen",
    "PRESERVED_SPECIMEN",
    "preservedspecimen Specimen",
    "Preservedspecimen",
    "PreservedSpecimen",
    "preservedspecimen",
    "S",
    "Specimen",
    "Taxon",
    "",
    NA,
    "NA",
    "None", "Pinned Specimen", "Voucher reared", "Emerged specimen"
  ))

fwrite(gbif_beebdc, file = "Voltinism analysis/Output data files/03_BeeBDC_Filtered.csv")
