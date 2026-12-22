# ================================
# Weather data download from ERA5-Land 
# ================================
library(data.table)
library(terra)
library(ecmwfr)
library(lubridate)
library(pollen)
library(fs)

setwd("~/Downloads/Beenome projects/")

obs <- fread(
  "Voltinism analysis/Output data files/03_BeeBDC_Filtered.csv"
)

obs[, row_id := .I]

gee_obs <- obs[, .(
  row_id,
  longitude = decimalLongitude,
  latitude = decimalLatitude,
  year = as.integer(year),
  month = as.integer(month),
  day = as.integer(day)
)]

gee_obs[, collection_date := make_date(year, month, day)]

# Remove invalid coordinates and dates
gee_obs <- gee_obs[
  is.finite(longitude) &
    is.finite(latitude) &
    abs(longitude) <= 180 &
    abs(latitude) <= 90 &
    year >= 1951 &
    !is.na(collection_date)
]

gee_obs[, doy := yday(collection_date)]

# Retain only required columns
gee_obs <- gee_obs[, .(
  row_id,
  longitude,
  latitude,
  year,
  doy
)]

# Export and upload to Google Earth Engine
fwrite(
  gee_obs,
  "Voltinism analysis/Output data files/bee_gee_input.csv"
)

#----------------------------
# Run in GEE!! https://code.earthengine.google.com/
#----------------------------
// ==========================================
  // 1. Settings
// ==========================================
  
  var baseTemp = 5;
var upperTemp = 30;

// Years to process
var firstYear = 1951;
var lastYear = 2026;

// Add years here if already fully processed
var skipYears = [];

// Load observations and standardize property types
var allObservations = ee.FeatureCollection(
  'projects/black-pier-384118/assets/missing_gdd'
)
.filter(ee.Filter.notNull(['year', 'doy']))
.map(function(feature) {
  return feature.set({
    'year': ee.Number.parse(
      ee.String(feature.get('year'))
    ),
    'doy': ee.Number.parse(
      ee.String(feature.get('doy'))
    )
  });
})
.filter(ee.Filter.gte('year', firstYear))
.filter(ee.Filter.lte('year', lastYear))
.filter(ee.Filter.gte('doy', 1))
.filter(ee.Filter.lte('doy', 366));

// ==========================================
  // 2. Load ERA5-Land
// ==========================================
  
  var era5 = ee.ImageCollection(
    'ECMWF/ERA5_LAND/DAILY_AGGR'
  ).select([
    'temperature_2m_min',
    'temperature_2m_max'
  ]);

var projection = era5.first()
.select('temperature_2m_min')
.projection();

var gridTransform = [
  0.1, 0, -180.05,
  0, -0.1, 90.05
];

// ==========================================
  // 3. Calculate daily GDD
// ==========================================
  
  function calculateDaily(image) {
    
    var tmin = image.select('temperature_2m_min')
    .subtract(273.15)
    .rename('era5_tmin_c');
    
    var tmax = image.select('temperature_2m_max')
    .subtract(273.15)
    .rename('era5_tmax_c');
    
    var valid = tmin.lte(tmax);
    
    var gdd = tmin.max(baseTemp)
    .add(tmax)
    .divide(2)
    .subtract(baseTemp)
    .max(0)
    .where(tmax.gt(upperTemp), 0)
    .rename('daily_gdd');
    
    var coverage = valid.rename('valid_day');
    
    return tmin.updateMask(valid)
    .addBands(tmax.updateMask(valid))
    .addBands(gdd.updateMask(valid))
    .addBands(coverage)
    .copyProperties(image, ['system:time_start']);
  }

// ==========================================
  // 4. Process one year
// ==========================================
  
  function processYear(year) {
    
    var observations = allObservations.filter(
      ee.Filter.eq('year', year)
    );
    
    var start = ee.Date.fromYMD(year, 1, 1);
    var end = start.advance(1, 'year');
    
    var daily = era5
    .filterDate(start, end)
    .map(calculateDaily);
    
    // Only process days containing observations
    var days = observations
    .aggregate_array('doy')
    .distinct()
    .sort();
    
    var results = ee.FeatureCollection(
      days.map(function(doy) {
        
        doy = ee.Number(doy);
        
        var date = start.advance(
          doy.subtract(1), 'day'
        );
        
        var points = observations.filter(
          ee.Filter.eq('doy', doy)
        );
        
        var history = daily.filterDate(
          start,
          date.advance(1, 'day')
        );
        
        // Empty fallback image for unavailable dates
        var empty = ee.Image.constant([0, 0, 0, 0])
        .rename([
          'era5_tmin_c',
          'era5_tmax_c',
          'daily_gdd',
          'valid_day'
        ])
        .updateMask(ee.Image.constant(0))
        .setDefaultProjection(projection);
        
        history = history.merge(
          ee.ImageCollection.fromImages([empty])
        );
        
        var coverage = history
        .select('valid_day')
        .sum()
        .unmask(0, false)
        .rename('era5_days_available');
        
        var cumulative = history
        .select('daily_gdd')
        .sum()
        .updateMask(coverage.eq(doy))
        .rename('era5_gdd_c_days');
        
        var today = daily.filterDate(
          date,
          date.advance(1, 'day')
        );
        
        var todayImage = ee.Image(
          ee.Algorithms.If(
            today.size().gt(0),
            today.first(),
            empty
          )
        );
        
        var output = todayImage.select([
          'era5_tmin_c',
          'era5_tmax_c'
        ])
        .addBands(cumulative)
        .addBands(coverage)
        .unmask(-9999, false);
        
        return output.reduceRegions({
          collection: points,
          reducer: ee.Reducer.first(),
          crs: projection.crs(),
          crsTransform: gridTransform,
          tileScale: 4
        });
        
      })
    ).flatten();
    
    // ========================================
      // 5. Export annual results
    // ========================================
      
      Export.table.toDrive({
        collection: results,
        description: 'Bee_ERA5Land_GDD_Missing_' + year,
        folder: 'Bee_ERA5Land_Missing',
        fileNamePrefix: 'Bee_ERA5Land_GDD_Missing_' + year,
        fileFormat: 'CSV',
        selectors: [
          'row_id',
          'year',
          'doy',
          'era5_tmin_c',
          'era5_tmax_c',
          'era5_gdd_c_days',
          'era5_days_available'
        ]
      });
  }

// ==========================================
  // 6. Identify and process all years
// ==========================================
  
  // Inspect the uploaded asset
print('Total observations:', allObservations.size());
print('First observation:', allObservations.first());
print('Column names:', allObservations.first().propertyNames());
print('ERA5-Land projection:', projection);

// Remove observations with missing year or DOY
var validObservations = allObservations.filter(
  ee.Filter.notNull(['year', 'doy'])
);

// Retrieve unique years directly
var years = validObservations
.aggregate_array('year')
.distinct();

print('Raw years:', years);

// Evaluate years on the client side
years.evaluate(function(yearList, error) {
  
  // Check for Earth Engine errors
  if (error) {
    print('Error retrieving years:', error);
    return;
  }
  
  if (!Array.isArray(yearList)) {
    print('Invalid year list:', yearList);
    return;
  }
  
  // Convert years to numeric values
  yearList = yearList.map(function(y) {
    return Number(y);
  });
  
  // Remove invalid and unwanted years
  yearList = yearList.filter(function(y) {
    return isFinite(y) &&
      Math.floor(y) === y &&
        y >= firstYear &&
        y <= lastYear &&
        skipYears.indexOf(y) === -1;
  });
  
  // Remove duplicates
  yearList = yearList.filter(function(y, index, arr) {
    return arr.indexOf(y) === index;
  });
  
  // Sort numerically
  yearList.sort(function(a, b) {
    return a - b;
  });
  
  print('Years to process:', yearList);
  print('Number of export tasks:', yearList.length);
  
  // Create annual export tasks
  yearList.forEach(function(year) {
    processYear(year);
  });
  
});

# ==========================================
# 1. Load all Earth Engine results
# ==========================================

files <- list.files(
  "Voltinism analysis/Source data files/ERA5Land_GEE_missing/",
  pattern = "^Bee_ERA5Land_Missing_GDD.*\\.csv$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

gdd_results <- rbindlist(
  lapply(files, fread),
  use.names = TRUE
)

# Check for duplicated observation IDs
stopifnot(!anyDuplicated(gdd_results$row_id))

# ==========================================
# 2. Replace missing-value codes
# ==========================================

cols <- c(
  "era5_tmin_c",
  "era5_tmax_c",
  "era5_gdd_c_days",
  "era5_days_available"
)

for (col in cols) {
  set(
    gdd_results,
    i = which(gdd_results[[col]] == -9999),
    j = col,
    value = NA_real_
  )
}

# ==========================================
# 3. Assess daily coverage
# ==========================================

gdd_results[, era5_days_expected := doy]

gdd_results[, era5_status := fcase(
  
  era5_days_available == 0,
  "ocean_or_masked_cell",
  
  era5_days_available < era5_days_expected,
  "incomplete_daily_data",
  
  !is.na(era5_gdd_c_days) &
    era5_days_available == era5_days_expected,
  "ok",
  
  default = "missing_data"
)]

# ==========================================
# 4. Join to original observations
# ==========================================

obs_final <- merge(
  obs,
  gdd_results[, .(
    row_id,
    era5_tmin_c,
    era5_tmax_c,
    era5_gdd_c_days,
    era5_days_available,
    era5_days_expected,
    era5_status
  )],
  by = "row_id",
  all.x = TRUE,
  sort = FALSE
)

setorder(obs_final, row_id)

obs_final[
  is.na(era5_status),
  era5_status := "not_processed"
]

# ==========================================
# 5. Summarize results
# ==========================================

obs_final[, .(
  n = .N,
  percent = 100 * .N / nrow(obs_final)
), by = era5_status]

summary(obs_final$era5_gdd_c_days)

# ==========================================
# 6. Save final dataset
# ==========================================

fwrite(
  obs_final,
  "Voltinism analysis/Output data files/Bee_obs_GDD_04.csv"
)
