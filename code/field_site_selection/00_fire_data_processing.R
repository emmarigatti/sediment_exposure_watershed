#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 00_fire_data_processing
# Author: Olivia Ross
# Date: October 2026

# Description:
#  This script compiles fire data in the Santa Clara and Ventura watersheds. Fire data was 
#  downloaded from mtbs in October 2026 for 1985-2025 and main folder unzipped. 

# NOTE: this takes ~ 20 minutes to run 

# dependencies: R 4.4.3

# packages
librarian::shelf(terra, dplyr, sf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# MAKING THE STUDY BOUNDARY (both watersheds) 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
sc <- st_read(here("data/processed/watershed_boundary/huc8_18070102_santa_clara_basin.geojson"))
ventura <- st_read(here("data/processed/watershed_boundary/huc8_18070101_ventura_basin.geojson"))

study_area <- bind_rows(sc, ventura)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# UNZIPPING FIRE DATA
# unzipping data for each fire year and adding to a new folder 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# file structure: each year has its own zipped folder
zip_folder <- here("data/raw/fire_severity")
unzip_dir <- here("data/raw/fire_all")

# unzipping the folder for each fire year 
zip_files <- list.files(zip_folder, pattern = "\\.zip$", full.names = TRUE)

for (z in zip_files) {
  unzip(z, exdir = unzip_dir)
}

# making sure the for loop worked and we have each year 
tif_files <- list.files(unzip_dir, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
print(tif_files) 

# extracting the fire year from each tif 
years <- str_extract(basename(tif_files), "\\d{4}")  
print(years)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# STACK FIRE TIFS AND CROP TO STUDY AREA 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# reading in and stacking each fire year (same origin)
fire_rasters <- lapply(tif_files, rast)

# tifs are all different extents - making them the same for the stack 
# findng the min and max
xmins <- sapply(fire_rasters, xmin)
xmaxs <- sapply(fire_rasters, xmax)
ymins <- sapply(fire_rasters, ymin)
ymaxs <- sapply(fire_rasters, ymax)

# making the bounding box and making a template for each tif 
big_ext <- ext(min(xmins), max(xmaxs), min(ymins), max(ymaxs))
template <- rast(big_ext, resolution = res(fire_rasters[[1]]), crs = crs(fire_rasters[[1]]))

# resampling each fire tif to the template 
rasters_aligned <- lapply(fire_rasters, function(r) resample(r, template, method = "near"))

# stacking tifs and adding their years back 
fire_stack <- rast(rasters_aligned)
names(fire_stack) <- years 

print(fire_stack)

# clipping fire data 
crs(fire_stack)
reproj_boundary <- st_transform(study_area, crs(fire_stack))

# clipping fire stack to the boundary
fire_stack_clipped <- crop(fire_stack, reproj_boundary)
fire_stack_clipped <- mask(fire_stack_clipped, reproj_boundary)

plot(fire_stack_clipped)

# saving stack 
writeRaster(fire_stack_clipped, here("data/processed/fire_stack/fire_stack.tif"))