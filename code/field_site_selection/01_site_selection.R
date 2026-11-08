#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 01_site_selection
# Author: Olivia Ross 
# Date: October 2026

# Description: 
#  This script compiles and processes spatial data and runs PSM for site selection.

# Dependencies: R 4.4.3

# packages
librarian::shelf(sf, terra, raster, MatchIt, dplyr, here, stringr, spatialEco, purrr, 
                 ggplot2, cobalt, patchwork, soilDB, units)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# READING IN SPATIAL DATA 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# watershed boundaries
sc <- st_read(here("data/processed/watershed_boundary/huc8_18070102_santa_clara_basin.geojson"))
ventura <- st_read(here("data/processed/watershed_boundary/huc8_18070101_ventura_basin.geojson"))

# roads 
sc_roads <- st_read(here("data/raw/roads/tiger_roads_huc8_18070102_santa_clara.gpkg"))
ventura_roads <- st_read(here("data/raw/roads/tiger_roads_huc8_18070101_ventura.gpkg"))

# dem 
sc_dem <- rast(here("data/raw/dem/huc8_18070102_santa_clara_dem_10m.tif"))
ventura_dem <- rast(here("data/raw/dem/huc8_18070101_ventura_dem_10m.tif"))

# climate 
ppt <- rast(here("data/raw/climate_normals/_conus_cache/prism_ppt_us_30s_2020_avg_30y.tif"))
tmax <- rast(here("data/raw/climate_normals/_conus_cache/prism_tmax_us_30s_2020_avg_30y.tif"))

# landcover - pre-fire for Wheeler, Day, Thomas 
nlcd_1985 <- rast(here("data/raw/landcover/nlcd_rawveg_1985.tif"))
nlcd_2005 <- rast(here("data/raw/landcover/nlcd_rawveg_2005.tif"))
nlcd_2016 <- rast(here("data/raw/landcover/nlcd_2016_usgs_11113000.tif"))

# soil data downloaded from SUURGO
# soils <- st_read(here("data/raw/soils/ssurgo_mapunits_usgs_11113000.gpkg"))
sc_soils <- st_read(here("data/raw/soils/ssurgo_mapunits_huc8_18070102_santa_clara.gpkg"))
ventura_soils <- st_read(here("data/raw/soils/ssurgo_mapunits_huc8_18070101_ventura.gpkg"))

# reading in HRU's
sc_hru <- rast(here("data/raw/HRUs/santa_clara_swatplus_hru_id_10m.tif"))
ventura_hru <- rast(here("data/raw/HRUs/ventura_nlcd2016_swatplus_hru_id_10m.tif"))

# reading in HRU attribute information 
sc_hru_info <- read.csv(here("data/raw/HRUs/santa_clara_swatplus_hrus_attributes.csv"))
ventura_hru_info <- read.csv(here("data/raw/HRUs/santa_clara_swatplus_hrus_attributes.csv"))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# CREATE THE STUDY BOUNDARY - Ventura and Santa Clara Watersheds

# for spatial data by watershed, merging to create one study area 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# defining the study boundary
study_area <- bind_rows(sc, ventura)
plot(study_area$geometry)

# calculating its area
study_area$area_km2 <- set_units(st_area(study_area), km^2)

# merging dems 
study_dem <- merge(sc_dem, ventura_dem)
plot(study_dem)

# merging roads
study_roads <- rbind(sc_roads, ventura_roads)

# merging hru units 
study_hru <- merge(sc_hru, ventura_hru)

# merging hru csv's

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# DEFINING SOIL TYPE 

# refining soil type into broader categories to use for PSM using soilDB  
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# merging soils for each watershed 
study_soils <- rbind(sc_soils, ventura_soils) |>
               mutate(mukey = as.character(mukey))

# making a list for all the soil ID's in this area 
mukeys <- unique(study_soils$mukey)

# using a helper function to look up soil order for each main soil per map unit  
soil_order <- get_SDA_property(
  property = "taxorder",
  method   = "Dominant Component (Category)",
  mukeys   = mukeys) |>
  mutate(mukey = as.character(mukey)) |>
  select(mukey, taxorder)

# using a query to grab: 
# 1. soil component (different types of soils in each polygon)
# 2. copmgrp: how the soil formed (e.g. weathered from sandstone)
# 3. copm: how the soil got there (copmgrp but broken down further)

q <- paste0("
SELECT c.mukey, c.comppct_r, c.compkind, c.compname,
       pm.pmkind, pm.pmorigin, g.pmgroupname
FROM component c
LEFT JOIN copmgrp g ON g.cokey = c.cokey AND g.rvindicator = 'Yes'
LEFT JOIN copm pm   ON pm.copmgrpkey = g.copmgrpkey
WHERE c.mukey IN (", paste(mukeys, collapse = ","), ")")

# keeping the biggest soil portion in each polygon and merging into one row 
# classifying into defined categories 

geo <- SDA_query(q) |>
  mutate(mukey = as.character(mukey),
         txt   = tolower(paste(compname, pmkind, pmorigin, pmgroupname))) |>
  group_by(mukey) |>
  filter(comppct_r == max(comppct_r)) |>          # dominant component
  summarise(txt = paste(txt, collapse = " "), .groups = "drop") |>
  mutate(soil_class = case_when(
    grepl("urban|made land|fill|pits|dumps|dams|spoil|man altered", txt)           ~ "Urban / disturbed",
    grepl("^water|tidal", txt)                                                     ~ "Water",
    grepl("rock outcrop|rock land|broken land|gullied|badland", txt)               ~ "Bare rock / eroded",
    grepl("alluv|flood|fan|riverwash", txt)                                        ~ "River & valley deposits",
    grepl("eolian|dune|beach|marine", txt)                                         ~ "Coastal sand",
    grepl("shale|mudstone|siltstone|claystone|diatom", txt)                        ~ "Shale",
    grepl("sandstone|conglomerate", txt)                                           ~ "Sandstone",
    grepl("sedimentary", txt)                                                      ~ "Mixed shale & sandstone",
    grepl("granit|diorite|volcanic|basalt|andesite|tuff|schist|gneiss|serpentin|anorthosite|slate|igneous", txt) ~ "Hard rock",
    TRUE ~ "Other"
  ))

# joining the new labels and soil order to our df 
# (not using soil order for now but keeping in case)
study_soils_withlabel <- study_soils |> 
  left_join(geo, by = "mukey") |>
  left_join(soil_order, by = "mukey")

# seeing how many different labels we have & how many in each 
count(st_drop_geometry(study_soils_withlabel), soil_class)

# checking to see if anything is unclassified 
study_soils_withlabel |>
  st_drop_geometry() |>
  filter(soil_class == "Other") |>
  count(txt, sort = TRUE) |>
  print()

# checking for NA's - none yay 
sum(is.na(study_soils_withlabel$soil_class))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# ADDITIONAL SPATIAL DATA PROCESSING 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# TOPOGRAPHY
# calculating slope, aspect, and srai 
slope <- terrain(study_dem, v = "slope", unit = "degrees")
aspect <- terrain(study_dem, v = "aspect", unit = "degrees")
srai <- trasp(study_dem)
plot(srai)

# clim and landcover have different crs, so projecting study area shp to each raster's native 
# resolution & cropping 
rasters <- list(
  landcover = c(nlcd_1985, nlcd_2005),
  clim = c(ppt, tmax)
)

cropped_rasters <- lapply(rasters, function(r) {
  study_proj <- st_transform(study_area, crs(r))
  r_crop <- crop(r, study_proj)
  r_mask <- mask(r_crop, study_proj)
  r_mask
})

plot(cropped_rasters$clim)
names(cropped_rasters)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
## FIELD SITE SELECTION ##

# 1. PREP MASK FOR PLOT SELECTION

# Requirements:
# 1. within 600m from roads
# 2. slope 30-40 degrees
# 3. falls within an HRU (Hydrologic response unit)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# project road shp file for buffer - NAD83/UTM Zone 11
crs(study_roads)
roads_proj <- st_transform(study_roads, crs = 26911)

# buffering by 600m - so we sample < 600m from the road 
road_buffer <- st_buffer(roads_proj, dist = 600) |>
  st_union()

road_vect <- vect(road_buffer)

# selecting slope 30-45 deg 
slope_35 <- ifel(slope >= 30 & slope <= 45, slope, NA)
plot(slope_35)

# projecting slope 
slope_proj <- project(slope_35, "EPSG:26911")

# clipping road buffer to filtered slope
roads_slope_mask <- crop(slope_proj, road_vect, mask = TRUE)

# downsampling HRU's to 30m to match buffer for masking 
datatype(study_hru)  
hru_30 <- project(study_hru, roads_slope_mask, method = "mode")

# masking roads 
plot_mask <- mask(roads_slope_mask, hru_30)
plot(plot_mask) # this is where we can sample from 

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 2. CREATING A SAMPLE GRID ACROSS WATERSHED (generating the unmatched dataset)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# now creating a grid of field sites - each plot to be 300 meters apart 
grid <- st_make_grid(road_buffer, cellsize = 300, what = "centers") 
grid_points <- st_sf(geometry = grid)

# extracting slope and keeping only plots 30-45 deg 
grid_points$slope_proj <- extract(plot_mask, vect(grid_points))[, 2]

grid_points <- grid_points |> # 4167 points to start
  filter(!is.na(slope_proj))

plot(grid_points$geometry)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 2. EXTRACTING SPATIAL DATA AT EACH POINT 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# covariates:
# 1. topo: slope, srai, aspect, elev
# 2. landcover: 1985, 2005, 2015
# 3. climate: precip, tmax 
# 4. soil type 
# 5. hydrological resonse unit (hru)

# reading in the fire stack again since we only process that data once
fire_stack_clipped <- rast(here("data/processed/fire_stack/fire_stack.tif"))

# projecting all raster data to UTM Zone 11/NAD 83
covariate_list <- c(
  cropped_rasters,
  list(fire = fire_stack_clipped),
  list(slope = slope,
       aspect = aspect,
       srai = srai, 
       elev = study_dem,
       hru = study_hru))

sapply(covariate_list, class)
names(covariate_list)

# extracting our covariates at each point on the grid
grid_vect <- vect(grid_points)

extracted_list <- lapply(covariate_list, function(r) {
  extract(r, project(grid_vect, crs(r)))
})

# naming the fire layers "fire_year"
names(extracted_list) <- names(covariate_list)

extracted_named <- imap(extracted_list, function(df, nm) {
  if (nm == "fire") {
    names(df)[-1] <- paste0(nm, "_", names(df)[-1])
  }
  df
})

final_df <- reduce(extracted_named, full_join, by = "ID")

# reattaching geometry 

# pts_sf has the geometry; add the same ID to match
grid_points$ID <- seq_len(nrow(grid_points))

# keeping only geometry + ID from pts_sf, then join onto final_df
final_sf <- grid_points |>
  dplyr::select(ID, geometry) |>
  full_join(st_drop_geometry(final_df), by = "ID") |>
  st_as_sf()

# now extracting soils data separately since its a shp file not raster           
pts_sf <- st_transform(final_sf, st_crs(study_soils_withlabel)) 
pts_with_soil <- st_join(pts_sf, study_soils_withlabel)

# now extracting the watershed boundary so we can keep them separate 
crs(pts_with_soil)
crs(study_area)
pts_boundary <- st_join(pts_with_soil, study_area |> name, join = st_within)
unique(pts_boundary$name)

# cleaning up this df 
print(names(pts_final))

pts_final_clean <- pts_final |>
  rename(tmax = prism_tmax_us_30s_2020_avg_30y,
         ppt = prism_ppt_us_30s_2020_avg_30y,
         veg1985 = nlcd_rawveg_1985,
         veg2005 = nlcd_rawveg_2005, 
         srai = lyr.1) |>
  select(-c(txt, muname, mukey, taxorder, musym))

names(pts_final_clean)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 3. ASSIGNING TREATMENT FOR PSM
# if a point was burned > 1984, its treated  
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# fires: Wheeler (1984), Day (2007), Thomas (2017)

# treatment years
treated_years <- c("fire_1985", "fire_2006", "fire_2017")
treated_year_nums <- c(1985, 2006, 2017)

# DEFINING TREATMENTS VS CONTROLS 
# 1. treatments in the selected fires, 
# 2. controls didn't burn since 1984
# 3. tossing the rest of the plots (e.g. fires that burned in other years)

# if a treatment plot burned more than once, selecting the latest fire year and that severity 
treated_years <- c("fire_1985", "fire_2006", "fire_2017")
all_fire_cols <- grep("^fire_\\d{4}$", names(pts_final), value = TRUE)
all_fire_cols   # check it picked up the right columns

treat_control <- pts_final_clean |>
  mutate(
    burned_treated = if_any(all_of(treated_years), ~ !is.na(.x)),
    burned_any     = if_any(all_of(all_fire_cols), ~ !is.na(.x)),
    group = case_when(
      burned_treated ~ "treated",
      !burned_any    ~ "control"
    ),
    # latest treated fire wins
    fire_year = case_when(
      !is.na(fire_2017) ~ 2017,
      !is.na(fire_2006) ~ 2006,
      !is.na(fire_1985) ~ 1985
    ),
    severity = coalesce(fire_2017, fire_2006, fire_1985)
  ) |>
  filter(!is.na(group)) |>
  select(-burned_treated, -burned_any)

# seeing how many we get 
table(treat_control$group) # 1153 control/2411 treated 

# now filtering for no severity (controls) or mod/high severity (treatments)
hs <- treat_control |>
      filter(is.na(severity) | severity %in% c(3, 4))

# now checking the breakdown 
table(hs$group) # 1153 controls/904 treatment 

# checking covariate distributions between these groups 
ggplot(hs, aes(x = ppt, color = group, fill = group)) +
  geom_density()

ggplot(hs, aes(x = soil_class, color = group, fill = group)) +
  geom_bar()

names(hs)
plot(hs["group"], pch = 19)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 4. PSM
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# cleaning up covariate names 
names(hs)

# adding a binary value for our treatment 
unmatched <- hs |>
  mutate(treatment = case_when(group == "treated" ~ 1,
                               group == "control" ~ 0))

# building our covariate model for PSM 
m1 <- treatment ~ ppt + tmax + veg1985  + slope + srai + elevation + soil_class

# nearest neighbor matching 
m.out <- matchit(m1, data = unmatched,
                 method = "nearest", 
                 caliper = 0.25, 
                exact = c("soil_class", "veg1985"))

summary(m.out)
plot(m.out, type = "jitter")

# love plot to check standardized diffs
love.plot(m.out, binary = "std")

# extracting our matched data 
matched <- match.data(m.out)
matched$treatment <- as.factor(matched$treatment)

# assessing the fire breakdown 

fire_plot <- matched |>
  filter(severity %in% c(3,4)) 

fire_plot$severity <- as.factor(fire_plot$severity)

sev_plot <- ggplot(fire_plot, aes(x = factor(fire_year), fill = severity)) +
  geom_bar(position = "dodge") +
  scale_fill_manual(
    values = c("3" = "goldenrod2", "4" = "firebrick3"),
    labels = c("3" = "Moderate", "4" = "High")
  ) +
  labs(x = "Fire year", y = "Number of plots", fill = "Severity") +
  theme_minimal()

sev_plot


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 5. ASSESSING COVARIATE BALANCE 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
matched$treatment <- as.factor(matched$treatment)

# plotting density curves
slope <- ggplot(matched, aes(x = slope, color = group, fill = group)) +
  geom_density(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal() +
  theme(legend.position = "none")

ppt <- ggplot(matched, aes(x = ppt, color = group, fill = group)) +
  geom_density(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal() +
  theme(legend.position = "none")

tmax <- ggplot(matched, aes(x = tmax, color = group, fill = group)) +
  geom_density(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal() +
  theme(legend.position = "none")

srai <-  ggplot(matched, aes(x = srai, color = group, fill = group)) +
  geom_density(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal()
 #  theme(legend.position = "none")

soils <- ggplot(matched, aes(x = soil_class, color = group, fill = group)) +
  geom_bar(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal() +
  theme(legend.position = "none")

veg <- ggplot(matched, aes(x = veg1985, color = group, fill = group)) +
  geom_density(alpha = 0.9) +
  scale_fill_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  scale_color_manual(values = c(treated = "thistle", control = "darkseagreen3")) +
  theme_minimal() +
  theme(legend.position = "none")

veg

tmax / ppt 
srai

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 7. MAPPING WHERE THE PLOTS WILL BE   
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
matched$pt_col <- ifelse(matched$group == "control", "darkseagreen3",
                  ifelse(as.character(matched$severity) == "3", "goldenrod2",
                                                                "firebrick3"))

plot(st_geometry(study_area))
plot(st_geometry(study_roads), col = "burlywood4", add = TRUE)
plot(st_geometry(matched), pch = 16, cex = 0.5,
     col = matched$pt_col, add = TRUE)

legend("bottomleft",
       legend = c("Control", "Moderate", "High"),
       col = c("darkseagreen3", "goldenrod2", "firebrick3"),
       pch = 16, bty = "n", cex = 0.8)

plot(st_geometry(study_area))

crs(nlcd_1985)
study_proj <- st_transform(study_area, crs(nlcd_1985))
clipped_1985 <- crop(nlcd_1985, study_proj, mask = TRUE)
plot(clipped_1985)

plot(st_geometry(study_area), add = TRUE)
plot(clipped_1985)

plot(nlcd_1985)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# 7. EXPORTING AS A KML FOR GOOGLE EARTH
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

export <- matched |>
  dplyr::select(geometry, severity) |>
  st_transform(4326) 

st_write(export, here("data/final_plots/kuni_plots.kml"))

export_studyarea <- study_area |>
  dplyr::select(geometry) |>
  st_transform(4326)

st_write(export_studyarea, here("data/final_plots/study_area_kml.kml"))


