  #'  ---------------------------
  #'  Bassing et al. 2026
  #'  Maps and result tables
  #'  ---------------------------
  
  #'  Clean workspace
  rm(list = ls())  

  #'  Load libraries
  library(sf)
  library(terra)
  library(tidyterra)
  library(ggplot2)
  library(cowplot)
  library(patchwork)
  library(ggspatial)
  library(ggh4x)
  library(tidyverse)

  ####  Load all spatial data  ####
  #'  -------------------------
  #'  USA boundary
  usa <- st_read("./Shapefiles/tl_2012_us_state/tl_2012_us_state.shp")
  usa_wgs84 <- st_transform(usa, "+proj=longlat +datum=WGS84 +no_defs")
  
  #'  Idaho state boundary
  id <- usa[usa$NAME == "Idaho",] 
  id_wgs84 <- st_read("./Shapefiles/tl_2012_us_state/IdahoState.shp") %>%
    st_transform("+proj=longlat +datum=WGS84 +no_defs")
  
  #'  Game Management Units (GMU)
  gmu <- st_read("./Shapefiles/IDFG_Game_Management_Units/Game_Management_Units.shp")
  gmu_wgs84 <- st_transform(gmu, "+proj=longlat +datum=WGS84 +no_defs")
  eoe_gmu_wgs84 <- st_read("./Shapefiles/IDFG_Game_Management_Units/EoE_GMUs.shp") %>%
    st_transform("+proj=longlat +datum=WGS84 +no_defs")
  
  #'  Camera locations
  cams_20s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_20s_wgs84.shp")
  cams_21s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_21s_wgs84.shp")
  cams_22s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_22s_wgs84.shp")
  cams_23s_wgs84 <- st_read("./Shapefiles/IDFG spatial data 2023 additional/cams_23s_wgs84.shp")
  #'  Data set that includes one camera per station (excludes cameras that did not move 
  #'  or moved by a few meters from year to year)
  cams_all <- bind_rows(cams_20s_wgs84, cams_21s_wgs84, cams_22s_wgs84, cams_23s_wgs84) %>%
    group_by(NwLctID) %>%
    slice(1L) %>%
    ungroup() %>%
    st_transform("+proj=longlat +datum=WGS84 +no_defs")
  
  #'  Cluster polygons
  gmu1_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu1_05.11.26.shp") %>% 
    mutate(GMU = "GMU1",
           Cluster = 9:18) %>%
    rename("GMU_clusterID" = "Clusters")
  gmu6_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu6_05.11.26.shp") %>% 
    mutate(GMU = "GMU6",
           Cluster = 19:23) %>%
    rename("GMU_clusterID" = "Clusters")
  gmu10a_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu10a_05.11.26.shp") %>% 
    mutate(GMU = "GMU10A",
           Cluster = 1:8) %>%
    rename("GMU_clusterID" = "Clusters")
  
  #'  Waterways and waterbodies
  bigwater <- st_read("./Shapefiles/National Hydrology Database Idaho State/Idaho_waterbodies_1km2.shp")
  bigwater_wgs84 <- st_transform(bigwater, crs = "+proj=longlat +datum=WGS84 +no_defs") %>%
    filter(gnis_name == "Priest Lake" | gnis_name == "Upper Priest Lake" | 
             gnis_name == "Lake Pend Oreille" | #gnis_name == "Cabinet Gorge Reservoir" | 
             gnis_name == "Chatcolet Lake" | gnis_name == "Dworshak Reservoir") %>%
    dplyr::select(gnis_name)
  priestrivers <- st_read("./Shapefiles/National Hydrology Database Idaho State/PriestRiver_flowline.shp")
  pendoreille <- st_read("./Shapefiles/National Hydrology Database Idaho State/Pendoreille_flowline.shp")
  kootenairiver <- st_read("./Shapefiles/National Hydrology Database Idaho State/KootenaiRiver_flowline.shp")
  clarkfork <- st_read("./Shapefiles/National Hydrology Database Idaho State/ClarkForkRiver_flowline.shp") 
  clearwater <- st_read("./Shapefiles/National Hydrology Database Idaho State/NorthForkClearwater_flowline.shp")
  rivers <- bind_rows(priestrivers, pendoreille, kootenairiver, clarkfork, clearwater) 
  rivers_clip <- st_intersection(rivers, eoe_gmu_wgs84)
  
  #'  Winter Severity Index (generated in Format_spatial_covariates_for_SEM.R)
  win20_WSI <- rast("./Shapefiles/IDFG spatial data 2023 additional/win20_WSI.tif")
  win21_WSI <- rast("./Shapefiles/IDFG spatial data 2023 additional/win21_WSI.tif")
  win22_WSI <- rast("./Shapefiles/IDFG spatial data 2023 additional/win22_WSI.tif")
  win23_WSI <- rast("./Shapefiles/IDFG spatial data 2023 additional/win23_WSI.tif")
  wsi_stack <- c(win20_WSI, win21_WSI, win22_WSI, win23_WSI)
  names(wsi_stack) <- c("2019 - 2020", "2020 - 2021", "2021 - 2022", "2022 - 2023")
  
  #'  Disturbed Forested (generated in Format_spatial_covariates_for_SEM.R)
  DistForest_20 <- rast("./Shapefiles/IDFG spatial data 2023 additional/DistForest_20.tif")
  DistForest_21 <- rast("./Shapefiles/IDFG spatial data 2023 additional/DistForest_21.tif")
  DistForest_22 <- rast("./Shapefiles/IDFG spatial data 2023 additional/DistForest_22.tif")
  DistForest_23 <- rast("./Shapefiles/IDFG spatial data 2023 additional/DistForest_23.tif")
  forest_stack <- c(DistForest_20, DistForest_21, DistForest_22, DistForest_23)
  names(forest_stack) <- c("2020", "2021", "2022", "2023")
  
  #'  GMU-level exogenous variables (generated in Format_spatial_covariates_for_SEM.R)
  gmu_covs <- st_read("./Shapefiles/IDFG spatial data 2023 additional/gmu_level_covariates.shp")
  
  #'  Cluster-level exogenous variables (generated in Format_spatial_covariates_for_SEM.R)
  cluster_covs <- st_read("./Shapefiles/IDFG spatial data 2023 additional/cluster_level_covariates.shp")
  
  #'  -----------------------------------------------------
  ####  Relative Abundance Index / Relative Density Index  ####
  #'  -----------------------------------------------------
  #'  Load Royle-Nichols model outputs
  filenames <- list.files("./Outputs/Relative_Abundance/RN_model/JAGS_out", pattern = "*.RData", full.names = TRUE)
  lapply(filenames, load, environment())
  
  #'  Load saved detection histories (inputs for RN models)
  load("./Data/Relative abundance data/RAI Phase 2/Detection_Histories_RNmodel/DH_npp20s_RNmod.RData")
  load("./Data/Relative abundance data/RAI Phase 2/Detection_Histories_RNmodel/DH_npp21s_RNmod.RData")
  load("./Data/Relative abundance data/RAI Phase 2/Detection_Histories_RNmodel/DH_npp22s_RNmod.RData")
  load("./Data/Relative abundance data/RAI Phase 2/Detection_Histories_RNmodel/DH_npp23s_RNmod.RData")
  
  #' #'  Load camera spatial data
  #' cams_20s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_20s_wgs84.shp")
  #' cams_21s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_21s_wgs84.shp")
  #' cams_22s_wgs84 <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/cams_22s_wgs84.shp")
  #' cams_23s_wgs84 <- st_read("./Shapefiles/IDFG spatial data 2023 additional/cams_23s_wgs84.shp")
  
  #'  List model outputs together 
  rn_bear_list <- list(RN_bear_20s, RN_bear_21s, RN_bear_22s, RN_bear_23s)
  rn_coy_list <- list(RN_coy_20s, RN_coy_21s, RN_coy_22s, RN_coy_23s)
  rn_lion_list <- list(RN_lion_20s, RN_lion_21s, RN_lion_22s, RN_lion_23s)
  rn_wolf_list <- list(RN_wolf_20s, RN_wolf_21s, RN_wolf_22s, RN_wolf_23s)
  rn_elk_list <- list(RN_elk_20s, RN_elk_21s, RN_elk_22s, RN_elk_23s)
  rn_moose_list <- list(RN_moose_20s, RN_moose_21s, RN_moose_22s, RN_moose_23s)
  rn_wtd_list <- list(RN_wtd_20s, RN_wtd_21s, RN_wtd_22s, RN_wtd_23s)
  
  #'  List one detection history per year (doesn't matter which species it relates to)
  dh_list <- list(DH_npp20s_RNmod[[1]], DH_npp21s_RNmod[[1]], DH_npp22s_RNmod[[1]], DH_npp23s_RNmod[[1]])
  
  #'  List camera spatial data
  cam_list <- list(cams_20s_wgs84, cams_21s_wgs84, cams_22s_wgs84, cams_23s_wgs84)
  
  #####  Camera-specific Relative Abundance Index (N --> RAI)  #####
  #'  ---------------------------------------------------------
  #'  Save estimated N per site
  estimated_N <- function(mod, dh, spp) {
    #'  Grab estimated N and SD per camera site
    RN.n <- mod$mean$N
    RN.sd <- mod$sd$N
    #'  Grab camera location
    locs <- rownames(dh)
    #'  Merge and format into single data frame with corresponding N & SD per site
    out <- cbind(locs, RN.n, RN.sd)
    RN_est <- as.data.frame(out) %>%
      mutate(NewLocationID = locs, 
             Species = spp,
             RN.n = as.numeric(RN.n),
             RN.sd = as.numeric(RN.sd)) %>%
      separate(locs, c("GMU", "Setup", "site"), sep = "_") %>%
      mutate(CellID = paste0(GMU, "_", site)) %>%
      dplyr::select(-site) %>%
      relocate(NewLocationID, .before = "GMU") %>%
      relocate(Species, .after = "Setup") %>%
      relocate(CellID, .after = "NewLocationID")
    return(RN_est)
  }
  rn_bear_out <- mapply(estimated_N, rn_bear_list, dh = dh_list, spp = "bear_black", SIMPLIFY = FALSE)
  rn_coy_out <- mapply(estimated_N, rn_coy_list, dh = dh_list, spp = "coyote", SIMPLIFY = FALSE)
  rn_lion_out <- mapply(estimated_N, rn_lion_list, dh = dh_list, spp = "mountain_lion", SIMPLIFY = FALSE)
  rn_wolf_out <- mapply(estimated_N, rn_wolf_list, dh = dh_list, spp = "wolf", SIMPLIFY = FALSE)
  rn_elk_out <- mapply(estimated_N, rn_elk_list, dh = dh_list, spp = "elk", SIMPLIFY = FALSE)
  rn_moose_out <- mapply(estimated_N, rn_moose_list, dh = dh_list, spp = "moose", SIMPLIFY = FALSE)
  rn_wtd_out <- mapply(estimated_N, rn_wtd_list, dh = dh_list, spp = "whitetailed_deer", SIMPLIFY = FALSE)
  
  #'  Bind species-specific RN estimates per year
  rn_2020 <- rbind(rn_bear_out[[1]], rn_coy_out[[1]], rn_lion_out[[1]], rn_wolf_out[[1]],
                   rn_elk_out[[1]], rn_moose_out[[1]], rn_wtd_out[[1]]) %>% 
    arrange(NewLocationID, Species) %>%
    mutate(season = "Smr20") %>%
    relocate(season, .after = Setup)
  rn_2021 <- rbind(rn_bear_out[[2]], rn_coy_out[[2]], rn_lion_out[[2]], rn_wolf_out[[2]],
                   rn_elk_out[[2]], rn_moose_out[[2]], rn_wtd_out[[2]]) %>% #rn_bob_out[[2]], rn_lago_out[[2]], 
    arrange(NewLocationID, Species) %>%
    mutate(season = "Smr21") %>%
    relocate(season, .after = Setup)
  rn_2022 <- rbind(rn_bear_out[[3]], rn_coy_out[[3]], rn_lion_out[[3]], rn_wolf_out[[3]],
                   rn_elk_out[[3]], rn_moose_out[[3]], rn_wtd_out[[3]]) %>% # rn_bob_out[[3]], rn_lago_out[[3]], 
    arrange(NewLocationID, Species) %>%
    mutate(season = "Smr22") %>%
    relocate(season, .after = Setup)
  rn_2023 <- rbind(rn_bear_out[[4]], rn_coy_out[[4]], rn_lion_out[[4]], rn_wolf_out[[4]],
                   rn_elk_out[[4]], rn_moose_out[[4]], rn_wtd_out[[4]]) %>% 
    arrange(NewLocationID, Species) %>%
    mutate(season = "Smr22") %>%
    relocate(season, .after = Setup)
  
  #' #'  Save as a list
  #' RN_abundance <- list(rn_2020, rn_2021, rn_2022, rn_2023)
  #' save(RN_abundance, file = paste0("./Outputs/Relative_Abundance/RN_model/RN_abundance_", Sys.Date(), ".RData")) #_2026-10-27
  
  #'  Append RN estimates to spatial data
  spatial_rn <- function(rn, spp, cams) {
    #'  Filter data to single species
    single_spp_rn <- rn %>%
      filter(Species == spp) %>%
      #'  Rename camera location column to match spatial data
      rename("NwLctID" = "NewLocationID") %>%
      mutate(RN.n.rounded = round(RN.n, 0))
    
    #'  Join spatial data with rn data
    rn_shp <- full_join(cams, single_spp_rn, by = "NwLctID") %>%
      filter(!is.na(Species)) %>%
      #'  Change camera location column back to something less awkward
      rename("NewLocationID" = "NwLctID")
    
    return(rn_shp)
  }
  spatial_rn_bear <- mapply(rn = rn_bear_out, spatial_rn, spp = "bear_black", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_coy <- mapply(rn = rn_coy_out, spatial_rn, spp = "coyote", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_lion <- mapply(rn = rn_lion_out, spatial_rn, spp = "mountain_lion", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_wolf <- mapply(rn = rn_wolf_out, spatial_rn, spp = "wolf", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_elk <- mapply(rn = rn_elk_out, spatial_rn, spp = "elk", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_moose <- mapply(rn = rn_moose_out, spatial_rn, spp = "moose", cams = cam_list, SIMPLIFY = FALSE)
  spatial_rn_wtd <- mapply(rn = rn_wtd_out, spatial_rn, spp = "whitetailed_deer", cams = cam_list, SIMPLIFY = FALSE)
  
  #' #'  List spatial RN abundance data and save
  #' spatial_RN_list <- list(spatial_rn_bear, spatial_rn_coy, spatial_rn_lion, spatial_rn_wolf,
  #'                         spatial_rn_elk, spatial_rn_moose, spatial_rn_wtd) 
  #' save(spatial_RN_list, file = paste0("./Shapefiles/IDFG spatial data/Camera_locations/spatial_RN_list_2020_2023_", Sys.Date(), ".RData"))
  #' 
  #' #'  Merge wolf results into single large spatial dataframe and save as a shapefile
  #' spatial_rn_wolf_locs <- bind_rows(spatial_rn_wolf[[1]], spatial_rn_wolf[[2]], spatial_rn_wolf[[3]], spatial_rn_wolf[[4]])
  #' st_write(spatial_rn_wolf_locs, "./Shapefiles/IDFG spatial data/Camera_locations/spatial_rn_wolf_locs_2020_2023.shp")
  
  
  #####  Cluster-specific Relative Density Index (RDI)  #####
  #'  --------------------------------------------------
  #' #'  Load cluster polygons
  #' gmu1_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu1_05.11.26.shp") %>% 
  #'   mutate(GMU = "GMU1",
  #'          Cluster = 9:18) %>%
  #'   rename("GMU_clusterID" = "Clusters")
  #' gmu6_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu6_05.11.26.shp") %>% 
  #'   mutate(GMU = "GMU6",
  #'          Cluster = 19:23) %>%
  #'   rename("GMU_clusterID" = "Clusters")
  #' gmu10a_poly <- st_read("./Shapefiles/IDFG spatial data/Camera_locations/Camera_clusters/cam_cluster_polygons_gmu10a_05.11.26.shp") %>% 
  #'   mutate(GMU = "GMU10A",
  #'          Cluster = 1:8) %>%
  #'   rename("GMU_clusterID" = "Clusters")
  
  #'  Full set of cluster polygons
  gmu_poly <- bind_rows(gmu10a_poly, gmu1_poly, gmu6_poly) %>%
    relocate(GMU_clusterID, .after = Cluster) %>%
    relocate(area_km2, .after = GMU_clusterID) %>%
    mutate(Cluster = as.numeric(Cluster))
  
  #'  Save estimated RDI per cluster
  estimated_RDI <- function(mod, spp) {
    #'  Grab JAGS output names that start with "rdi.cl"
    rdi_names <- grep("^rdi\\.cl[0-9]+$", names(mod$mean), value = TRUE)
    
    #'  Grab estimated RDI per cluster (GMU 10A: cl1 - cl8; GMU 1: cl9 - cl18; GMU 6: cl19 - cl23)
    rdi_mean <- unlist(mod$mean[rdi_names]) 
    rdi_sd <- unlist(mod$sd[rdi_names]) 
    rdi_ll <- unlist(mod$q2.5[rdi_names]) 
    rdi_ul <- unlist(mod$q97.5[rdi_names]) 
    
    #'  Create data frame with mean and 95% CRI for each cluster's estimated RDI
    rdi <- data.frame(rdi = round(rdi_mean, 2), 
                      rdi_sd = round(rdi_sd, 2),
                      rdi_lower = round(rdi_ll, 2), 
                      rdi_upper = round(rdi_ul, 2)) %>%
      #'  Add cluster and species info
      mutate(Cluster = as.numeric(sub("^rdi\\.cl", "", row.names(.))),
             Species = spp) %>%
      relocate(Cluster, .before = rdi) %>%
      relocate(Species, .before = Cluster)
    
    #'  Grab cluster shapefile
    cluster_sf <- gmu_poly %>% dplyr::select(-GMU_clusterID) %>%
      mutate(Cluster = as.numeric(Cluster))
    
    #'  Join spatial data with RDI estimates
    cluster_RDI <- right_join(cluster_sf, rdi, by = "Cluster")
    
    return(cluster_RDI)
  }
  spatial_rdi_bear <- mapply(estimated_RDI, mod = rn_bear_list, spp = "bear_black", SIMPLIFY = FALSE)
  spatial_rdi_coy <- mapply(estimated_RDI, mod = rn_coy_list, spp = "coyote", SIMPLIFY = FALSE)
  spatial_rdi_lion <- mapply(estimated_RDI, mod = rn_lion_list, spp = "mountain_lion", SIMPLIFY = FALSE)
  spatial_rdi_wolf <- mapply(estimated_RDI, mod = rn_wolf_list, spp = "wolf", SIMPLIFY = FALSE)
  spatial_rdi_elk <- mapply(estimated_RDI, mod = rn_elk_list, spp = "elk", SIMPLIFY = FALSE)
  spatial_rdi_moose <- mapply(estimated_RDI, mod = rn_moose_list, spp = "moose", SIMPLIFY = FALSE)
  spatial_rdi_wtd <- mapply(estimated_RDI, mod = rn_wtd_list, spp = "whitetailed_deer", SIMPLIFY = FALSE)
  
  #' #'  List spatial RN abundance data and save
  #' spatial_rdi_list <- list(spatial_rdi_bear, spatial_rdi_coy, spatial_rdi_lion, spatial_rdi_wolf,
  #'                          spatial_rdi_elk, spatial_rdi_moose, spatial_rdi_wtd) 
  #' save(spatial_rdi_list, file = "./Shapefiles/IDFG spatial data/Camera_locations/spatial_RDI_list_2020_2023.RData")
  #' 
  #' #'  Merge wolf results into single large spatial data frame and save as a shapefile
  #' spatial_RDI_wolf_locs <- bind_rows(spatial_rdi_wolf[[1]], spatial_rdi_wolf[[2]], spatial_rdi_wolf[[3]], spatial_rdi_wolf[[4]])
  #' st_write(spatial_RDI_wolf_locs, "./Shapefiles/IDFG spatial data/Camera_locations/spatial_rdi_wolf_locs_2020_2023.shp")
  
  
  #'  Drop spatial attributes and create summary table of RDI input data for SEM
  #'  List years
  year <- c("2020", "2021", "2022", "2023")
  #'  Function to reformat data 
  reformat_rdi <- function(spatial_rdi, spp) {
    #'  Name list by year
    names(spatial_rdi) <- year
    #'  Bind annual lists into single data frame
    nonspatial_rdi_df <- bind_rows(spatial_rdi, .id = "Year") %>%
      as.data.frame(.) %>%
      #'  Remove spatial data
      dplyr::select(-geometry) %>%
      #'  Reformat columns
      transmute(GMU = GMU, 
                Year = Year, 
                Species = spp,
                Cluster = Cluster,
                Area_km2 = round(area_km2, 2),
                #'  Combine mean and SD from cluster-level posterior distribution
                RDI = paste0(rdi, " (", rdi_sd, ")"))
    return(nonspatial_rdi_df)
  }
  rdi_bear_clean <- reformat_rdi(spatial_rdi_bear, spp = "Black bear")
  rdi_coy_clean <- reformat_rdi(spatial_rdi_coy, spp = "Coyote")
  rdi_lion_clean <- reformat_rdi(spatial_rdi_lion, spp = "Mountain lion")
  rdi_wolf_clean <- reformat_rdi(spatial_rdi_wolf, spp = "Wolf")
  rdi_elk_clean <- reformat_rdi(spatial_rdi_elk, spp = "Elk")
  rdi_moose_clean <- reformat_rdi(spatial_rdi_moose, spp = "Moose")
  rdi_wtd_clean <- reformat_rdi(spatial_rdi_wtd, spp = "White-tailed deer")
  
  #'  Bind all together now
  rdi_master_input <- bind_rows(rdi_bear_clean, rdi_coy_clean, rdi_lion_clean,
                                rdi_wolf_clean, rdi_elk_clean, rdi_moose_clean, 
                                rdi_wtd_clean) %>%
    pivot_wider(id_cols = c(GMU, Year, Cluster, Area_km2), names_from = Species, values_from = RDI) %>%
    #'  Arrange by GMU based on N to S arrangement
    arrange(match(GMU, c("GMU1", "GMU6", "GMU10A")))
  
  # write_csv(rdi_master_input, paste0("./Outputs/Relative_Abundance/RN_model/Tables/RDI_master_input_", Sys.Date(), ".csv"))
  
  
  ####  Visualize spatial data  ####
  #'  --------------------------
  #'  Map camera locations, Royle-Nichols estimates (RAI), and derived relative 
  #'  density indices (RDI) per species, GMU, cluster, and year
  
  #'  Format GMU and water data by year
  #'  Join survey year with each GMU (note GMU1 was not surveyed in 2020)
  year_surveyed <- rep(c(2020, 2021, 2022, 2023), each = 3)
  gmu_by_year <- bind_rows(eoe_gmu_wgs84, eoe_gmu_wgs84, eoe_gmu_wgs84, eoe_gmu_wgs84) %>%
    mutate(Year = year_surveyed) %>%
    #'  Remove 2020 GMU1
    filter(NAME != "1" | Year != 2020)
  
  #'  Join survey year with each river (note GMU1 was not surveyed in 2020)
  year_surveyed <- rep(c(2020, 2021, 2022, 2023), each = 384)
  river_by_year <- bind_rows(rivers_clip, rivers_clip, rivers_clip, rivers_clip) %>%
    mutate(Year = year_surveyed) %>%
    #'  Remove 2020 rivers (all in GMU1)
    filter(Year != 2020)
  
  #'  Join survey year with each large body of water (note GMU1 was not surveyed in 2020)
  year_surveyed <- rep(c(2020, 2021, 2022, 2023), each = 6)
  bigwater_by_year <- bind_rows(bigwater_wgs84, bigwater_wgs84, bigwater_wgs84, bigwater_wgs84) %>%
    # arrange(gnis_name) %>%
    mutate(Year = year_surveyed) %>%
    #'  Remove 2020 GMU1 water bodies 
    filter(gnis_name != "Lake Pend Oreille" | Year != 2020) %>%
    filter(gnis_name != "Upper Priest Lake" | Year != 2020) %>%
    filter(gnis_name != "Priest Lake" | Year != 2020) 
  
  #'  Format cluster polygon data by year
  #'  Join survey year with each GMU's polygons (note GMU1 was not surveyed in 2020)
  year_surveyed <- rep(c(2020, 2021, 2022, 2023), each = 23)
  poly_by_year <- bind_rows(gmu_poly, gmu_poly, gmu_poly, gmu_poly) %>%
    dplyr::select(c(Cluster, GMU)) %>%
    #' #'  Arrange by Cluster (e.g., Cluster #1 listed 4 times) - important for mutate below
    #' arrange(Cluster) %>%
    #'  Add survey year to each cluster
    mutate(Year = year_surveyed) %>%
    #'  Remove 2020 GMU1
    filter(GMU != "GMU1" | Year != 2020)
  
  #####  Site-specific Relative Abundance  #####
  #'  -------------------------------------
  #'  List study years
  year_list <- list("2020", "2021", "2022", "2023")
  
  #'  Add year to each data frame and unlist into one single large data frame per species
  add_yr <- function(dat, yr) {
    dat$Year <- yr
    return(dat)
  }
  rn_bear_all <- mapply(add_yr, dat = spatial_rn_bear, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_coy_all <- mapply(add_yr, dat = spatial_rn_coy, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_lion_all <- mapply(add_yr, dat = spatial_rn_lion, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_wolf_all <- mapply(add_yr, dat = spatial_rn_wolf, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_elk_all <- mapply(add_yr, dat = spatial_rn_elk, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_moose_all <- mapply(add_yr, dat = spatial_rn_moose, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rn_wtd_all <- mapply(add_yr, dat = spatial_rn_wtd, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  
  
  #'  Make one giant faceted plot where rows represent GMU and columns represent years 
  #'  to ensure that the dot sizes are all consistent for at least a single species
  map_rn <- function(sf_rn, spp) {
    #'  Define size of circles
    size_breaks <- c(0, 1, 2, 3, 5, 7, 9, 12)
    
    #'  Define GMU factor levels and colors
    sf_rn <- mutate(sf_rn, GMU = factor(GMU, levels = c("GMU1", "GMU6", "GMU10A")))
    pal <- c("darkcyan", "lightcoral", "darkgoldenrod3")
    
    #'  Create figure
    spp_rn <- ggplot() +
      #'  Plot GMU boundaries
      geom_sf(data = gmu_by_year, fill = NA) + 
      #'  Overlay water
      geom_sf(data = river_by_year, color = "lightskyblue3") + 
      geom_sf(data = bigwater_by_year, fill = "lightskyblue2") +
      #'  Overlay rounded camera-specific estimates, making semi-transparent b/c data overlap
      geom_sf(data = sf_rn, aes(size = RN.n.rounded, colour = GMU, fill = GMU), shape = 21, alpha = 3/10) +
      #'  Define breaks for size of points
      scale_size_continuous(breaks = size_breaks, range = c(0,12)) +
      #'  Adjust color and fill for each point by GMU
      scale_color_manual(values = pal) +
      scale_fill_manual(values = pal) +
      #'  Format axes and legend
      labs(size = "Predicted \nRAI", x = "Longitude", y = "Latitude", 
           title = paste(spp, "relative abundance index")) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
            text = element_text(size = 30),
            #'  Lengthen legend so values are more spaced apart
            legend.key.height = unit(1.10, "cm")) +
      #'  Legends: opaque, larger symbols (alpha override only affects the legend)
      guides(
        size = guide_legend(order = 1, ncol = 1, 
                            override.aes = list(alpha = 1, fill = "grey70",
                                                colour = "grey20", stroke = 1)),
        colour = guide_legend(order = 2, ncol = 1, override.aes = list(alpha = 1, size = 7, stroke = 1.2)),
        fill = "none"      # colour and fill share one palette, so show only one GMU legend
      ) +
      facet_wrap(~Year, nrow = 1, ncol = 4) 
    
    #'  Plot each map
    print(spp_rn)
    
    return(spp_rn)
  }
  rn_maps_bear <- map_rn(rn_bear_all, spp = "Black bear")
  rn_maps_coy <- map_rn(rn_coy_all, spp = "Coyote")
  rn_maps_lion <- map_rn(rn_lion_all, spp = "Mountain lion")
  rn_maps_wolf <- map_rn(rn_wolf_all, spp = "Wolf")
  rn_maps_elk <- map_rn(rn_elk_all, spp = "Elk")
  rn_maps_moose <- map_rn(rn_moose_all, spp = "Moose")
  rn_maps_wtd <- map_rn(rn_wtd_all, spp = "White-tailed deer")
  
  
  #####  Cluster-specific Relative Density  #####
  #'  --------------------------------------
  #'  Add year to RDI data and combine into single data frame per species
  rdi_bear_all <- mapply(add_yr, dat = spatial_rdi_bear, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_coy_all <- mapply(add_yr, dat = spatial_rdi_coy, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_lion_all <- mapply(add_yr, dat = spatial_rdi_lion, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_wolf_all <- mapply(add_yr, dat = spatial_rdi_wolf, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_elk_all <- mapply(add_yr, dat = spatial_rdi_elk, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_moose_all <- mapply(add_yr, dat = spatial_rdi_moose, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  rdi_wtd_all <- mapply(add_yr, dat = spatial_rdi_wtd, yr = year_list, SIMPLIFY = FALSE) %>% bind_rows(.)
  
  #'  Function to map RDI per cluster for each GMU and year
  map_rdi <- function(sf_rdi, n_breaks = 5, spp) {
    #'  Define min and max bounds of data set
    rdi_min <- floor(min(sf_rdi$rdi, na.rm = TRUE) * 100) / 100
    rdi_max <- ceiling(max(sf_rdi$rdi, na.rm = TRUE) * 100) / 100
    
    #'  Define breaks in continuous fill scale 
    size_breaks <- round(seq(rdi_min, rdi_max, length.out = n_breaks), 2)
    print(size_breaks)
    
    #'  Create figure
    spp_rdi <- ggplot() +
      geom_sf(data = sf_rdi, aes(fill = rdi, group = Year)) +
      #'  Adjust fill gradient based on defined breaks and limits
      scale_fill_gradient2(low = "#f5f5f5", mid = "#54a1a1", high = "#1f6f6f", 
                           midpoint = mean(sf_rdi$rdi),
                           limits = c(rdi_min, rdi_max),
                           breaks = size_breaks,
                           labels = function(x) sprintf("%.2f", x)) + 
      #'  Overlay GMU boundaries (skipping GMU1 in 2020)
      geom_sf(data = gmu_by_year, fill = NA) + 
      #'  Overlay water
      geom_sf(data = river_by_year, color = "lightskyblue3") + 
      geom_sf(data = bigwater_by_year, fill = "lightskyblue2") +
      #'  Format axes and legend
      labs(fill = "Relative \nDensity \nIndex (RDI)", x = "Longitude", y = "Latitude",
           title = paste(spp, "relative density index")) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
            text = element_text(size = 30),
            #'  Add extra space around legend title so it does not overlap scale
            legend.title = element_text(margin = margin(b = 15, unit = "pt")),
            #'  Lengthen legend so values are more spaced apart
            legend.key.height = unit(1.25, "cm")) +
      #'  Format map layout
      facet_wrap(~Year, nrow = 1, ncol = 4) 
    
    return(spp_rdi)
  }
  (rdi_maps_bear <- map_rdi(sf_rdi = rdi_bear_all, spp = "Black bear"))
  (rdi_maps_coy <- map_rdi(sf_rdi = rdi_coy_all, spp = "Coyote"))
  (rdi_maps_lion <- map_rdi(sf_rdi = rdi_lion_all, spp = "Mountain lion"))
  (rdi_maps_wolf <- map_rdi(sf_rdi = rdi_wolf_all, spp = "Wolf"))
  (rdi_maps_elk <- map_rdi(sf_rdi = rdi_elk_all, spp = "Elk"))
  (rdi_maps_moose <- map_rdi(sf_rdi = rdi_moose_all, spp = "Moose"))
  (rdi_maps_wtd <- map_rdi(sf_rdi = rdi_wtd_all, spp = "White-tailed deer"))
  
  
  

  #'  ------------------
  ####  Study area map  ####
  #'  ------------------
  #####  Map #1: USA with Idaho highlighted  #####
  usa_map <- ggplot() +
    geom_sf(data = usa_wgs84, fill = "white", color = "gray50", linewidth = 0.2) +
    geom_sf(data = id_wgs84, fill = "gray20", color = "gray20") +
    #'  Constrain plot to the lower 48 
    coord_sf(xlim = c(-124.2, -68.2), ylim = c(25, 49)) +
    theme_minimal() +  
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x=element_blank(), axis.ticks.x=element_blank(), axis.title.x=element_blank(),
          axis.text.y=element_blank(), axis.ticks.y=element_blank(), axis.title.y=element_blank(),
          #'  No margins around figure
          plot.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"))
  
  #####  Map #2: Idaho, GMUs, and Study GMUs  #####
  #'  Study area colors
  eoe_gmu_wgs84 <- mutate(eoe_gmu_wgs84, NAME = as.factor(NAME),
                          NAME = factor(NAME, levels = c("1", "6", "10A")))
  eoe_color <- c("darkcyan", "lightcoral", "darkgoldenrod3")
  
  #'  Plot study areas within Idaho
  ID_study_areas <- ggplot() +
    geom_sf(data = gmu_wgs84, fill = "gray95", color="gray50", linewidth = 0.2) + #0.5
    geom_sf(data = eoe_gmu_wgs84, aes(fill = NAME, color = NAME), linewidth = 0.2, alpha = 0.7) + #0.75
    scale_fill_manual(values = eoe_color) +
    scale_color_manual(values = eoe_color) +
    labs(fill = "GMU", color = "GMU") +
    geom_rect(aes(xmin = -117.3, xmax = -114.15, ymin = 45.75, ymax = 49.25), color = "black", fill = NA, linewidth = 0.4) + 
    theme_minimal() +
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          legend.title = element_text(size = 12), #18 #, family = "serif"
          legend.text = element_text(size = 12), #16 #, family = "serif"
          legend.key.size = unit(0.5, "lines")) +
    theme(legend.justification = c(1, 0)) 
  
  #####  Map #3: Camera locations  #####
  camera_locs <- ggplot() +
    geom_sf(data = gmu_wgs84, fill = "gray95", color="gray50", linewidth = 0.2) + #0.5
    geom_sf(data = eoe_gmu_wgs84, aes(fill = NAME, color = NAME), linewidth = 0.2, alpha = 0.7) + 
    geom_sf(data = cams_all, aes(shape = "Camera"), 
            fill = "gray75", color = "black", size = 1.5, stroke = 0.3) + #shape = 21, 
    scale_fill_manual(values = eoe_color) +
    scale_color_manual(values = eoe_color) +
    scale_shape_manual(values = 21) +    
    #'  Constrain plot to northern Idaho
    coord_sf(xlim = c(-117.5, -114.0), ylim = c(45.75, 49.25)) +
    #'  Add rectangle around same spatial extent as in study area map
    geom_rect(aes(xmin = -117.3, xmax = -114.15, ymin = 45.75, ymax = 49.25), color = "black", fill = NA, linewidth = 0.4) + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
          text = element_text(size = 20),
          legend.position = "none") 
  
  ######  FULL INSET MAP  ######
  #'  Make some final adjustments to each map
  usa_inset <- usa_map +
    theme(plot.background = element_rect(fill = "white", color = NA))
  
  ID_inset <- ID_study_areas +
    #'  Remove extra space around map (tighter boarder)
    coord_sf(expand = FALSE) +                       
    theme(legend.position = "none",
          #'  Add tiny padding inside boarder
          plot.margin = margin(2, 2, 2, 2, unit = "pt"),   
          #'  Add a light gray boarder around the entire map .... or not
          plot.background = element_rect(fill = "white", linewidth = 0.5)) #color = "gray50", 
  
  camera_main <- camera_locs +
    #'  Add legend for GMU colors and Camera symbology
    labs(fill = "GMU", color = "GMU", shape = NULL) +   # shape = NULL drops the "shape" title
    guides(fill  = guide_legend(order = 1),
           color = guide_legend(order = 1),
           shape = guide_legend(order = 2,
           override.aes = list(fill = "gray75", color = "black", size = 2.5))) +
    #'  Add scale bar, bottom-left (bl)
    annotation_scale(location = "bl", width_hint = 0.20, unit_category = "metric",
                     style = "bar",                       # alternating black/white blocks
                     bar_cols = c("black", "white"),
                     line_col = "black", line_width = 0.6,
                     text_col = "black", text_cex = 0.9, #text_face = "bold", 
                     height = unit(0.10, "in"),
                     pad_x = unit(0.10, "in"), pad_y = unit(0.10, "in")) +
    #'  Add North arrow, stacked above scale bar
    annotation_north_arrow(location = "bl", which_north = "true",
                           style = north_arrow_minimal(text_size = 10),
                           height = unit(0.5, "in"), width = unit(0.5, "in"),
                           pad_x = unit(0.3, "in"), pad_y = unit(0.5, "in")) +
    #'  Place legend
    theme(legend.position = "right",
          legend.justification = "bottom", 
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 14))
  
  #'  Final map with all insets
  study_area_fig_v1 <- camera_main +
    #'  Idaho inset: smaller box, pushed into the upper-right dead space
    inset_element(ID_inset,
                  left = 0.62, bottom = 0.55, right = 0.99, top = 1,
                  align_to = "panel") +
    #'  USA inset: upper-right corner of the Idaho inset
    inset_element(usa_inset,
                  # left = 0.81, bottom = 0.83, right = 0.98, top = 1.02,
                  left = 0.62, bottom = 0.40, right = 0.90, top = 0.60,
                  align_to = "panel")
  plot(study_area_fig_v1)
  
  study_area_fig_v2 <- camera_main +
    #'  Idaho inset: smaller box, pushed into the upper-right dead space
    inset_element(ID_inset,
                  left = 1.02, bottom = 0.53, right = 1.39, top = 0.98,
                  align_to = "panel") +
    #'  USA inset: upper-right corner of the Idaho inset
    inset_element(usa_inset,
                  # left = 0.81, bottom = 0.83, right = 0.98, top = 1.02,
                  left = 1.02, bottom = 0.31, right = 1.39, top = 0.58,
                  align_to = "panel")
  plot(study_area_fig_v2)
  
  #' study_area_fig_v3 <- camera_main +
  #'   #'  Idaho inset: smaller box, pushed into the upper-right dead space
  #'   inset_element(ID_inset,
  #'                 left = 0.52, bottom = 0.52, right = 0.89, top = 0.97,
  #'                 align_to = "panel") +
  #'   #'  USA inset: upper-right corner of the Idaho inset
  #'   inset_element(usa_inset,
  #'                 left = 0.71, bottom = 0.84, right = 0.88, top = 0.98,
  #'                 align_to = "panel")

  
  #'  ---------------------------
  ####  Exogenous variable maps  ####
  #'  ---------------------------
  #####  Winter Severity Inded  #####
  #'  --------------------------
  #'  Reproject GMUs to match WSI projection
  gmu_by_yr_wsi <- st_transform(gmu_by_year, crs(wsi_stack[[1]])) %>%
    mutate(lyr = as.character(Year),
           lyr = ifelse(lyr == "2020", "2019 - 2020", lyr), 
           lyr = ifelse(lyr == "2021", "2020 - 2021", lyr), 
           lyr = ifelse(lyr == "2022", "2021 - 2022", lyr), 
           lyr = ifelse(lyr == "2023", "2022 - 2023", lyr))
  
  #'  Map WSI by year and overlay GMUs
  wsi_map <- ggplot() +
    geom_spatraster(data = wsi_stack) +
    #'  Study area boundaries (repeated in every panel)
    geom_sf(data = gmu_by_yr_wsi, fill = NA, color = "black", linewidth = 1) +
    facet_wrap(~lyr, nrow = 1) +
    # scale_fill_viridis_c(option = "mako", direction = -1, na.value = "transparent",
    #                      name = "Winter severity\nindex (WSI)") +
    scale_fill_viridis_c(option = "mako", 
                         #' with direction -1, begin cuts off the darkest 30% of the palette
                         direction = -1, begin = 0.3,        
                         na.value = "transparent",
                         name = "Winter severity\nindex (WSI)") +
    coord_sf(expand = FALSE) +
    labs(x = "Longitude", y = "Latitude",
         title = "Annual winter severity (Oct - May)") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          text = element_text(size = 20),
          legend.title = element_text(margin = margin(b = 15, unit = "pt")),
          legend.key.height = unit(1.10, "cm"))
  wsi_map
  
  #####  Percent Disturbed Forest by Cluster  #####
  #'  ----------------------------------------
  #'  Reproject cluster polygons and GMUs 
  poly_by_yr_forest <- st_transform(poly_by_year, crs(forest_stack[[1]])) %>%
    mutate(lyr = as.character(Year))
  gmu_by_yr_forest <- st_transform(gmu_by_year, crs(forest_stack[[1]])) %>%
    mutate(lyr = as.character(Year))
  
  #'  Convert each layer to a labeled categorical raster with the same levels
  forest_df <- as.data.frame(forest_stack, xy = TRUE) |>
    pivot_longer(-c(x, y), names_to = "lyr", values_to = "loss") |>
    filter(!is.na(loss)) |>
    mutate(loss = factor(loss, levels = c(0, 1), labels = c("No loss", "Loss")))
  
  #'  Map canopy loss from previous 20 years (used to estimate percent disturbed forest)
  forest_map <- ggplot() +
    geom_raster(data = forest_df, aes(x = x, y = y, fill = loss)) +
    #'  Study area boundaries (repeated in every panel)
    geom_sf(data = gmu_by_yr_forest, fill = NA, color = "black", linewidth = 1) +
    geom_sf(data = poly_by_yr_forest, fill = NA, color = "black", linewidth = 0.75) +
    facet_wrap(~lyr, nrow = 1) +
    scale_fill_manual(values = c("No loss" = "#006a4e", "Loss" = "gray90"),
                      na.value = "transparent", na.translate = FALSE,
                      name = "Canopy \ncover") +
    coord_sf(expand = FALSE) +
    labs(x = "Longitude", y = "Latitude",
         title = "Previous 20 years of accumulated forest disturbance") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          text = element_text(size = 20),
          legend.title = element_text(margin = margin(b = 15, unit = "pt")))
  forest_map
  
  #####  Harvest data - non-wolf  ####
  #'  Reformat species-specific harvest for plotting
  elk_harv_df <- gmu_covs %>%
    dplyr::select(c(GMU, E_100_201, E_100_2020, E_100_2021, E_100_2022)) %>%
    pivot_longer(-c(GMU,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "E_100_201", "2019", harv_yr),
           Year = ifelse(harv_yr == "E_100_2020", "2020", Year),
           Year = ifelse(harv_yr == "E_100_2021", "2021", Year),
           Year = ifelse(harv_yr == "E_100_2022", "2022", Year)) %>%
    filter(GMU != "GMU1" | Year != "2019")
  deer_harv_df <- gmu_covs %>%
    dplyr::select(c(GMU, D_100_201, D_100_2020, D_100_2021, D_100_2022)) %>%
    pivot_longer(-c(GMU,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "D_100_201", "2019", harv_yr),
           Year = ifelse(harv_yr == "D_100_2020", "2020", Year),
           Year = ifelse(harv_yr == "D_100_2021", "2021", Year),
           Year = ifelse(harv_yr == "D_100_2022", "2022", Year)) %>%
    filter(GMU != "GMU1" | Year != "2019")
  moose_harv_df <- gmu_covs %>%
    dplyr::select(c(GMU, M_100_201, M_100_2020, M_100_2021, M_100_2022)) %>%
    pivot_longer(-c(GMU,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "M_100_201", "2019", harv_yr),
           Year = ifelse(harv_yr == "M_100_2020", "2020", Year),
           Year = ifelse(harv_yr == "M_100_2021", "2021", Year),
           Year = ifelse(harv_yr == "M_100_2022", "2022", Year)) %>%
    filter(GMU != "GMU1" | Year != "2019")
  lion_harv_df <- gmu_covs %>%
    dplyr::select(c(GMU, L_100_201, L_100_2020, L_100_2021, L_100_2022)) %>%
    pivot_longer(-c(GMU,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "L_100_201", "2019", harv_yr),
           Year = ifelse(harv_yr == "L_100_2020", "2020", Year),
           Year = ifelse(harv_yr == "L_100_2021", "2021", Year),
           Year = ifelse(harv_yr == "L_100_2022", "2022", Year)) %>%
    filter(GMU != "GMU1" | Year != "2019")
  bear_harv_df <- gmu_covs %>%
    dplyr::select(c(GMU, B_100_201, B_100_2020, B_100_2021, B_100_2022)) %>%
    pivot_longer(-c(GMU,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "B_100_201", "2019", harv_yr),
           Year = ifelse(harv_yr == "B_100_2020", "2020", Year),
           Year = ifelse(harv_yr == "B_100_2021", "2021", Year),
           Year = ifelse(harv_yr == "B_100_2022", "2022", Year)) %>%
    filter(GMU != "GMU1" | Year != "2019")
  
  #'  Adjust gmu_by_year and water by_year to mirror harvest year (1-yr lag)
  gmu_by_year_lag <- gmu_by_year %>%
    mutate(Year = ifelse(Year == "2020", "2019", Year), 
           Year = ifelse(Year == "2021", "2020", Year), 
           Year = ifelse(Year == "2022", "2021", Year), 
           Year = ifelse(Year == "2023", "2022", Year))
  river_by_year_lag <- river_by_year %>%
    mutate(Year = ifelse(Year == "2020", "2019", Year), 
           Year = ifelse(Year == "2021", "2020", Year), 
           Year = ifelse(Year == "2022", "2021", Year), 
           Year = ifelse(Year == "2023", "2022", Year))
  bigwater_by_year_lag <- bigwater_by_year %>%
    mutate(Year = ifelse(Year == "2020", "2019", Year), 
           Year = ifelse(Year == "2021", "2020", Year), 
           Year = ifelse(Year == "2022", "2021", Year), 
           Year = ifelse(Year == "2023", "2022", Year))
             
  #'  Function to map harvest data at GMU-level
  harvest_maps <- function(harv, nbin, spp) {
    #'  Create breaks based on spread of harvest density data
    max_harv <- ceiling(max(harv$harv_density, na.rm = TRUE) * 100) / 100
    size_breaks <- round(seq(0, max_harv, length.out = nbin), 2)
    # max_harv <- max(harv$harv_density) 
    # size_breaks <- round(seq(0, max_harv, length.out = nbin), 2)
    print(size_breaks)
    
    #'  Map harvest data
    harv_map <- ggplot() +
      geom_sf(data = harv, aes(fill = harv_density, group = Year)) +
      #'  Adjust fill gradient based on defined breaks and limits
      scale_fill_gradientn(colours = c("#FFF7EC", "#FC8D59", "#7F0000"),
                           limits  = range(size_breaks),     
                           breaks  = size_breaks,
                           #'  Ensure legend has two digits after decimal place
                           labels  = function(x) sprintf("%.2f", x)) +
      #'  Overlay GMU boundaries (skipping GMU1 in 2020)
      geom_sf(data = gmu_by_year_lag, fill = NA) + 
      #'  Overlay water
      geom_sf(data = river_by_year_lag, color = "lightskyblue3") + 
      geom_sf(data = bigwater_by_year_lag, fill = "lightskyblue2") +
      #'  Adjust number of tick marks on x-axis (avoids over crowding)
      scale_x_continuous(breaks = scales::breaks_pretty(n = 2)) +
      #'  Format axes and legend
      labs(fill = expression(atop("Harvest per", "100 km"^2)), x = "Longitude", y = "Latitude",
           title = paste("Annual", spp, "harvest")) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
            text = element_text(size = 12),
            #'  Add extra space around legend title so it does not overlap scale
            legend.title = element_text(margin = margin(b = 15, unit = "pt")),
            #'  Lengthen legend so values are more spaced apart
            legend.key.height = unit(1.5, "cm")) +
      #'  Format map layout
      facet_wrap(~Year, nrow = 1, ncol = 4 ) 
    return(harv_map)
  }
  
  elk_harv_map <- harvest_maps(harv = elk_harv_df, nbin = 6, spp = "elk")
  deer_harv_map <- harvest_maps(harv = deer_harv_df, nbin = 6, spp = "white-tailed deer")
  lion_harv_map <- harvest_maps(harv = lion_harv_df, nbin = 6, spp = "mountain lion")
  bear_harv_map <- harvest_maps(harv = bear_harv_df, nbin = 6, spp = "black bear")
  
  #####  Harvest data - wolf  ####
  #'  Reformat wolf harvest data for easier mapping
  wolf_harv_df <- cluster_covs %>%
    #'  Unlike other harvest data, wolf harvest is not time lagged b/c spans almost 
    #'  full year prior to start of each sampling season (e.g., wolf_2020 is applied 
    #'  to RDI 2020 and includes harvest from 2019 into 2020).
    dplyr::select(c(Clstr_n, GMU, w_2020_, w_2021_, w_2022_, w_2023_)) %>%
    pivot_longer(-c(GMU,Clstr_n,geometry), names_to = "harv_yr", values_to = "harv_density") %>%
    mutate(Year = ifelse(harv_yr == "w_2020_", "2020", harv_yr),
           Year = ifelse(harv_yr == "w_2021_", "2021", Year),
           Year = ifelse(harv_yr == "w_2022_", "2022", Year),
           Year = ifelse(harv_yr == "w_2023_", "2023", Year)) %>%
    rename("Cluster" = "Clstr_n") %>%
    filter(GMU != "GMU1" | Year != "2020")
  
  #'  Isolate cluster boundary data by year
  cluster_by_wolfyear <- dplyr::select(wolf_harv_df, c(Cluster, GMU, Year))
  
  #'  Create breaks based on spread of wolf harvest density data
  max_harv <- ceiling(max(wolf_harv_df$harv_density, na.rm = TRUE) * 100) / 100
  size_breaks <- round(seq(0, max_harv, length.out = 6), 2)
  print(size_breaks)
  
  #'  Map harvest data for wolf harvest
  wolf_harv_map <- ggplot() +
    geom_sf(data = wolf_harv_df, aes(fill = harv_density, group = Year)) +
    #'  Adjust fill gradient based on defined breaks and limits
    scale_fill_gradientn(colours = c("#FFF7EC", "#FC8D59", "#7F0000"),
                         limits  = range(size_breaks),     
                         breaks  = size_breaks,
                         labels  = function(x) sprintf("%.2f", x)) +
    #'  Overlay GMU boundaries (skipping GMU1 in 2020)
    geom_sf(data = gmu_by_year, fill = NA) + 
    geom_sf(data = cluster_by_wolfyear, fill = NA) + 
    #'  Overlay water
    geom_sf(data = river_by_year, color = "lightskyblue3") + 
    geom_sf(data = bigwater_by_year, fill = "lightskyblue2") +
    # scale_x_continuous(breaks = scales::breaks_pretty(n = 2)) +
    #'  Format axes and legend
    labs(fill = expression(atop("Harvest per", "100 km"^2)), 
         x = "Longitude", y = "Latitude",
         title = "Annual wolf harvest") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),
          text = element_text(size = 20),
          #'  Add extra space around legend title so it does not overlap scale
          legend.title = element_text(margin = margin(b = 15, unit = "pt")),
          #'  Lengthen legend so values are more spaced apart
          legend.key.height = unit(1.5, "cm")) +
    #'  Format map layout
    facet_wrap(~Year, nrow = 1, ncol = 4 )
  wolf_harv_map
  
  #'  ----------------
  ####  Save figures  ####
  #'  ----------------
  #'  Inset study area map
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/Study_area_map.tiff", study_area_fig_v1, 
         width = 7, height = 8, dpi = 600)
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/Study_area_map_2.tiff", study_area_fig_v2, 
         width = 8, height = 8, dpi = 600)
  
  #####  Merge RAI and RDI maps  #####
  #'  ---------------------------
  bear_RN_maps <- rn_maps_bear + rdi_maps_bear + plot_annotation(tag_levels = 'a')
  coy_RN_maps <- rn_maps_coy + rdi_maps_coy + plot_annotation(tag_levels = 'a')
  lion_RN_maps <- rn_maps_lion + rdi_maps_lion + plot_annotation(tag_levels = 'a')
  wolf_RN_maps <- rn_maps_wolf + rdi_maps_wolf + plot_annotation(tag_levels = 'a')
  elk_RN_maps <- rn_maps_elk + rdi_maps_elk + plot_annotation(tag_levels = 'a')
  moose_RN_maps <- rn_maps_moose + rdi_maps_moose + plot_annotation(tag_levels = 'a')
  wtd_RN_maps <- rn_maps_wtd + rdi_maps_wtd + plot_annotation(tag_levels = 'a')
  
  #'  Merged figures (RAI and RDI)
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_blackbear_2020_2023.tiff", bear_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_coyote_2020_2023.tiff", coy_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_lion_2020_2023.tiff", lion_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_wolf_2020_2023.tiff", wolf_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_elk_2020_2023.tiff", elk_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_moose_2020_2023.tiff", moose_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/RAI_RDI_map_wtd_2020_2023.tiff", wtd_RN_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  
  #'  Exogenous variables: forest and WSI
  bottomup_exog_maps <- forest_map + wsi_map + plot_annotation(tag_levels = 'a') &
    theme(text = element_text(size = 30))
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/Exog_bottom_up_map.tiff", bottomup_exog_maps,
         units = "in", width = 30, height = 10, dpi = 600, device = "tiff", compression = "lzw")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/winter_severity_map.tiff", wsi_map,
         units = "in", width = 14, height = 8, dpi = 300, device = "tiff", compression = "lzw", # lossless, keeps the file size manageable
         bg = "white")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/canopy_cover_loss_map.tiff", forest_map,
         units = "in", width = 14, height = 8, dpi = 300, device = "tiff", compression = "lzw", 
         bg = "white")
  
  #'  Exogenous variables: harvest
  gmu_harvest <- ((elk_harv_map + deer_harv_map) / (bear_harv_map + lion_harv_map)) + 
    plot_annotation(tag_levels = 'a') & theme(text = element_text(size = 30))
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/gmu_harvest_map.tiff", gmu_harvest,
         units = "in", width = 25, height = 15, dpi = 300, device = "tiff", compression = "lzw", 
         bg = "white")
  ggsave("./Outputs/Relative_Abundance/RN_model/Figures/wolf_harvest_map.tiff", wolf_harv_map,
         units = "in", width = 12, height = 8, dpi = 300, device = "tiff", compression = "lzw", 
         bg = "white")
  
  
  