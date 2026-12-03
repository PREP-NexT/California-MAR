# Allocate floodwater, construct land-use portfolios, and solve each scenario.
rest_actions <- c("RR", "RU", "GWRU", "RRGWRU")
rest_actions <- rest_actions[rest_actions %in% z_names]
ret_actions <- c("RR", "RW", "RRGWRU")
ret_actions <- ret_actions[ret_actions %in% z_names]
gwr_actions <- c("GWRU", "GWRI", "RRGWRU", "CUGWRI")
gwr_actions <- gwr_actions[gwr_actions %in% z_names]
wat_actions <- c("RR", "CU", "RW", "GWRU", "GWRI", "RRGWRU", "CUGWRI")
wat_actions <- wat_actions[wat_actions %in% z_names]
get_ag_actions <- c("CU", "CUGWRI")
get_ag_actions <- get_ag_actions[get_ag_actions %in% z_names]
wat_obj_bysub_names <- paste0("wat_obj_sb", region_inds)

optim_rows <- which(scen_df$scen_id %in% optim_scens)

rast_stat_inf <- data.frame()
water_use <- data.frame()
optim_status <- data.frame()
stat_cost <- data.frame(actions=c('overall', z_names))
stat_gwr_vol_bysub <- data.frame(region=c(1:10))
stat_ag_loss <- data.frame(actions=c('overall', z_names))
stat_land_loss <- data.frame(actions=c('net_ret', 'new_ret', 'get_ag', 'BAU_ret', 'back_to_ag_percent'))
stat_land_use <- data.frame(actions=c(z_names, 'gwr_area', 'ret_area'))
num_selected_units <- data.frame(actions=c('overall', z_names, "RU_withlockin"))

for (si in optim_rows){ # Run optimizer for each parameter combo

  scen <- scen_df[si, ]

  print(paste("Starting optim scenario", scen$scen_id, "at", date()))
  print(scen)
  print(file_ind)
  print(z_names)

  #### Extract repeatedly used params ####

  scen_id <- scen$scen_id

  SGMA_scen  <- scen$SGMA_scen  # SWAP SGMA scenario
  ds_scen_id <- scen$ds_scen_id # unique combo for weights/inputs to ds process
  lulc_opt <- scen$lulc_opt     # Key for land cover used for workflow
  delta_ASWAR_share <- scen$delta_ASWAR_share
  max_ASWAR_share <- 0.99
  wet_days <- 60
  GWRU_days <- wet_days
  GWRI_days <- 6*(wet_days/6/2)
  GWRU_loss_rate <- 0.1
  GWRI_loss_rate <- 0.1
  FASWAR_threshold <- 20
  sw_supply_change <- scen$sw_supply_change
  unit_cost_cha_GWRU <- 1
  unit_cost_cha_GWRI <- 1
  CU_cost_rate <- 1

  SAGBI_DPR <- raster(paste0(inputs_ready_dir, "/SAGBI_DPR_", active_res, ".tif"))
  DPR_intercept <- -0.08646469
  DPR_slope <- 0.002659
  perco_rate <- DPR_slope * SAGBI_DPR + DPR_intercept
  perco_rate[perco_rate<0] <- NA
  perco_rate_by_reg <- zonal(perco_rate, regions_rast, "mean")

  perco_rate <- scen$infiltration_rate_coef * perco_rate

  active_res <- scen$res

  ha_per_pix <- (active_res/100)^2
  WIB_level_cost <- (29.380+13.531)*scen$level_cost_coef
  OFR_level_cost <- (49.834+10.358)*scen$level_cost_coef

  keep_nat_cost <- scen$keep_nat_cost

  nat_thresh_frac <- scen$nat_thresh              # as fraction of pixel
  nat_thresh_ha  <- nat_thresh_frac * ha_per_pix  # in hectares

  hq_threshes <- rep(scen$HQ_hab_thresh, length(sdm_names))

  #### Reading and processing key input rasters ####
  if(SGMA_scen=="PRE"){

    stop("Have not updated the fractional-based workflow to work on Pre-SGMA")
    BAU_lulc <- raster(paste0(inputs_ready_dir,
                              "/lulc_4CA_idle_as_row_", active_res, ".tif"))

  } else { # SGMA scenarios:

    BAU_lulc <- stack(paste0(outs_dir, "/",
                             "lod_", SGMA_scen, "_", lulc_opt, "_",
                             active_res, "_", ds_scen_id, ".tif"))

    names(BAU_lulc) <- lass_names

  }

  BAU_lulc_base <- stack(paste0(outs_dir, "/",
                             "lod_", "BASE", "_", lulc_opt, "_",
                             active_res, "_", ds_scen_id, ".tif"))
  names(BAU_lulc_base) <- lass_names

  BAU_ret_area <- raster(paste0(outs_dir, "/BAU_ret_area_",
                                SGMA_scen, "_", active_res, "_",
                                lulc_opt, "_", ds_scen_id, ".tif"))
  RA_ret <- BAU_ret_area/BAU_lulc_base$ag_foot_ha

  for (i in 1:length(sdm_names)){
    assign(sdm_names[i], raster(paste0(inputs_ready_dir, "/", sdm_names[i], "_",
                                       active_res, ".tif")))
  }

  for (i in 1:length(sdm_names)){

    temp_ecdf <- ecdf(get(sdm_names[i])[])
    active_thresh <- quantile(temp_ecdf, hq_threshes[i])

    assign(paste0(sdm_names[i], "_bin"), get(sdm_names[i]) > active_thresh)

  }

  sdm_names_bin <- paste0(sdm_names, "_bin")

  sdm_stack_bin <- stack(get(sdm_names_bin[1]),
                         get(sdm_names_bin[2]),
                         get(sdm_names_bin[3]),
                         get(sdm_names_bin[4]),
                         get(sdm_names_bin[5]))

  names(sdm_stack_bin) <- sdm_names_bin

  agg_hab_fp <- paste0(inputs_ready_dir, "/", "sdms_summed",
                         "_", active_res, ".tif")
  if(file.exists(agg_hab_fp)){
    agg_hab <- raster(paste0(inputs_ready_dir, "/", "sdms_summed",
                           "_", active_res, ".tif"))
  } else {

    cat("Note, creating sdms_summed from pre-coarsened SDMs.\n")
    agg_hab <- (
      get(sdm_names[1]) + get(sdm_names[2]) + get(sdm_names[3]) +
      (get(sdm_names[4]) + get(sdm_names[5]))
    )

  }

  obj_brick <- brick(paste0(outs_dir, "/", "obj_brick", "_",
                            SGMA_scen, "_", active_res, "_", lulc_opt, "_",
                            ds_scen_id, ".tif"))

  ag_obj  <- obj_brick[[1]]
  wat_obj <- obj_brick[[2]]

  obj_brick_base <- brick(paste0(outs_dir, "/", "obj_brick", "_",
                            "BASE", "_", active_res, "_", lulc_opt, "_",
                            ds_scen_id, ".tif"))
  ag_obj_base  <- obj_brick_base[[1]]
  wat_obj_base <- obj_brick_base[[2]]

  #### Set locked-in solution components ####

  token_rast <- BAU_lulc$nat_ha # template, gets immediately overwritten
  token_rast[] <- 0

  RR_lockin <- token_rast
  CU_lockin <- token_rast
  RW_lockin <- token_rast
  GWRU_lockin <- token_rast
  GWRI_lockin <- token_rast
  RRGWRU_lockin <- token_rast
  CUGWRI_lockin <- token_rast

  if (scen$lockin == "protected"){

    warning("Use of protected areas for lock-in not tested thoroughly.")
    RU_lockin <- protected # wall-to-wall 0/1 to be filtered below

  } else if (scen$lockin == "allnat") {

    natlands <- TRUEorNA(BAU_lulc$nat_ha > nat_thresh_ha)

    RU_lockin <- natlands

  } else if (scen$lockin == "nat_OR_prot"){

    RU_lockin <- TRUEorNA((BAU_lulc$nat_ha > nat_thresh_ha) | protected)

  } else {

    stop("Error: Unknown option for \"lockin\" parameter")

  }

  #### Construct planning unit masks ####

  BAU_cult <- BAU_lulc$ag_foot_ha > 0

  RW <- TRUEorNA(BAU_cult & !is.na(regions_rast))
  RR <- TRUEorNA(BAU_cult & !is.na(regions_rast))

  RR_worthy <- BAU_lulc$rest_foot_ha >= nat_thresh_ha

  RR_worthy <- RR_worthy & (BAU_lulc$nat_ha < nat_thresh_ha)

  RR <- TRUEorNA(RR * RR_worthy)

  ## Cultivate Uncultivated ##

  CU <- TRUEorNA(BAU_ret_area > 0)

  if(SGMA_scen == "PRE-SGMA"){
    stop("Current workflow not confirmed to work for Pre-SGMA or CU option")
    CU[1] <- 1
  }

  ## RU: Restore [or protect] Uncultivated ##

  suff_existing_nat <- (BAU_lulc$nat_ha >= nat_thresh_ha)

  suff_nat_post_BAUrest <-  (BAU_lulc$rest_foot_ha >= nat_thresh_ha) &
                            (BAU_ret_area > 0)

  RU <- TRUEorNA(suff_existing_nat | suff_nat_post_BAUrest | protected)

  #### Assign costs to RU planning unit ####

  RU_cost_rast <- !is.na(RU)
  RU_cost_rast[ TRUEorNA(suff_existing_nat | protected)] <- keep_nat_cost

  if (scen$RU_approach=="quantile"){
    stop("Code needs a few modifications to work with a basin-wide quantile")

    temp_ecdf <- ecdf(ag_obj[])
    rest_cost <- quantile(temp_ecdf, scen$RU_cost_param)

  } else if (scen$RU_approach == "frac"){

    ag_obj_tr <- ag_obj # t[emp] r[aster]

    stopifnot(!any(ag_obj[BAU_lulc$ag_foot_ha>0][
      !is.na(ag_obj[BAU_lulc$ag_foot_ha > 0])]==0))

    per_ha_ret <- ag_obj_tr / BAU_lulc$ag_foot_ha
    mins_by_zone <- as.data.frame(zonal(per_ha_ret, regions_rast, fun='min'))
    stopifnot(all(!is.na(mins_by_zone)))
    stopifnot(all(mins_by_zone > 0))

    min_returns_br <- subs(regions_rast, mins_by_zone, by = "zone", which = 2)

    rest_cost_per_ha_br <- scen$RU_cost_param * min_returns_br

    ICA_rows <- which(ICA_ret_df$SGMA_scen == SGMA_scen &
                        ICA_ret_df$res == active_res &
                        ICA_ret_df$ds_scen_id == ds_scen_id)

    ICA_ret_df_sub <- ICA_ret_df[ ICA_rows, ]

    ICA_ret_rast <- subs(regions_rast,
                         ICA_ret_df_sub[ , c("region", "ICA_ret_per_ha")])

    bw_ICA_ret <- BAU_lulc$ICA_ha * ICA_ret_rast # bw = basin wide

    bw_ICA_ret_tot <- cellStats(bw_ICA_ret, sum)
    bw_ICA_ha <- cellStats(BAU_lulc$ICA_ha, sum)
    bw_ICA_mean <- bw_ICA_ret_tot / bw_ICA_ha

    rest_cost_per_ha <- (scen$mean_wt * scen$RU_cost_param * bw_ICA_mean) +
                        ((1 - scen$mean_wt) * rest_cost_per_ha_br)

    stopifnot(!any((rest_cost_per_ha > min_returns_br)[], na.rm=TRUE))

  } else {

    stop(paste("Approach to assigning cost for \"Restore Uncultivated\" is",
               "not recognized."))

  }

  RU_BAU_cost_rast <- rest_cost_per_ha * BAU_ret_area

  RU_cost_rast[ BAU_ret_area > 0] <- RU_BAU_cost_rast[ BAU_ret_area > 0]

  RU_pu <- RU_cost_rast * RU

  cat("Note, GWR part.\n")

  CI_row <- which(CI_df$res==1080 & CI_df$SGMA_scen==SGMA_scen & CI_df$ds_scen_id==ds_scen_id)
  CI_df_sub <- CI_df[CI_row, c("region", "CI")]
  CI_by_reg_rast <- subs(regions_rast, CI_df_sub, by="region", which = "CI")
  max_CI <- 1 - GWRI_days/365

  wr_dist_by_aw <- exp_wr_1080 * (wat_obj_base+1) -1
  wr_dist_by_aw[RU_lockin] <- NA

  irrigated_area_for_mar <- BAU_lulc_base$ag_foot_ha
  mar_capacity_priority <- perco_rate * wet_days * irrigated_area_for_mar * acres_per_ha
  # Apply the suitability mask before allocating each region’s floodwater.
  mar_capacity_priority[site_excluded > 0] <- NA
  mar_capacity_priority[SAGBI_DPR<35] <- NA
  mar_capacity_priority[GWdepth<6] <- NA
  mar_capacity_priority[irrigated_area_for_mar <= 0] <- NA
  mar_capacity_priority[mar_capacity_priority <= 0] <- NA
  mar_capacity_priority[is.na(mar_capacity_priority)] <- 0
  mar_capacity_priority[is.na(regions_rast)] <- NA

  wafr_priority_index <- wr_dist_by_aw * mar_capacity_priority
  wafr_priority_index[mar_capacity_priority <= 0] <- 0
  wafr_priority_index[is.na(wafr_priority_index) & !is.na(regions_rast)] <- 0
  wafr_priority_index[is.na(regions_rast)] <- NA

  zero_priority_regions <- as.data.frame(zonal(wafr_priority_index, regions_rast, fun='sum', na.rm=TRUE))
  zero_priority_regions <- zero_priority_regions$zone[
    is.na(zero_priority_regions$sum) | zero_priority_regions$sum <= 0
  ]
  if (length(zero_priority_regions) > 0){
    warning(paste("No positive MAR-capacity WAFR priority in regions:",
                  paste(zero_priority_regions, collapse=", ")))
  }

  wr_sum_by_reg <- zonal(wafr_priority_index, regions_rast, fun='sum', na.rm=TRUE)
  wr_sum_by_reg <- as.data.frame(wr_sum_by_reg)
  wr_sum_by_reg <- subs(regions_rast, wr_sum_by_reg, by="zone", which=2)
  prio_wr_by_reg <- wafr_priority_index/wr_sum_by_reg
  prio_wr_by_reg[is.na(prio_wr_by_reg) & !is.na(regions_rast)] <- 0

  LS_by_reg_rast <- raster(paste0(inputs_ready_dir, "/sw_local_by_reg_rast_1080.tif"))
  IS_by_reg_rast <- raster(paste0(inputs_ready_dir, "/sw_imported_by_reg_rast_1080.tif"))
  GW_by_pixel_rast <- raster(paste0(inputs_ready_dir, "/gw_percent_by_reg_rast_1080.tif"))

  sw_supply_change <- as.numeric(sw_supply_change)
  LS_by_reg_rast <- LS_by_reg_rast * sw_supply_change
  IS_by_reg_rast <- IS_by_reg_rast * sw_supply_change

  LS_dist_by_pixel <- LS_by_reg_rast * prio_wr_by_reg
  IS_dist_by_pixel <- IS_by_reg_rast * prio_wr_by_reg
  SS_dist_by_pixel <- LS_dist_by_pixel + IS_dist_by_pixel
  WAFR_dist_by_pixel <- SS_dist_by_pixel
  flood_dist_by_pixel <- NULL
  flood_only_WAFR <- scen$WAFR_source %in% c("flood_min", "flood_max", "flood_med")

  if (scen$WAFR_source == "trade"){
    trade_by_reg_rast <- raster(paste0(inputs_ready_dir, "/sw_trade_by_reg_rast_", active_res, ".tif"))
    trade_dist_by_pixel <- trade_by_reg_rast * prio_wr_by_reg
    SS_dist_by_pixel <- SS_dist_by_pixel + trade_dist_by_pixel
    WAFR_dist_by_pixel <- SS_dist_by_pixel
  }

  if (scen$WAFR_source == "flood_min"){
    fw_min_by_reg_rast <- raster(paste0(inputs_ready_dir, "/fw_min_by_reg_rast_", active_res, ".tif"))
    fw_min_dist_by_pixel <- fw_min_by_reg_rast * prio_wr_by_reg
    flood_dist_by_pixel <- fw_min_dist_by_pixel
  }
  if (scen$WAFR_source == "flood_max"){
    fw_max_by_reg_rast <- raster(paste0(inputs_ready_dir, "/fw_max_by_reg_rast_", active_res, ".tif"))
    fw_max_dist_by_pixel <- fw_max_by_reg_rast * prio_wr_by_reg
    flood_dist_by_pixel <- fw_max_dist_by_pixel
  }
  if (scen$WAFR_source == "flood_med"){
    fw_med_by_reg_rast <- raster(paste0(inputs_ready_dir, "/fw_med_by_reg_rast_", active_res, ".tif"))
    fw_med_dist_by_pixel <- fw_med_by_reg_rast * prio_wr_by_reg
    flood_dist_by_pixel <- fw_med_dist_by_pixel
  }
  if (flood_only_WAFR) {
    if (is.null(flood_dist_by_pixel)) {
      stop("Flood WAFR source was requested but no flood raster was loaded.")
    }
    WAFR_dist_by_pixel <- flood_dist_by_pixel
  }
  surf_wat_demand <- wat_obj * (1 - GW_by_pixel_rast)
  surf_wat_demand_base <- wat_obj_base * (1 - GW_by_pixel_rast)

  sw_dem_base_ret <- surf_wat_demand_base * RA_ret
  SS_dist_ret <- SS_dist_by_pixel * RA_ret
  SS_dist_cult <- SS_dist_by_pixel
  SS_dist_cult[SS_dist_ret>0] <- SS_dist_cult[SS_dist_ret>0] - SS_dist_ret[SS_dist_ret>0]

  ## GWRU: Groundwater Recharge on Uncultivated ##
  if ("GWRU" %in% z_names){
    print("Preparing inputs for WIBS...")
    GWRU <- RU
    GWRU[RU_lockin>0] <- NA
    GWRU[SAGBI_DPR<35 | SAGBI_DPR>85] <- NA
    GWRU[GWdepth<6] <- NA
    GWRU[site_excluded > 0] <- NA

    GWRU_vol_max = perco_rate * GWRU_days * BAU_ret_area * acres_per_ha  # acre-feet
    GWRU_vol_max[is.na(GWRU)] <- NA
    if (flood_only_WAFR) {
      GWRU_ASWAR_pot <- flood_dist_by_pixel
      GWRU_ASWAR_pot[is.na(GWRU)] <- NA
    } else {
      GWRU_ASWAR_pot <- SS_dist_ret
      GWRU_ASWAR_pot[is.na(GWRU)] <- NA
      GWRU_ASWAR_pot[SS_dist_ret>sw_dem_base_ret] <- sw_dem_base_ret[SS_dist_ret>sw_dem_base_ret]
    }
    GWRU_ASWAR_pot[is.na(GWRU)] <- NA

    GWRU_ASWAR_cap <- GWRU_ASWAR_pot
    GWRU_ASWAR_cap[GWRU_ASWAR_pot>GWRU_vol_max] <- GWRU_vol_max[GWRU_ASWAR_pot>GWRU_vol_max]
    GWRU_ASWAR_cap[is.na(GWRU)] <- NA

    GWRU_ASWAR_rep <- GWRU_ASWAR_cap*(1-GWRU_loss_rate)
    GWRU_ASWAR_share <- GWRU_ASWAR_rep / GWRU_ASWAR_pot
    GWRU_ASWAR_share <- GWRU_ASWAR_share + delta_ASWAR_share
    GWRU_ASWAR_share[GWRU_ASWAR_share>max_ASWAR_share] <- max_ASWAR_share
    GWRU_ASWAR_rep <- GWRU_ASWAR_share * GWRU_ASWAR_pot

    GWRU[is.na(GWRU_ASWAR_rep)] <- NA
    GWRU[GWRU_ASWAR_rep<FASWAR_threshold] <- NA        # ASWAR is small
    GWRU_ASWAR_rep[is.na(GWRU)] <- NA

    GWRU_cost_rast <- RU_BAU_cost_rast+WIB_level_cost*GWRU_ASWAR_rep*unit_cost_cha_GWRU
    GWRU_pu <- GWRU_cost_rast * GWRU
    GWRU_level_cost <- GWRU_cost_rast/GWRU_ASWAR_rep * GWRU

    GWRU_vol_bysub <- GWRU_ASWAR_rep
    for (i in 1:length(region_inds)){
      new_layer <- GWRU_ASWAR_rep
      new_layer[] <- NA
      new_layer[regions_rast == region_inds[i]] <-
        GWRU_ASWAR_rep[regions_rast == region_inds[i]]
      GWRU_vol_bysub <- stack(GWRU_vol_bysub, new_layer)
    }
    GWRU_vol_bysub <- GWRU_vol_bysub[[-1]]
    names(GWRU_vol_bysub) <- wat_obj_bysub_names
  }

  ## GWRI: Groundwater Recharge on ICA ##
  if ("GWRI" %in% z_names){
    print("Preparing inputs for OFRC...")
    GWRI <- TRUEorNA(BAU_lulc$ICA_ha > 0 & !is.na(regions_rast))
    GWRI[SAGBI_DPR<35] <- NA
    GWRI[GWdepth<6] <- NA
    GWRI[site_excluded > 0] <- NA
    GWRI[CI_by_reg_rast>max_CI] <- NA

    GWRI_vol_max = perco_rate * GWRI_days * BAU_lulc$ICA_ha * acres_per_ha
    GWRI_vol_max[is.na(GWRI)] <- NA

    if (flood_only_WAFR) {
      GWRI_ASWAR_pot <- flood_dist_by_pixel
      GWRI_ASWAR_pot[is.na(GWRI)] <- NA
    } else {
      GWRI_ASWAR_pot <- SS_dist_cult
      GWRI_ASWAR_pot[is.na(GWRI)] <- NA
      GWRI_ASWAR_pot[SS_dist_cult<surf_wat_demand] <- surf_wat_demand[SS_dist_cult<surf_wat_demand]
      GWRI_ASWAR_pot <- GWRI_ASWAR_pot-surf_wat_demand
    }
    GWRI_ASWAR_pot[is.na(GWRI)] <- NA

    GWRI_ASWAR_cap <- GWRI_ASWAR_pot
    GWRI_ASWAR_cap[GWRI_ASWAR_pot>GWRI_vol_max] <- GWRI_vol_max[GWRI_ASWAR_pot>GWRI_vol_max]
    GWRI_ASWAR_cap[is.na(GWRI)] <- NA

    GWRI_ASWAR_rep <- GWRI_ASWAR_cap*(1-GWRI_loss_rate)
    GWRI_ASWAR_share <- GWRI_ASWAR_rep / GWRI_ASWAR_pot
    GWRI_ASWAR_share <- GWRI_ASWAR_share + delta_ASWAR_share
    GWRI_ASWAR_share[GWRI_ASWAR_share>max_ASWAR_share] <- max_ASWAR_share
    GWRI_ASWAR_rep <- GWRI_ASWAR_share * GWRI_ASWAR_pot

    GWRI[is.na(GWRI_ASWAR_rep)] <- NA
    GWRI[GWRI_ASWAR_rep<FASWAR_threshold] <- NA        # ASWAR is small
    GWRI_ASWAR_rep[is.na(GWRI)] <- NA

    ### Assign costs to GWR planning unit ####
    GWRI_cost_rast <- OFR_level_cost*GWRI_ASWAR_rep*unit_cost_cha_GWRI
    GWRI_pu <- GWRI_cost_rast * GWRI

    GWRI_level_cost <- GWRI_cost_rast/GWRI_ASWAR_rep * GWRI

    GWRI_vol_bysub <- GWRI_ASWAR_rep
    for (i in 1:length(region_inds)){
      new_layer <- GWRI_ASWAR_rep
      new_layer[] <- NA
      new_layer[regions_rast == region_inds[i]] <-
        GWRI_ASWAR_rep[regions_rast == region_inds[i]]
      GWRI_vol_bysub <- stack(GWRI_vol_bysub, new_layer)
    }
    GWRI_vol_bysub <- GWRI_vol_bysub[[-1]]
    names(GWRI_vol_bysub) <- wat_obj_bysub_names
  }

  ### RR+GWRU ###
  if ("RRGWRU" %in% z_names){
    print("Preparing inputs for WIBC...")
    RRGWRU <- RR
    RRGWRU[SAGBI_DPR<35 | SAGBI_DPR>85] <- NA
    RRGWRU[GWdepth<6] <- NA
    RRGWRU[site_excluded > 0] <- NA

    RRGWRU_vol_max <- perco_rate * GWRU_days * BAU_lulc$ag_foot_ha * acres_per_ha  # the entire pixel including ICA and perenial
    RRGWRU_vol_max[is.na(RRGWRU)] <- NA

    if (flood_only_WAFR) {
      RRGWRU_ASWAR_pot <- flood_dist_by_pixel
      RRGWRU_ASWAR_pot[is.na(RRGWRU)] <- NA
    } else {
      RRGWRU_ASWAR_pot <- SS_dist_cult
      RRGWRU_ASWAR_pot[is.na(RRGWRU)] <- NA
      RRGWRU_ASWAR_pot[SS_dist_cult > surf_wat_demand] <- surf_wat_demand[SS_dist_cult > surf_wat_demand]
    }
    RRGWRU_ASWAR_pot[is.na(RRGWRU)] <- NA

    RRGWRU_ASWAR_cap <- RRGWRU_ASWAR_pot
    RRGWRU_ASWAR_cap[RRGWRU_ASWAR_pot > RRGWRU_vol_max] <- RRGWRU_vol_max[RRGWRU_ASWAR_pot > RRGWRU_vol_max]
    RRGWRU_ASWAR_cap[is.na(RRGWRU)] <- NA

    RRGWRU_ASWAR_rep <- RRGWRU_ASWAR_cap*(1-GWRU_loss_rate)
    RRGWRU_ASWAR_share <- RRGWRU_ASWAR_rep / RRGWRU_ASWAR_pot
    RRGWRU_ASWAR_share <- RRGWRU_ASWAR_share + delta_ASWAR_share
    RRGWRU_ASWAR_share[RRGWRU_ASWAR_share>max_ASWAR_share] <- max_ASWAR_share
    RRGWRU_ASWAR_rep <- RRGWRU_ASWAR_share * RRGWRU_ASWAR_pot

    RRGWRU[is.na(RRGWRU_ASWAR_rep)] <- NA
    RRGWRU[RRGWRU_ASWAR_rep < FASWAR_threshold] <- NA
    RRGWRU_ASWAR_rep[is.na(RRGWRU)] <- NA

    RRGWRU_gw_cha <- wat_obj * GW_by_pixel_rast + RRGWRU_ASWAR_rep
    RRGWRU_gw_cha[is.na(RRGWRU)] <- NA

    # Land conversion and infiltration basin costs are charged on the selected land.
    RRGWRU_cost_rast <- (
      ag_obj*RRGWRU +
      WIB_level_cost*RRGWRU_ASWAR_rep*unit_cost_cha_GWRU
    )
    RRGWRU_pu <- RRGWRU_cost_rast * RRGWRU
    RRGWRU_level_cost <- RRGWRU_cost_rast /
      RRGWRU_ASWAR_rep * RRGWRU

    RRGWRU_gw_cha_bysub <- RRGWRU_gw_cha
    for (i in 1:length(region_inds)){
      new_layer <- RRGWRU_gw_cha
      new_layer[] <- NA
      new_layer[regions_rast == region_inds[i]] <-
        RRGWRU_gw_cha[regions_rast == region_inds[i]]
      RRGWRU_gw_cha_bysub <- stack(RRGWRU_gw_cha_bysub, new_layer)
    }
    RRGWRU_gw_cha_bysub <- RRGWRU_gw_cha_bysub[[-1]]
    names(RRGWRU_gw_cha_bysub) <- wat_obj_bysub_names
  }

  ### CU+GWRI ###
  if ("CUGWRI" %in% z_names){
    print("Preparing inputs for OFRS...")
    CUGWRI <- CU
    CUGWRI[GWdepth<6] <- NA
    CUGWRI[site_excluded > 0] <- NA
    CUGWRI[SAGBI_DPR<35] <- NA
    CUGWRI[CI_by_reg_rast>max_CI] <- NA

    CUGWRI_vol_max <- perco_rate * GWRI_days * BAU_ret_area * acres_per_ha
    CUGWRI_vol_max[is.na(CUGWRI)] <- NA

    if (flood_only_WAFR) {
      CUGWRI_ASWAR_pot <- flood_dist_by_pixel
      CUGWRI_ASWAR_pot[is.na(CUGWRI)] <- NA
    } else {
      CUGWRI_ASWAR_pot <- SS_dist_ret
      CUGWRI_ASWAR_pot[is.na(CUGWRI)] <- NA
      CUGWRI_ASWAR_pot[CUGWRI_ASWAR_pot<sw_dem_base_ret] <- sw_dem_base_ret[CUGWRI_ASWAR_pot<sw_dem_base_ret]
      CUGWRI_ASWAR_pot <- CUGWRI_ASWAR_pot-sw_dem_base_ret   # excllude some pixels
    }
    CUGWRI_ASWAR_pot[is.na(CUGWRI)] <- NA

    CUGWRI_ASWAR_cap <- CUGWRI_ASWAR_pot
    CUGWRI_ASWAR_cap[CUGWRI_ASWAR_pot>CUGWRI_vol_max] <- CUGWRI_vol_max[CUGWRI_ASWAR_pot>CUGWRI_vol_max]
    CUGWRI_ASWAR_cap[is.na(CUGWRI)] <- NA

    CUGWRI_ASWAR_rep <- CUGWRI_ASWAR_cap*(1-GWRI_loss_rate)
    CUGWRI_ASWAR_share <- CUGWRI_ASWAR_rep / CUGWRI_ASWAR_pot   # if CUGWRI_ASWAR_pot=0 -> NA -> exlcude
    CUGWRI_ASWAR_share <- CUGWRI_ASWAR_share + delta_ASWAR_share
    CUGWRI_ASWAR_share[CUGWRI_ASWAR_share>max_ASWAR_share] <- max_ASWAR_share
    CUGWRI_ASWAR_rep <- CUGWRI_ASWAR_share * CUGWRI_ASWAR_pot

    CUGWRI[is.na(CUGWRI_ASWAR_rep)] <- NA
    CUGWRI[CUGWRI_ASWAR_rep < FASWAR_threshold] <- NA
    CUGWRI_ASWAR_rep[is.na(CUGWRI)] <- NA

    ### CUGWRI gw change ###
    CUGWRI_gw_cha <- - wat_obj_base*GW_by_pixel_rast*RA_ret + CUGWRI_ASWAR_rep
    CUGWRI_gw_cha[is.na(CUGWRI)] <- NA

    CUGWRI_cost_rast <- (
      -CU_cost_rate*ag_obj_base*CUGWRI*RA_ret +
      OFR_level_cost*CUGWRI_ASWAR_rep*unit_cost_cha_GWRI
    )
    CUGWRI_pu <- CUGWRI_cost_rast * CUGWRI
    CUGWRI_level_cost <- CUGWRI_cost_rast /
      CUGWRI_ASWAR_rep * CUGWRI

    CUGWRI_gw_cha_bysub <- CUGWRI_gw_cha
    for (i in 1:length(region_inds)){
      new_layer <- CUGWRI_gw_cha
      new_layer[] <- NA
      new_layer[regions_rast == region_inds[i]] <-
        CUGWRI_gw_cha[regions_rast == region_inds[i]]
      CUGWRI_gw_cha_bysub <- stack(CUGWRI_gw_cha_bysub, new_layer)
    }
    CUGWRI_gw_cha_bysub <- CUGWRI_gw_cha_bysub[[-1]]
    names(CUGWRI_gw_cha_bysub) <- wat_obj_bysub_names
  }

  #### Now, finally assign planning units #####

  print("Preparing inputs for optimization...")
  pu_redone <- stack(ag_obj*RR,                         # ARRH
                     RU_pu,                            # RSLH
                     -CU_cost_rate*ag_obj_base*CU*RA_ret, # CSLA
                     ag_obj*RW)                        # ARCW

  for (action in gwr_actions){
    pu_redone <- stack(pu_redone, get(paste0(action, "_pu")))
  }
  names(pu_redone) <- z_names

  at_least_one_spec <- TRUEorNA(sum(sdm_stack_bin > 0))

  for (rest_action in rest_actions){
    if (rest_action != "RU"){
      pu_redone[[rest_action]][ is.na(at_least_one_spec)] <- NA
    }
  }

  not_RU_lockin <- is.na(RU_lockin) | !RU_lockin
  stopifnot(all(!is.na(not_RU_lockin[])))
  pu_redone[["RU"]][TRUEorNA(is.na(at_least_one_spec) & not_RU_lockin)] <- NA

  for (action in z_names){
    get_name <- get(paste0(action, "_lockin"))
    get_name[is.na(pu_redone[[action]])] <- NA
  }

  locked_in <- stack(RR_lockin, RU_lockin, CU_lockin, RW_lockin)
  for (action in gwr_actions){
    locked_in <- stack(locked_in, get(paste0(action, "_lockin")))
  }
  names(locked_in) <- names(pu_redone)

  writeRaster(pu_redone, file = paste0(raster_result_dir, "/pu_redone_stack_", scen$scen_id, "_", file_ind, ".tif"), overwrite=TRUE)

  #### Create features and zones ####

  sdm_stack_bin <- (BAU_lulc$rest_foot_ha - BAU_lulc$nat_ha) * sdm_stack_bin
  sdm_stack_bin[protected] <- 0

  names(sdm_stack_bin) <- sdm_names_bin

  if(scen$agg_hab_target > 0){
    warning("Code not QA'd for agg_hab_target > 0, use at own risk.")
  }

  agg_hab <-  (BAU_lulc$rest_foot_ha - BAU_lulc$nat_ha) * agg_hab

  agg_area <- (BAU_lulc$rest_foot_ha - BAU_lulc$nat_ha)

  basin_features <- stack(sdm_stack_bin, agg_hab, agg_area, wat_obj, ag_obj)
  names(basin_features) <- c(names(sdm_stack_bin),
                             "agg_hab", "agg_area", "wat_obj", "ag_obj")

  #### Feature layers for region-specific targets ####

  wat_obj_bysub <- wat_obj
  wat_obj_base_bysub <- wat_obj_base

  for (i in 1:length(region_inds)){

    new_layer <- wat_obj
    new_layer[] <- NA
    new_layer[regions_rast == region_inds[i]] <-
      wat_obj[regions_rast == region_inds[i]]

    wat_obj_bysub <- stack(wat_obj_bysub, new_layer)

  }

  for (i in 1:length(region_inds)){

    new_layer <- wat_obj_base
    new_layer[] <- NA
    new_layer[regions_rast == region_inds[i]] <-
      wat_obj_base[regions_rast == region_inds[i]]

    wat_obj_base_bysub <- stack(wat_obj_base_bysub, new_layer)

  }

  wat_obj_bysub <- wat_obj_bysub[[-1]]
  wat_obj_base_bysub <- wat_obj_base_bysub[[-1]]

  names(wat_obj_bysub) <- wat_obj_bysub_names
  names(wat_obj_base_bysub) <- wat_obj_bysub_names

  feat_names_full <- c(sdm_names_bin,
                       "agg_hab",
                       "agg_area", "wat_obj", "ag_obj",
                       wat_obj_bysub_names)

  all_features <- stack(basin_features, wat_obj_bysub)  # not contain new feature, but it is not used
  names(all_features) <- feat_names_full

  #### Make zones object ####

  print("Make zones object")
  RR_gw_cha <- wat_obj*GW_by_pixel_rast*RR
  CU_gw_cha <- - wat_obj_base*GW_by_pixel_rast*CU*RA_ret
  RW_gw_cha <- wat_obj*GW_by_pixel_rast*RW

  RR_zones <- stack(all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                               RR_gw_cha, -1*ag_obj*RR, 1*wat_obj_bysub*GW_by_pixel_rast*RR)
  RU_zones <- stack(all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                               0*wat_obj*GW_by_pixel_rast, 0*ag_obj, 0*wat_obj_bysub*GW_by_pixel_rast)
  CU_zones <- stack(0*all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                               CU_gw_cha, CU_cost_rate*ag_obj_base*CU*RA_ret, -1*wat_obj_base_bysub*GW_by_pixel_rast*CU*RA_ret)
  RW_zones <- stack(0*all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                               RW_gw_cha, -1*ag_obj*RW, 1*wat_obj_bysub*GW_by_pixel_rast*RW)
  if ("GWRU" %in% z_names){
    GWRU_gw_cha <- GWRU_ASWAR_rep
    GWRU_zones <- stack(all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                               GWRU_gw_cha, 0*ag_obj, 1*GWRU_vol_bysub)
  }
  if ("GWRI" %in% z_names){
    GWRI_gw_cha <- GWRI_ASWAR_rep
    GWRI_zones <- stack(0*all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                                 GWRI_gw_cha, 0*ag_obj, 1*GWRI_vol_bysub)
  }
  if ("RRGWRU" %in% z_names){
    RRGWRU_zones <- stack(all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                                 RRGWRU_gw_cha, -1*ag_obj*RRGWRU, 1*RRGWRU_gw_cha_bysub)
  }
  if ("CUGWRI" %in% z_names){
    CUGWRI_zones <- stack(0*all_features[[c(names(sdm_stack_bin), "agg_hab", "agg_area")]],
                                 CUGWRI_gw_cha, CU_cost_rate*ag_obj_base*CUGWRI*RA_ret, 1*CUGWRI_gw_cha_bysub)
  }
  zones_list <- list(feature_names=names(all_features), zone_names=z_names)
  for (action in z_names){
    zones_list <- append(zones_list, get(paste0(action, "_zones")))
  }
  z_full <- do.call(zones, zones_list)

  gw_cha <- stack(RR_gw_cha, CU_gw_cha, RW_gw_cha)
  for (gwr_action in gwr_actions){
    gw_cha <- stack(gw_cha, get(paste0(gwr_action, "_gw_cha")))
  }
  names(gw_cha) <- wat_actions
  writeRaster(gw_cha, file=paste0(raster_result_dir,"/GW_cha_",scen$scen_id, "_",file_ind,".tif"), overwrite=TRUE)

  #### Set targets ####

  fft <- names(sdm_stack_bin) #"f[eatures] f[or] t[argets]" (just shorter call)

  HQ_targs <- scen[1, c("HQ_hab_targ_DI",
                        "HQ_hab_targ_GS",
                        "HQ_hab_targ_MC",
                        "HQ_hab_targ_VMM",
                        "HQ_hab_targ_DNN")]

  stopifnot(all(sapply(HQ_targs, is.numeric)))

  HQ_targs <- as.numeric(HQ_targs)

  t_indiv_habs <- tibble::tibble(feature = fft,
                                 zone = list(rest_actions)[rep(1,length(fft))],
                                 target = HQ_targs,
                                 type = rep("absolute", length(fft)))

  t_agg_hab <- tibble::tibble(feature = "agg_hab",
                              zone = list(rest_actions),
                              target = scen$agg_hab_targ,
                              type = "absolute")

  ## Target objects for water objectives ##

  wat_budg_reg <- read.csv(paste0(param_files_dir, "/", scen$wat_budg_reg))
  stopifnot(all(wat_budg_reg$region == region_inds))
  stopifnot(all(wat_budg_reg$deficit >= 0)) # will also fail on missing.

  basin_refuge_water_gap <- scen$WFR_bas_targ

  t_wat_obj_desert <- tibble::tibble(feature = "wat_obj",
                                     zone = list(wat_actions),
                                     target = 0, # basically "assume no worse"
                                     type = "absolute")

  t_wat_obj_refuges <- tibble::tibble(feature = "wat_obj",
                                      zone = list(wat_actions),
                                      target = basin_refuge_water_gap,
                                      type = "absolute")

  t_wat_subbs_reftarg <- tibble::tibble(feature = wat_obj_bysub_names,
                                        zone = list(wat_actions),
                                        target = wat_budg_reg$deficit,
                                        type = "absolute")

  t_wat_subbs_nooffsets <- tibble::tibble(feature = wat_obj_bysub_names,
                                          zone = list(wat_actions),
                                          target = 0, # no inc in reg water use
                                          type = "absolute")

  t_desert <- rbind(t_indiv_habs, t_agg_hab,
                    t_wat_obj_desert, t_wat_subbs_nooffsets)

  t_refuges <- rbind(t_indiv_habs, t_agg_hab,
                     t_wat_obj_refuges, t_wat_subbs_nooffsets)

  t_refuges_reg <- rbind(t_indiv_habs, t_agg_hab,
                         t_wat_obj_refuges, t_wat_subbs_reftarg)

  t_no_region_only_basin <- rbind(t_indiv_habs, t_agg_hab,
                         t_wat_obj_desert)

  #### Boundary penalty structures ####

  b_pen <- diag(length(z_names))
  colnames(b_pen) <- z_names
  rownames(b_pen) <- z_names

  for (action1 in rest_actions){
    for (action2 in rest_actions){
      b_pen[action1, action2] <- 1
    }
  }
  for (action1 in z_names){
    if (!(action1 %in% rest_actions)){
      b_pen[action1, action1] <- 0
    }
  }

  #### Create and solve problem ####

  writeRaster(WAFR_dist_by_pixel, file=paste0(raster_result_dir, "/allocated_flood_", scen_id, ".tif"), overwrite=TRUE)
  writeRaster(locked_in, file=paste0(raster_result_dir, "/locked_in_", scen_id, ".tif"), overwrite=TRUE)
  writeRaster(stack(GWRU_ASWAR_rep, GWRI_ASWAR_rep, RRGWRU_ASWAR_rep, CUGWRI_ASWAR_rep),
              file=paste0(raster_result_dir, "/mar_recharge_", scen_id, ".tif"), overwrite=TRUE)
  writeRaster(sdm_stack_bin, file=paste0(raster_result_dir, "/habitat_increment_", scen_id, ".tif"), overwrite=TRUE)

  p_common <- problem(pu_redone, z_full) %>%
    add_min_set_objective() %>%
    add_binary_decisions() %>%
    add_gurobi_solver(gap = scen$solver_gap, numeric_focus = TRUE, threads=5, time_limit=5*60) %>%
    add_locked_in_constraints(locked_in)

  if (scen$WFR_cons == "none"){ # then desert habitat only
    p_wwat <- p_common %>% add_manual_targets(t_desert)
  } else if (scen$WFR_cons == "basin") { # Implies constraint on water for refuges
    p_wwat <- p_common %>% add_manual_targets(t_refuges)
  } else if (scen$WFR_cons == "region"){
    p_wwat <- p_common %>% add_manual_targets(t_refuges_reg)
  } else if (scen$WFR_cons == "no_region"){
    p_wwat <- p_common %>% add_manual_targets(t_no_region_only_basin)
  } else{
    stop("Water constraint string not recognized")
  }

  if (scen$boundary_pen > 0){

    p_final <- p_wwat %>% add_boundary_penalties(penalty = scen$boundary_pen,
                                                  zones = b_pen)

  } else {

    message("Boundary penalty argument not > zero, building problem without it")
    p_final <- p_wwat

  }

  #### Solve problem ####
  message("Starting optimization")
  gc()
  soln <- solve(p_final, force = TRUE)
  gc()

  names(soln) <- z_names

  #### Display and write out solution ####
  optim_status_add <- data.frame(ds_scen=scen$scen_id, optim_status=attr(soln, "status"))
  optim_status <- rbind(optim_status, optim_status_add)
  if (attr(soln, "status")!="OPTIMAL"){
    warning(paste(scen$scen_id, ": not satisfy optimization gap"))
  }

  all_rest <- rast_OR(soln, rest_actions)
  new_rest_pix <- all_rest
  new_rest_pix[RU_lockin] <- 0

  new_rest_area <- new_rest_pix * (BAU_lulc$rest_foot_ha - BAU_lulc$nat_ha)
  tot_new_rest <- sum(new_rest_area[], na.rm=TRUE)

  ## Pixels selected for groundwater recharge ##
  all_gwr <- rast_OR(soln, gwr_actions)
  new_gwr_pix <- all_gwr
  new_gwr_pix[RU_lockin] <- 0

  new_gwr_vol <- BAU_ret_area
  new_gwr_vol[BAU_ret_area>0] <- 0
  for (gwr_action in gwr_actions){
    new_gwr_vol_add <- rast_OR(soln, gwr_action)*get(paste0(gwr_action, "_ASWAR_rep"))
    new_gwr_vol[new_gwr_vol_add>0] <- new_gwr_vol[new_gwr_vol_add>0]+new_gwr_vol_add[new_gwr_vol_add>0]
  }

  writeRaster(new_gwr_vol, file=paste0(raster_result_dir,"/gwr_vol_",
                                        scen$scen_id, "_",file_ind,".tif"),
              overwrite = TRUE)

  sum_gwr_vol <- cellStats(new_gwr_vol, sum)
  png(paste0(fig_result_dir,"/gwr_vol_", scen$scen_id, "_",file_ind,".png"), width=500, height=600)
  plot(new_gwr_vol,
       main=paste(scen_id, "Total GWR vol (af):", round(sum_gwr_vol, 2)), cex.main=1.3, cex.axis=1.3)
  plot(regions_poly, add=TRUE)
  dev.off()

  GWR_vol_bysub_add <- as.data.frame(zonal(new_gwr_vol, regions_rast, fun='sum', na.rm=TRUE))
  colnames(GWR_vol_bysub_add)[2] <- scen$scen_id
  stat_gwr_vol_bysub <- cbind(stat_gwr_vol_bysub, GWR_vol_bysub_add[scen$scen_id])

  sum_gw_cha <- BAU_ret_area
  sum_gw_cha[BAU_ret_area>0] <- 0
  for (wat_action in wat_actions){
    sum_gw_cha_add <- rast_OR(soln, wat_action) * get(paste0(wat_action, "_gw_cha"))
    sum_gw_cha[sum_gw_cha_add!=0 & !is.na(sum_gw_cha_add)] <- sum_gw_cha[sum_gw_cha_add!=0 & !is.na(sum_gw_cha_add)]+sum_gw_cha_add[sum_gw_cha_add!=0 & !is.na(sum_gw_cha_add)]
  }

  sum_sum_gw_cha <- cellStats(sum_gw_cha, sum)

  ## Pixels selected for new retirement ##
  all_ret <- rast_OR(soln, ret_actions)
  new_ret_pix <- all_ret
  new_ret_pix[RU_lockin] <- 0

  get_ag <- rast_OR(soln, get_ag_actions)
  new_ret_rast <- new_ret_pix * BAU_lulc$ag_foot_ha
  new_ret_area <- cellStats(new_ret_rast, sum)
  get_ag_rast <- get_ag * BAU_ret_area
  get_ag_area <- cellStats(get_ag_rast, sum)
  sum_BAU_area <- cellStats(BAU_ret_area, sum)
  net_ret_area <- sum_BAU_area + new_ret_area - get_ag_area
  net_ret_rast <- BAU_ret_area
  net_ret_rast[get_ag_rast>0] <- net_ret_rast[get_ag_rast>0]-get_ag_rast[get_ag_rast>0]
  net_ret_rast[new_ret_rast>0] <- net_ret_rast[new_ret_rast>0]+new_ret_rast[new_ret_rast>0]
  percent_back_ag <- get_ag_area / sum_BAU_area

  writeRaster(net_ret_rast, file=paste0(raster_result_dir,"/net_ret_rast_",
                                        scen$scen_id, "_",file_ind,".tif"),
              overwrite = TRUE)

  png(paste0(fig_result_dir,"/net_ret_", scen$scen_id, "_",file_ind,".png"), width=500, height=600)
  plot(net_ret_rast,
       main=paste(scen_id, "current retired land (ha):",round(net_ret_area, 2)), cex.main=1.3, cex.axis=1.3)
  plot(regions_poly, add=TRUE)
  dev.off()

  area_soln_add <- data.frame()
  gwr_area_soln <- 0
  for (action in z_names){
    if (action %in% ret_actions){
      area_action <- BAU_lulc$ag_foot_ha
    } else if (action == "GWRI"){
      area_action <- BAU_lulc$ICA_ha
    } else {
      area_action <- BAU_ret_area
    }
    area_soln <- rast_OR(soln, action) * area_action
    sum_area_soln <- cellStats(area_soln, sum)
    area_soln_add <- rbind(area_soln_add, sum_area_soln)
    if (action %in% gwr_actions){
      gwr_area_soln <- gwr_area_soln + sum_area_soln
    }
  }
  area_soln_add <- rbind(area_soln_add, gwr_area_soln)
  area_soln_add <- rbind(area_soln_add, net_ret_area)
  colnames(area_soln_add) <- scen$scen_id
  stat_land_use <- cbind(stat_land_use, area_soln_add)

  stat_land_loss_add <- data.frame(c(net_ret_area, new_ret_area, get_ag_area, sum_BAU_area, percent_back_ag))
  colnames(stat_land_loss_add) <- scen$scen_id
  stat_land_loss <- cbind(stat_land_loss, stat_land_loss_add)

  ## save cost ##
  stat_cost_add <- as.data.frame(eval_cost_summary(p_final, soln))
  colnames(stat_cost_add)[2] <- scen$scen_id
  stat_cost <- cbind(stat_cost, stat_cost_add[scen$scen_id])

  stat_feature <- as.data.frame(eval_feature_representation_summary(p_final, soln))
  write.csv(stat_feature,
              file = paste0(result_dir,'/stat_feature_', scen$scen_id,"_",file_ind,'.csv'), row.names=FALSE)

  stat_target <- as.data.frame(eval_target_coverage_summary(p_final, soln))
  stat_target <- stat_target[c('feature', 'met', 'absolute_target', 'absolute_held')]
  stat_target['met_percent'] <- stat_target['absolute_held'] / stat_target['absolute_target']
  stat_target[which(stat_target$absolute_target==0),'met_percent']<-NaN
  write.csv(stat_target,
              file = paste0(result_dir,'/stat_target_', scen$scen_id,"_",file_ind,'.csv'), row.names=FALSE)

  stat_ag_loss_row <- which(stat_feature$feature=='ag_obj')
  stat_ag_loss_add <- stat_feature[stat_ag_loss_row, ]['absolute_held']
  colnames(stat_ag_loss_add) <- scen$scen_id
  stat_ag_loss <- cbind(stat_ag_loss, stat_ag_loss_add)

  writeRaster(soln, file=paste0(raster_result_dir,"/soln_", scen$scen_id, "_",file_ind,".tif"),
              overwrite = TRUE)

  num_selected_units_add <- as.data.frame(eval_n_summary(p_final,soln))
  RU_withlockin_counts <- num_selected_units_add[which(num_selected_units_add$summary=='RU'), 'n']
  RU_withlockin <- data.frame('summary'='RU_withlockin', 'n'=RU_withlockin_counts)
  num_selected_units_add <- rbind(num_selected_units_add, RU_withlockin)
  RU_lockin_counts <- cellStats(TRUEorNA(RU_lockin), function(i, ...) sum(!is.na(i)))
  num_selected_units_add[which(num_selected_units_add$summary=='RU'), 'n'] <- RU_withlockin_counts - RU_lockin_counts
  colnames(num_selected_units_add)[2] <- scen$scen_id
  num_selected_units <- cbind(num_selected_units, num_selected_units_add[scen$scen_id])

  png(paste0(fig_result_dir,"/soln_plot_", scen$scen_id, "_",file_ind,".png"), width=1600, height=600*ceiling(length(z_names)/3))
  fun <- function() {
    plot(regions_poly, add = TRUE)
  }
  par(mar=c(2,2,2,2) + 0.1, oma=c(2,2,2,3))
  plot(soln, main=paste(scen_id, z_names, num_selected_units_add[1:nlayers(soln)+1, 2]), addfun=fun, cex.main=1.3, cex.axis=1.3, zlim=c(0,1))
  dev.off()

  rast_stat_inf_add <- data.frame(ds_scen = scen$scen_id, value_stat_term = c("min","max","mean","median"))
  for (action in gwr_actions){
    get_name_cost <- get(paste0(action, "_level_cost"))
    get_name_vol <- get(paste0(action, "_ASWAR_rep"))
    rast_stat_inf_addcol <- data.frame(c(cellStats(get_name_cost, min),cellStats(get_name_cost, max),
      cellStats(get_name_cost, mean),cellStats(get_name_cost, median)))
    colnames(rast_stat_inf_addcol) <- c(paste0(action, "_level_cost"))
    rast_stat_inf_add <- cbind(rast_stat_inf_add, rast_stat_inf_addcol)
    rast_stat_inf_addcol <- data.frame(c(cellStats(get_name_vol, min),cellStats(get_name_vol, max),
      cellStats(get_name_vol, mean),cellStats(get_name_vol, median)))
    colnames(rast_stat_inf_addcol) <- c(paste0(action, "_ASWAR_rep"))
    rast_stat_inf_add <- cbind(rast_stat_inf_add, rast_stat_inf_addcol)
  }
  rast_stat_inf <- rbind(rast_stat_inf, rast_stat_inf_add)

  # Account for irrigation water and recharge diversions separately.
  irrigation_surface_after_optim <- (
    cellStats(surf_wat_demand, sum) -
    cellStats(new_ret_pix*surf_wat_demand, sum) +
    cellStats(get_ag*RA_ret*surf_wat_demand_base, sum)
  )
  mar_source_water_after_optim <- 0
  for (action in gwr_actions) {
    loss_rate <- if (action %in% c("GWRU", "RRGWRU")) GWRU_loss_rate else GWRI_loss_rate
    mar_source_water_after_optim <- mar_source_water_after_optim +
      cellStats(rast_OR(soln, action)*get(paste0(action, "_ASWAR_rep")), sum)/(1-loss_rate)
  }
  sum_sw_supply <- cellStats(WAFR_dist_by_pixel, sum)
  sum_sw_use_after_optim <- irrigation_surface_after_optim + mar_source_water_after_optim
  mar_flood_budget_met <- mar_source_water_after_optim <=
    sum_sw_supply + 1e-8*max(1, sum_sw_supply)
  water_use_add <- data.frame(ds_scen=scen$scen_id,
    sum_gwr_rep_after_optim=sum_gwr_vol, sum_sw_supply=sum_sw_supply,
    sum_sw_use_after_optim=sum_sw_use_after_optim, sum_gw_cha=sum_sum_gw_cha,
    satisfy_contr_after_optim=mar_flood_budget_met,
    irrigation_surface_after_optim=irrigation_surface_after_optim,
    mar_source_water_after_optim=mar_source_water_after_optim)
  if (!mar_flood_budget_met) warning("Selected MAR source water exceeds the assigned floodwater budget")
  water_use <- rbind(water_use, water_use_add)

}

write.csv(optim_status, paste0(stat_result_dir,"/optim_status_",scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(rast_stat_inf, paste0(stat_result_dir,"/rast_stat_inf_",scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(water_use, paste0(stat_result_dir,"/water_use_",scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(stat_cost, file = paste0(stat_result_dir,'/stat_cost_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(stat_gwr_vol_bysub, file = paste0(stat_result_dir,'/stat_gwr_vol_bysub_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(stat_ag_loss, file = paste0(stat_result_dir,'/stat_ag_loss_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(stat_land_loss, file = paste0(stat_result_dir,'/stat_land_loss_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(stat_land_use, file = paste0(stat_result_dir,'/stat_land_use_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
write.csv(num_selected_units, file = paste0(stat_result_dir,'/num_selected_units_',scen$scen_id, "_", file_ind,".csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(result_dir, "R_sessionInfo.txt"))
