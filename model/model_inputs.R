# Variables used by the spatial optimization.
active_res <- 1080
acres_per_ha <- 2.47105
lass_names <- c("ICA_ha", "pnl_ha", "nat_ha", "ag_foot_ha", "rest_foot_ha",
                "any_ag", "any_nat", "maj_nat")
z_names <- c("RR", "RU", "CU", "RW", "GWRU", "GWRI", "RRGWRU", "CUGWRI")
sdm_names <- c("grad_DI", "grad_GS", "grad_MC", "grad_VMM", "grad_DNN")

ICA_ret_df <- read.csv(paste0(inputs_ready_dir, "/ICA_ret_per_ha_by_scen.csv"))

regions_poly <- readOGR(dsn = 
                        file.path(inputs_ready_dir, 
                                  paste0("regions_", active_res, "_poly")), 
                      layer = paste0("regions_", active_res, "_poly"))

# Regions indexed in raster format for constraints and summaries:
regions_rast <- raster(paste0(inputs_ready_dir, 
                            "/regions_rast_", active_res, ".tif"))
region_inds <- sort(unique(regions_rast))
if (!isTRUE(all.equal(region_inds, 1:10))) {
  stop("The model expects region IDs 1 through 10.")
}

# Existing protected areas:
protected <- raster(paste0(inputs_ready_dir, 
                         "/protected_bin_", active_res, ".tif"))

### soil environment ###
# estimate percolation rate based on SAGBI deep percolation value: linear regression
SAGBI <- raster(paste0(inputs_ready_dir, 
                                "/SAGBI_", active_res, ".tif"))
SAGBI_DPR <- raster(paste0(inputs_ready_dir, "/SAGBI_DPR_", active_res, ".tif"))
DPR_intercept <- -0.08646469
DPR_slope <- 0.002659
perco_rate <- DPR_slope * SAGBI_DPR + DPR_intercept
perco_rate[perco_rate<0] <- NA
# calculate mean of percolation rate for each region
perco_rate_by_reg <- zonal(perco_rate, regions_rast, "mean")
# mean across SJV
perco_rate_mean <- cellStats(perco_rate, "mean")

GWdepth <- raster(paste0(inputs_ready_dir, "/GWdepth_", active_res, ".tif"))

### CI ###
CI_df <- read.csv(paste0(inputs_ready_dir, "/cropping_intensity_by_scen.csv"))

exp_wr_1080 <- raster(paste0(inputs_ready_dir, "/wat_surf_wr_exp_1080.tif"))
site_excluded <- raster(file.path(inputs_ready_dir, "site_excluded_1080.tif"))
stopifnot(compareRaster(site_excluded, regions_rast, stopiffalse = FALSE))

# Raster logic used for action eligibility and regional summaries.
TRUEorNA <- function(x) {
  x[x == 0] <- NA
  x[!is.na(x)] <- TRUE
  x
}

rast_OR <- function(rstack, layer_names = 1) {
  combined <- rstack[[1]]
  combined[] <- NA
  for (layer in layer_names) {
    combined <- combined | rstack[[layer]]
  }
  combined
}
