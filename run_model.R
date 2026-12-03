# Run the San Joaquin Valley land-use model from its prepared spatial inputs.
args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript run_model.R INPUT_DIR OUTPUT_DIR [all | SCENARIO_ID ...]"
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0)
}
if (length(args) < 2L) stop(usage, call. = FALSE)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo <- dirname(normalizePath(script))
param_files_dir <- file.path(repo, "config")
scen_df <- read.csv(file.path(param_files_dir, "scenarios.csv"), stringsAsFactors = FALSE)
optim_scens <- if (length(args) > 2L) args[-c(1L, 2L)] else c("s1270", "s1273")
if (identical(optim_scens, "all")) optim_scens <- scen_df$scen_id
if (anyDuplicated(optim_scens) || !all(optim_scens %in% scen_df$scen_id)) {
  stop("Choose distinct scenario IDs from config/scenarios.csv, or use all.", call. = FALSE)
}

inputs_ready_dir <- file.path(args[1], "inputs_preprocessed")
outs_dir <- file.path(args[1], "outputs")
if (!dir.exists(inputs_ready_dir) || !dir.exists(outs_dir)) {
  stop("INPUT_DIR must contain inputs_preprocessed/ and outputs/.", call. = FALSE)
}
result_dir <- args[2]
if (file.exists(result_dir)) stop("Choose a new OUTPUT_DIR for this run.", call. = FALSE)

library(raster)
library(rgdal)
library(prioritizr)
library(dplyr)
if (!requireNamespace("gurobi", quietly = TRUE)) stop("Install the Gurobi R interface.")
rgdal::setCPLConfigOption("GDAL_PAM_ENABLED", "FALSE")
source(file.path(repo, "model", "model_inputs.R"))

file_ind <- "GWR5"
fig_result_dir <- file.path(result_dir, "figure")
raster_result_dir <- file.path(result_dir, "raster")
stat_result_dir <- file.path(result_dir, "stat")
if (!dir.create(result_dir, recursive = TRUE)) stop("Could not create OUTPUT_DIR.")
for (path in c(fig_result_dir, raster_result_dir, stat_result_dir)) {
  if (!dir.create(path)) stop("Could not create output directory: ", path)
}
source(file.path(repo, "model", "optimize.R"))
