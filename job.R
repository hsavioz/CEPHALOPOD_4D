#' ============================= MASTER SCRIPT =================================
#' For the first chapter of my doctoral thesis
#' H. Savioz, 2026
#' =============================================================================

# --- 0. Start up and load functions
rm(list=ls())
closeAllConnections()
start_time <- Sys.time()
timestamp <- format(start_time, "%Y-%m-%d-%H-%M")
target_dir <- "/net/sea/work/hsavioz/phd/cephalopod/input/TARGETS/"
setwd("/net/sea/work/hsavioz/phd/cephalopod/CEPHALOPOD_4D")
source(file = "./code/00_config.R")

dataset_name <- "MEMENTO_2026-12-09" # "MEMENTO_2026-12-09", "MEMENTO_2026-07-31", "Yang2020" 
target_var <- "n2oexc" # "n2o", "n2oexc", "dpn2o"
target_unit <- "nmolkg" # "nmolkg", "natm"
zmin <- 0
zmax <- 800
predictor_set <- "woa18bio3D4D"
run_name <- paste0(dataset_name, "_", target_var, "_", target_unit, "_", predictor_set, "_", zmin, "-", zmax, "_", timestamp)

DOWNSTREAM = TRUE

# --- 1. List the available species
# Within the user defined selection criteria
list_bio <- list_bio_wrapper(FOLDER_NAME = run_name,
                             DATA_SOURCE = paste0(target_dir, dataset_name, "_", target_var, "_", target_unit, "_CEPHALOPOD_INPUT.csv"), # occurrence ; abundance ; biomass ; MAG; or path to a .csv file
                             SAMPLE_SELECT = list(MIN_SAMPLE = 50, TARGET_MIN_DEPTH = zmin, TARGET_MAX_DEPTH = zmax, START_YEAR = 1970, STOP_YEAR = 2026))

# ------------------------------------------------------------------------------
# --- USER INPUT: Define the list of species to consider
# To extract all species available in a .csv file
sp_list <- list_bio %>%
  dplyr::select(worms_id) %>% 
  unique() %>% pull() %>% .[!grepl("No match", .)]

# ------------------------------------------------------------------------------

# --- 2. Create the output folder, initialize parallelisation and parameters
# (1) Create an output folder containing all species-level runs, (2) Stores the 
# global parameters in an object, (3) Builds a local list of monthly raster
subfolder_list <- run_init(FOLDER_NAME = run_name,
                           SP_SELECT = sp_list,
                           WORMS_CHECK = FALSE,
                           FAST = FALSE,
                           LOAD_FROM = NULL,
                           DATA_TYPE = "continuous", # presence_only ; continuous ; proportions
                           ENV_VAR = c("woa18_t_monthly_mldavg_025deg",
                                       "woa18_s_monthly_mldavg_025deg",
                                       "woa18_o_monthly_mldavg_025deg",
                                       "woa18_o_monthly_bmldavg0_100_025deg",
                                       "woa18_o_monthly_bmldavg50_150_025deg",
                                       "woa18_o_monthly_bsrfavg50_150_025deg",
                                       "woa18_A_monthly_mldavg_025deg",
                                       "woa18_A_monthly_bmldavg0_100_025deg",
                                       "woa18_A_monthly_bmldavg50_150_025deg",
                                       "woa18_A_monthly_bsrfavg50_150_025deg",
                                       "woa18_n_monthly_mldavg_025deg",
                                       "woa18_p_monthly_mldavg_025deg",
                                       "MIMOC_ML_v2.2_025deg",
                                       "GMIS_A_CHLA_025deg",
                                       "woa18_decav_t_monthly", 
                                       "woa18_decav_s_monthly", 
                                       "woa18_all_o_monthly", 
                                       "woa18_all_A_monthly", 
                                       "woa18_all_n_monthly", 
                                       "woa18_all_p_monthly", 
                                       "woa18_all_i_monthly",
                                       "climatology_M_0_0",
                                       "climatology_bathymetry_min_etopo1",
                                       "climatology_ph_total_SODA", 
                                       "climatology_A_CHLA_regridded", 
                                       "climatology_A_PAR_regridded",
                                       "climatology_S_PP_regridded",
                                       "climatology_CHL_1998_2020_CMEMS",
                                       "climatology_TOT_POC_CMEMS",
                                       "climatology_EKE_allmonths", 
                                       "climatology_fsle_aviso_2000_2020"
                                       ),
                           ENV_PATH = "/net/sea/work/hsavioz/phd/cephalopod/input/PREDICTORS", # replace by local path to environmental predictors : https://data.d4science.net/m9WC
                           METHOD_PA = "density",
                           PER_RANDOM = 0,
                           PA_ENV_STRATA = TRUE,
                           OUTLIER = FALSE,
                           RFE = TRUE,
                           ENV_COR = 0.8,
                           NFOLD = 3,
                           FOLD_METHOD = "profile",
                           MODEL_LIST = c("GLM", "GAM", "SVM", "MLP", "RF", "BRT"), # "GAM","GLM","MLP","BRT","SVM","RF"
                           LEVELS = 3,
                           TARGET_TRANSFORMATION = "/net/sea/work/hsavioz/phd/cephalopod/CEPHALOPOD_4D/function/target_transformation_yj_auto.R",
                           ENSEMBLE = TRUE,
                           N_BOOTSTRAP = 10,
                           CUT = NULL,
                           MODEL_4D = TRUE,
                           DEPTH_LEVELS = c(0, 10, 25, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 700, 800),
                           DEPTH_AS_PREDICTOR = TRUE,
                           DEPTH_BINS = NULL,
                           DEPTH_THINNING = TRUE,
                           DEPTH_THINNING_N = 5000,
                           CASE_WEIGHTS = TRUE,
                           CASE_WEIGHTS_MAX = NULL,
                           FOLD_BLOCK_DEG = c(5,5),
                           PROJ_CORES = 12)

# --- 3. Query biological data
# Get the biological data of the species we wish to model
mcmapply(FUN = query_bio_wrapper,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 4. Query environmental data
# This functions returns an updated subfolder_list object to avoid computing
# species with less than the user defined minimum occurrence number
subfolder_list <- mcmapply(FUN = query_env,
                           FOLDER_NAME = run_name,
                           SUBFOLDER_NAME = subfolder_list,
                           mc.cores = min(length(subfolder_list), MAX_CLUSTERS), mc.preschedule = FALSE) %>% 
  unlist() %>% 
  na.omit(subfolder_list) %>% 
  .[grep("Error", ., invert = TRUE)] %>% # to exclude any API error or else
  as.vector()

# --- 5. Generate pseudo-absences if necessary
mcmapply(FUN = pseudo_abs,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 6. Outliers, Environmental predictor and MESS check 
# This functions returns an updated subfolder_list with meaningful feature set
subfolder_list <- mcmapply(FUN = query_check,
                           FOLDER_NAME = run_name,
                           SUBFOLDER_NAME = subfolder_list,
                           mc.cores = min(length(subfolder_list), MAX_CLUSTERS), mc.preschedule = FALSE) %>% 
  unlist() %>% 
  na.omit(subfolder_list) %>% 
  as.vector()

# --- 7. Generate split and re sampling folds
mcmapply(FUN = folds,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 8. Hyper parameters to train
hyperparameter(FOLDER_NAME = run_name)

# --- 9. Model fit
mcmapply(FUN = model_wrapper,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 10. Model evaluation
# Performance metric and variable importance
mcmapply(FUN = eval_wrapper,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)


#run_name <- "MEMENTO_2026-12-09_n2oexc_nmolkg_woa18bio_0-1000_2026-12-18-13-20"
#subfolder_list <- list.dirs(file.path(project_wd, "output", run_name), recursive = FALSE, full.names = FALSE)
#subfolder_list <- setdiff(subfolder_list, "SYNTHESIS")  # keep only the species folders

# ---11. Model projections
mcmapply(FUN = proj_wrapper,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 12. Output plots
# --- 12.1. Standard maps per algorithms
mcmapply(FUN = standard_maps,
         FOLDER_NAME = run_name,
         SUBFOLDER_NAME = subfolder_list,
         mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 12.2. Partial Dependence Plots (PDP)
# mcmapply(FUN = pdp,
#          FOLDER_NAME = run_name,
#          SUBFOLDER_NAME = subfolder_list,
#          mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 12.3. Depth diagnostics (4D only)
# mcmapply(FUN = depth_diagnostics,
#          FOLDER_NAME = run_name,
#          SUBFOLDER_NAME = subfolder_list,
#          mc.cores = min(length(subfolder_list), MAX_CLUSTERS), USE.NAMES = FALSE, mc.preschedule = FALSE)

# --- 12.4 User synthesis
user_synthesis(FOLDER_NAME = run_name)



#===============================================================================
# ADDED SECTION FOR DOWNSTREAM TREATMENTS AND PLOTS
if (DOWNSTREAM) {
  #run_name <- "MEMENTO_2026-07-31_1970-2014_n2oexc_nmolkg_woa18bio_700-800_2026-09-22-11-42"
  # runs <- list.files(path ="./output/", pattern="MEMENTO_2026-07-31_1970-2014_n2oexc_nmolkg_woa18bio_", include.dirs=TRUE)
  # for (i in 1:length(runs)) {
  #   save_outputs(runs[i])
  # }
  save_outputs(run_name)
}


# copy job.R to corresponding output directory
job_path <- paste0(getwd(), "/job.R")
job_copy <- paste0(getwd(), "/output/", run_name, "/job_", timestamp, ".R")
file.copy(job_path, job_copy)

# clean environment
rm(list=ls())

#===============================================================================



# --- END --- 