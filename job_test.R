#' ============================= TEST MASTER SCRIPT ============================
#' Same pipeline as job.R, run on the toy world (tests/make_toy_4d.R)
#' MODEL_4D = FALSE : current 3D pipeline (depth average between zmin and zmax)
#' MODEL_4D = TRUE  : depth-resolved pipeline
#' H. Savioz, 2026
#' =============================================================================

# --- 0. Start up and load functions
rm(list=ls())
closeAllConnections()
start_time <- Sys.time()
timestamp <- format(start_time, "%Y-%m-%d-%H-%M")
proj_dir <- "/net/sea/work/hsavioz/phd/cephalopod/CEPHALOPOD_4D"
setwd(proj_dir)
source(file = "./code/00_config.R")

# --- 0.1. Test settings
MODEL_4D <- FALSE
FOLD_METHOD <- "lon" # "kfold" ; "lon" ; "profile"
MODEL_LIST <- c("GLM", "GAM", "SVM", "MLP", "RF", "BRT") # "GLM", "GAM", "SVM", "MLP", "RF", "BRT"
RFE <- FALSE
ENV_COR <- 0.8
N_BOOTSTRAP <- 5
NFOLD <- 3
DEPTH_THINNING_N <- NULL # NULL = median bin count

# Parameters added, passed to run_init() only if it already accepts them
DEPTH_LEVELS <- c(0, 25, 50, 100, 150, 200, 300, 400, 600, 800, 1000) # must contain the native toy depths 0, 50, 150, 400, 1000
DEPTH_AS_PREDICTOR <- TRUE
DEPTH_THINNING <- FALSE
DEPTH_THINNING_N <- 2
CASE_WEIGHTS <- FALSE
CASE_WEIGHTS_MAX <- NULL
FOLD_BLOCK_DEG <- c(1, 1) # c(lon, lat)

# --- 0.2. Toy data (generated at the first run)
toy_dir <- paste0(getwd(), "/tests/toy_world")
target_dir <- paste0(toy_dir, "/TARGETS/")
if (!file.exists(paste0(toy_dir, "/toy_truth.csv"))) {
  source("./tests/make_toy_4d.R")
  make_toy_4d(out_dir = toy_dir)
}

dataset_name <- "Toy4D"
target_var <- "n2oexc"
target_unit <- "nmolkg"
zmin <- 0
zmax <- ifelse(MODEL_4D, max(DEPTH_LEVELS), 400) # toy native depths: 0, 50, 150, 400, 1000 m
predictor_set <- "toy"
run_name <- paste0(dataset_name, "_", target_var, "_", target_unit, "_", predictor_set, "_", ifelse(MODEL_4D, "4D", "3D"), "_", zmin, "-", zmax, "_", timestamp)

DOWNSTREAM = FALSE

# --- 1. List the available species
# Within the user defined selection criteria
list_bio <- list_bio_wrapper(FOLDER_NAME = run_name,
                             DATA_SOURCE = paste0(target_dir, dataset_name, "_", target_var, "_", target_unit, "_CEPHALOPOD_INPUT.csv"),
                             SAMPLE_SELECT = list(MIN_SAMPLE = 50, TARGET_MIN_DEPTH = zmin, TARGET_MAX_DEPTH = zmax, START_YEAR = 1970, STOP_YEAR = 2026))

# ------------------------------------------------------------------------------
# --- USER INPUT: Define the list of species to consider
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
                           ENV_VAR = c("toy_temp", "toy_oxy", "toy_nit", "toy_lin", "toy_chl", "toy_mld", "toy_bathy"),
                           ENV_PATH = paste0(toy_dir, "/PREDICTORS"),
                           METHOD_PA = "density",
                           PER_RANDOM = 0,
                           PA_ENV_STRATA = TRUE,
                           OUTLIER = FALSE,
                           RFE = RFE,
                           ENV_COR = ENV_COR,
                           NFOLD = NFOLD,
                           FOLD_METHOD = FOLD_METHOD,
                           MODEL_LIST = MODEL_LIST,
                           LEVELS = 3,
                           TARGET_TRANSFORMATION = paste0(proj_dir, "/function/target_transformation_yj_auto.R"),
                           ENSEMBLE = TRUE,
                           N_BOOTSTRAP = N_BOOTSTRAP,
                           CUT = NULL,
                           MODEL_4D = MODEL_4D,
                           DEPTH_LEVELS = DEPTH_LEVELS,
                           DEPTH_AS_PREDICTOR = DEPTH_AS_PREDICTOR,
                           DEPTH_BINS = NULL,
                           DEPTH_THINNING = DEPTH_THINNING,
                           DEPTH_THINNING_N = DEPTH_THINNING_N,
                           CASE_WEIGHTS = CASE_WEIGHTS,
                           CASE_WEIGHTS_MAX = CASE_WEIGHTS_MAX,
                           FOLD_BLOCK_DEG = FOLD_BLOCK_DEG)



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

# --- 12.2. User synthesis
user_synthesis(FOLDER_NAME = run_name)



#===============================================================================
# ADDED SECTION FOR DOWNSTREAM TREATMENTS AND PLOTS

if (DOWNSTREAM) {
  
  source("./function/array_to_nc.R")
  source("./function/downstream.R")
  save_outputs(run_name)
  
}


# copy job_test.R to corresponding output directory
job_path <- paste0(getwd(), "/job_test.R")
job_copy <- paste0(getwd(), "/output/", run_name, "/job_test_", timestamp, ".R")
file.copy(job_path, job_copy)

# clean environment
rm(list=ls())

#===============================================================================



# --- END ---