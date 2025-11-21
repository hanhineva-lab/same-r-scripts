#1. Package installations

#1a. notame

# if (!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools")
# }
# devtools::install_github(
#   "antonvsdata/notame",
#   dependencies = c("Depends", "Imports", "Suggests")
# )

#If some packages do not install, try this minimum installation:

# if (!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools")
# }
# devtools::install_github("antonvsdata/notame")

#Version under development

# devtools::install_github("antonvsdata/notame", ref = "dev")

#Load instructions

# browseVignettes("notame")

#1b. ChemometricsWithR, BatchCorrMetabolomics, pcaMethods, and batchCorr (for batch correction)

# if (!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools")
# }
# if (!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools")
# }
# The packages below are recorded in renv.lock
devtools::install_github(
  "rwehrens/ChemometricsWithR@9d15f50972ffa7fe254567c097eab7cbced586c6"
)
devtools::install_github(
  "rwehrens/BatchCorrMetabolomics@e0c7668140e206dcdae9afa602dd2e1b337ac4f6"
)


# if (!requireNamespace("BiocManager", quietly = TRUE)) {
#   install.packages("BiocManager")
# }
#
# BiocManager::install("pcaMethods")

# if (!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools")
# }
devtools::install_gitlab(
  "CarlBrunius/batchCorr@b79a382822a2d0f0cc0ce6872db838afe6fdfb70"
)


#2. Load libraries, set up path and logging
library(notame)
library(doParallel)
library(dplyr)
library(openxlsx)

path <- "D:/Post doc/2020 SAME/"
init_log(log_file = paste0(path, "log.txt"))
#> Logging started: ~/test_project/log.txt.
# Check logging state
log_state()
#> Current log file: ~/test_project/log.txt

#3. Read data (note: assumption is that the data contains signals from two or more modes)
data <- read_from_excel(
  file = paste0(
    path,
    "RP_manually_integrated_saliva_for_drift_correction_v2.xlsx"
  ),
  sheet = 1,
  split_by = c("Ion_mode")
)

#Check how it looks
names(data)
sapply(data, class)
sapply(data, dim)

#4a. Construct MetaboSet objects (note: assumption is that the dataset already contains group information)
modes <- construct_metabosets(
  exprs = data$exprs,
  pheno_data = data$pheno_data,
  feature_data = data$feature_data,
  group_col = "Group"
)

#4b. Construct MetaboSet without group information:
modes <- construct_metabosets(
  exprs = data$exprs,
  pheno_data = data$pheno_data,
  feature_data = data$feature_data
)

#Check how it looks
names(modes)
sapply(modes, class)

#5. Replace spaces with underscores if necessary

rownames(data$exprs) <- gsub(" ", "_", rownames(data$exprs))
rownames(data$feature_data) <- gsub(" ", "_", rownames(data$feature_data))
data$feature_data$Feature_ID <- gsub(" ", "_", data$feature_data$Feature_ID)
data$feature_data$Split <- gsub(" ", "_", data$feature_data$Split)

# 6. Preprocessing of all the modes (NB: visualizations disabled here for saving computational time,
# remove the hashtags to enable them)

# Initialize empty list for processed objects
processed <- list()
for (i in seq_along(modes)) {
  name <- names(modes)[i]
  mode <- modes[[i]]
  # Set all zero abundances to NA
  mode <- mark_nas(mode, value = 0)
  mode <- flag_detection(mode, qc_limit = 0.7, group_limit = 0.8)
  # visualizations(mode, prefix = paste0(path, "figures/", name, "_ORIG"))
  corrected <- correct_drift(mode)
  # visualizations(corrected, prefix = paste0(path, "figures/", name, "_DRIFT"))

  corrected <- corrected %>% assess_quality() %>% flag_quality()
  processed[[i]] <- corrected
  # visualizations(corrected, prefix = paste0(path, "figures/", name, "_CLEANED"))
}

#7. Merge the modes

merged <- merge_metabosets(processed)

#visualizations(merged, prefix = paste0(path, "figures/_FULL"))

#8. Batch correction (if data contains samples from several batches)

#8a. Option A: BatchCorrMetabolomics

batch_corrected <- dobc(merged, batch = "Batch", ref = "QC", ref_label = "QC")

#8b. Option B: batchCorr (developed by Carl Brunius)

batch_corrected_B <- normalize_batches(
  merged,
  batch = "Batch",
  group = "QC",
  ref_label = "QC"
)

#Check how it looks: calculate Bhattacharyya distances and save batch correction plots

pca_bhattacharyya_dist(
  batch_corrected,
  "Batch",
  all_features = FALSE,
  center = TRUE,
  scale = "uv",
  nPCs = 3
)

save_batch_plots(
  orig = merged,
  corrected = batch_corrected,
  file = "Batch_correction_plots.pdf",
  width = 14,
  height = 10,
  batch = "Batch_ID",
  color = "Batch_ID",
  shape = "QC",
  color_scale = getOption("notame.color_scale_dis"),
  shape_scale = scale_shape_manual(values = c(15, 21))
)

#9. Remove the QCs for imputation

merged_no_qc <- drop_qcs(merged)

#visualizations(merged_no_qc, prefix = paste0(path, "figures/FULL_NO_QC"))

#10. Imputation (note: may not be necessary especially if gap filling by compulsion was used in MS-DIAL)
#Set seed number for reproducibility

set.seed(38)
imputed <- impute_rf(merged_no_qc)
imputed <- impute_rf(imputed, all_features = TRUE)
# Save the merged and processed data
# save(imputed, file = paste0(path, "full_data.RData"))

#11. Write to Excel (note: update the object and file name according to project)

write_to_excel(
  merged_no_qc,
  file = paste0(path, "RP_manually_integrated_saliva_corrected.xlsx")
)

#11 b. Save data in RData format

save(merged, file = paste0(path, "RyeWeight_merged.RData"))

#12 Extra

pData(merged)
fData(merged)

#13 PCA and t-SNE

#PCA for data with time and group variables

set.seed(38)
plot_pca(merged, color = "Species", shape = "Treatment")

# Arrow PCA; leave the facet_wrap command out if you want all the groups in the same image

p <- plot_pca_arrows(
  merged,
  all_features = TRUE,
  center = TRUE,
  scale = "uv",
  color = "Group",
  time = "Time",
  subject = "Subject",
  alpha = 0.6,
  arrow_style = arrow(
    angle = 20,
    length = unit(0.1, "inches"),
    ends = "last",
    type = "closed"
  ),
  title = "PCA changes",
  subtitle = NULL,
  color_scale = getOption("notame.color_scale_dis")
) +
  facet_wrap(~Group)

save_plot(p, file = "pca_facets.pdf", width = 12, height = 6)

#Regular t-SNE

plot_tsne(
  merged_no_qc,
  all_features = FALSE,
  center = TRUE,
  scale = "uv",
  perplexity = 5,
  pca_method = "nipals",
  color = "Group",
  shape = "Time",
  label = NULL,
  density = FALSE,
  title = "t-SNE",
  #subtitle = paste("Perplexity:", perplexity),
  color_scale = NA,
  shape_scale = getOption("notame.shape_scale"),
  fill_scale = getOption("notame.fill_scale_dis")
)


#Arrow t-SNE

plot_tsne_arrows(
  merged_no_qc,
  all_features = TRUE,
  center = TRUE,
  scale = "uv",
  perplexity = 5,
  pca_method = "nipals",
  color = "Group", #specify name of column which holds the group information
  time = "Time",
  subject = "Subject",
  alpha = 0.6,
  arrow_style = arrow(
    angle = 20,
    length = unit(0.1, "inches"),
    ends = "last",
    type = "closed"
  ),
  title = "t-SNE",
  #subtitle = paste("Perplexity:", perplexity),
  color_scale = getOption("notame.color_scale_dis")
)

#14. Statistical analyses (based on workshop on 9.9.2020)

#How to add more variables to the data from an additional file for statistics, make sure the additional file has some
#redundant identifiers to link it

extra_data <- openxlsx::read.xlsx("file path/file.xlsx")
colnames(extra_data)
extra_data <- extra_data[, c(
  "redundant_column1",
  "redundant_column2",
  "additional_column1",
  "additional_column2"
)]
data_added <- join_pData(merged_no_qc, extra_data) #This command looks for identical columns and uses them to combine the data
#Check that everything was successful
data_added$additional_column1

#Try running statistics for only the 30 (or n) first features

small <- merged_no_qc[1:30, ]

#Linear model; fits a linear model separately for each feature and returns all relevant statistics
#Choosing all_features = FALSE includes only good quality features for the FDR correction

results <- perform_lm(
  merged_no_qc,
  formula_char = "Feature ~ HOMA_IR + age",
  all_features = FALSE
) #Predicted value ~ predictor, cofactor
#Only include certain results from the test
results <- dplyr::select(results, Feature_ID, starts_with("HOMA_IR"))
#Combine results to the data file
with_results <- join_fData(merged_no_qc, results)

#MUVR
#A multivariate model, which chooses features that best explain a variable (output: average rank, the smaller the better)
#Check the options

??muvr_analysis
muvr_results <- muvr_analysis(
  merged_no_qc,
  y = "HOMA_IR",
  covariates = "age",
  method = "PLS",
  nRep = 30
) #Method can also be random forest, nRep should be 30-50
muvr_ranks <- MUVR::getVIP(muvr_result, model = "max")
muvr::getVIP(muvr_result, model = "min")
muvr::getVIP(muvr_result, model = "max")
#Ranks for all features
#PLS, PLS_DA
mixomics_pls()
#Random forest
mixomics_

#Effect sizes & summary statistics
#Fold change; it will compare all groups with each other unless otherwise specified

fc_study_stage <- fold_change(merged_no_qc, group = "Study_stage")
#Cohen's d: make sure you only have two variables to compare
for_cohens_d <- merged_no_qc[, merged_no_qc$Study_stage %in% c(2, 4)]

