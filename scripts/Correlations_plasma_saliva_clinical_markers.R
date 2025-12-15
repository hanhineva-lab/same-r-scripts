# Load libraries, set up path and logging
library(notame)
library(doParallel)

path <- file.path(".", "data")
init_log(log_file = paste0(path, "log.txt"))

# Check logging state
log_state()

# Read data (note: assumption is that the data contains signals from more than one mode)
data <- read_from_excel(
  file = paste0(path, "HILIC_corrected_12-2020.xlsx"),
  sheet = 1,
  split_by = c("Ion_mode")
)

# Construct metabosets
modes <- construct_metabosets(
  exprs = data$exprs,
  pheno_data = data$pheno_data,
  feature_data = data$feature_data
)

merged <- merge_metabosets(modes)

# Separate plasma and saliva
plasma <- merged[, merged$Matrix == "Plasma"]
saliva <- merged[, merged$Matrix == "Saliva"]

flag_report(plasma)

# Correlations for plasma vs. saliva
# Only for good-quality features
corr_results <- perform_correlation_tests(
  plasma,
  x = featureNames(drop_flagged(plasma)),
  y = featureNames(drop_flagged(saliva)),
  all_pairs = FALSE,
  object2 = saliva
)

corr_results <- corr_results[, -2]
colnames(corr_results) <- c(
  "Feature_ID",
  paste0("Plasma_vs_saliva_", colnames(corr_results)[2:4])
)

# For all features
corr_results <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = featureNames(saliva),
  all_pairs = FALSE,
  object2 = saliva
)

corr_results <- corr_results[, -2]
colnames(corr_results) <- c(
  "Feature_ID",
  paste0("Plasma_vs_saliva_", colnames(corr_results)[2:4])
)

# Correlations for plasma/saliva vs. clinical markers
plasma_glucose <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "fP.Glucose",
  id = "Subject_ID"
)
plasma_glucose <- plasma_glucose[, -2]
colnames(plasma_glucose) <- c(
  "Feature_ID",
  paste0("Plasma_gluc_", colnames(plasma_glucose)[2:4])
)

plasma$ALAT <- as.numeric(plasma$ALAT)
plasma_ALAT <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "ALAT",
  id = "Subject_ID"
)
plasma_ALAT <- plasma_ALAT[, -2]
colnames(plasma_ALAT) <- c(
  "Feature_ID",
  paste0("Plasma_ALAT_", colnames(plasma_ALAT)[2:4])
)

plasma$GT <- as.numeric(plasma$GT)
plasma_GT <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "GT",
  id = "Subject_ID"
)
plasma_GT <- plasma_GT[, -2]
colnames(plasma_GT) <- c(
  "Feature_ID",
  paste0("Plasma_GT_", colnames(plasma_GT)[2:4])
)

plasma$Urate <- as.numeric(plasma$Urate)
plasma_Urate <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "Urate",
  id = "Subject_ID"
)
plasma_Urate <- plasma_Urate[, -2]
colnames(plasma_Urate) <- c(
  "Feature_ID",
  paste0("Plasma_Urate_", colnames(plasma_Urate)[2:4])
)

plasma$Total_cholesterol <- as.numeric(plasma$Total_cholesterol)
plasma_Total_cholesterol <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "Total_cholesterol",
  id = "Subject_ID"
)
plasma_Total_cholesterol <- plasma_Total_cholesterol[, -2]
colnames(plasma_Total_cholesterol) <- c(
  "Feature_ID",
  paste0("Plasma_Total_cholesterol_", colnames(plasma_Total_cholesterol)[2:4])
)

plasma$HDL <- as.numeric(plasma$HDL)
plasma_HDL <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "HDL",
  id = "Subject_ID"
)
plasma_HDL <- plasma_HDL[, -2]
colnames(plasma_HDL) <- c(
  "Feature_ID",
  paste0("Plasma_HDL_", colnames(plasma_HDL)[2:4])
)

plasma$LDL <- as.numeric(plasma$LDL)
plasma_LDL <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "LDL",
  id = "Subject_ID"
)
plasma_LDL <- plasma_LDL[, -2]
colnames(plasma_LDL) <- c(
  "Feature_ID",
  paste0("Plasma_LDL_", colnames(plasma_LDL)[2:4])
)

plasma$Trigly <- as.numeric(plasma$Trigly)
plasma_Trigly <- perform_correlation_tests(
  plasma,
  x = featureNames(plasma),
  y = "Trigly",
  id = "Subject_ID"
)
plasma_Trigly <- plasma_Trigly[, -2]
colnames(plasma_Trigly) <- c(
  "Feature_ID",
  paste0("Plasma_Trigly_", colnames(plasma_Trigly)[2:4])
)

saliva_glucose <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "fP.Glucose",
  id = "Subject_ID"
)
saliva_glucose <- saliva_glucose[, -2]
colnames(saliva_glucose) <- c(
  "Feature_ID",
  paste0("saliva_gluc_", colnames(saliva_glucose)[2:4])
)

saliva$ALAT <- as.numeric(saliva$ALAT)
saliva_ALAT <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "ALAT",
  id = "Subject_ID"
)
saliva_ALAT <- saliva_ALAT[, -2]
colnames(saliva_ALAT) <- c(
  "Feature_ID",
  paste0("saliva_ALAT_", colnames(saliva_ALAT)[2:4])
)

saliva$GT <- as.numeric(saliva$GT)
saliva_GT <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "GT",
  id = "Subject_ID"
)
saliva_GT <- saliva_GT[, -2]
colnames(saliva_GT) <- c(
  "Feature_ID",
  paste0("saliva_GT_", colnames(saliva_GT)[2:4])
)

saliva$Urate <- as.numeric(saliva$Urate)
saliva_Urate <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "Urate",
  id = "Subject_ID"
)
saliva_Urate <- saliva_Urate[, -2]
colnames(saliva_Urate) <- c(
  "Feature_ID",
  paste0("saliva_Urate_", colnames(saliva_Urate)[2:4])
)

saliva$Total_cholesterol <- as.numeric(saliva$Total_cholesterol)
saliva_Total_cholesterol <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "Total_cholesterol",
  id = "Subject_ID"
)
saliva_Total_cholesterol <- saliva_Total_cholesterol[, -2]
colnames(saliva_Total_cholesterol) <- c(
  "Feature_ID",
  paste0("saliva_Total_cholesterol_", colnames(saliva_Total_cholesterol)[2:4])
)

saliva$HDL <- as.numeric(saliva$HDL)
saliva_HDL <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "HDL",
  id = "Subject_ID"
)
saliva_HDL <- saliva_HDL[, -2]
colnames(saliva_HDL) <- c(
  "Feature_ID",
  paste0("saliva_HDL_", colnames(saliva_HDL)[2:4])
)

saliva$LDL <- as.numeric(saliva$LDL)
saliva_LDL <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "LDL",
  id = "Subject_ID"
)
saliva_LDL <- saliva_LDL[, -2]
colnames(saliva_LDL) <- c(
  "Feature_ID",
  paste0("saliva_LDL_", colnames(saliva_LDL)[2:4])
)

saliva$Trigly <- as.numeric(saliva$Trigly)
saliva_Trigly <- perform_correlation_tests(
  saliva,
  x = featureNames(saliva),
  y = "Trigly",
  id = "Subject_ID"
)
saliva_Trigly <- saliva_Trigly[, -2]
colnames(saliva_Trigly) <- c(
  "Feature_ID",
  paste0("saliva_Trigly_", colnames(saliva_Trigly)[2:4])
)

# Plot histogram of p values from correlation results
plot_p_histogram(corr_results[, 4:5])

# Join results to object
with_results <- join_fData(merged, corr_results)
with_results <- join_fData(with_results, plasma_glucose)
with_results <- join_fData(with_results, plasma_GT)
with_results <- join_fData(with_results, plasma_ALAT)
with_results <- join_fData(with_results, plasma_Urate)
with_results <- join_fData(with_results, plasma_Total_cholesterol)
with_results <- join_fData(with_results, plasma_HDL)
with_results <- join_fData(with_results, plasma_LDL)
with_results <- join_fData(with_results, plasma_Trigly)
with_results <- join_fData(with_results, saliva_glucose)
with_results <- join_fData(with_results, saliva_GT)
with_results <- join_fData(with_results, saliva_ALAT)
with_results <- join_fData(with_results, saliva_Urate)
with_results <- join_fData(with_results, saliva_Total_cholesterol)
with_results <- join_fData(with_results, saliva_HDL)
with_results <- join_fData(with_results, saliva_LDL)
with_results <- join_fData(with_results, saliva_Trigly)

write_to_excel(
  with_results,
  file = paste0(path, "HILIC_correlations_01-2021.xlsx")
)
