library(ggplot2)
library(tidyr)
library(dplyr)
library(openxlsx)

# --------------  SETTINGS -----------------------

# Set path to project folder
project_path <- "F:/Post doc/2020 SAME/Spearman_correlations_saliva_bacteria/"

# Loading the functions required
source("F:/R scripts/functions.R")

# Set name of the correlation file and the sheet names (or numbers)
correlation_file <- "spearman_16s_saliva_heatmap.xlsx"

sheets <- "Data"
# Are the correlation results grouped by some variable?
grouped <- FALSE

# Output to PDF, set to NULL to only plot inside RStudio
output_file <- "SAME_16s_saliva_spearman_correlations_v4_average_90_degree_bacterial_names.pdf"

# Toggle clustering
clustering <- TRUE

# Should clustering be done separately for relations from each table?
# If TRUE, the relations won't be mixed in the heat map
clust_separate <- FALSE

# Adjust clustering settings
# If you're not happy with the clustering results, you can change these,
# preferably the clustering method, euclidean distance should be fine
clust_method <- "average" # default "complete"; maybe first try "single" and "average". ?hclust will show more options, but some might need different distance metrics to work properly
dist_method <- "euclidean" # this should be OK

# Set plot title
plot_title <- "Spearman correlation heatmap"

# Set colors for the heatmap
low <- "#0096C8" #sky-blue "#0096C8"
mid <- "white"
high <- "#FF6400" #orange "#FF6400"
na_color <- "grey90" #color for missing values

# Color of the grid between heatmap tiles. Set to NA to omit the grid
grid_color = "grey95"

# Maximum p-value that will be plotted
# Set to 1 to get all points
p_limit <- 0.05


# -------- LOADING DATA --------------------------

# Load the data
# The result will be a list of lists of data frames:
#   spss_list: list
#       - sheet1: list
#             - subgroup 1: data frame
#             - subgroup 2: data frame
#       - sheet2: list
#             - subgroup 1: data frame
#             - subgroup 2: data frame
spss_list <- read_spss_correlations_xlsx(
  paste0(project_path, correlation_file),
  sheets = sheets,
  grouped = grouped
)

# View the structure of the list
ls.str(spss_list)

# IMPORTANT: Choose the correct data frames to use in the analysis
# This should be a list of dataframes, not a nested list
spss_list_choice <- spss_list


# Run the transformation and clustering
correlations <- transform_correlations(
  spss_list = spss_list_choice,
  clustering = clustering,
  dist_method = dist_method,
  clust_method = clust_method,
  clust_separate = clust_separate
)

# --------- PLOTTING -----------------------------

# Set symmetric limits for the coloring by correlation
corr_limit <- max(
  abs(min(correlations$Correlation)),
  abs(max(correlations$Correlation))
)

p <- ggplot(correlations, aes(Metabolite, Relation, fill = Correlation)) +
  # Heatmap tiles
  geom_tile(color = grid_color) +
  # Heatmap color scale
  scale_fill_gradient2(
    low = low,
    high = high,
    mid = mid,
    midpoint = 0,
    na.value = na_color,
    limits = c(-corr_limit, corr_limit),
    space = "Lab"
  ) +
  # P-value points
  geom_point(
    data = correlations %>% filter(P < p_limit),
    aes(size = -log10(P)),
    colour = 'grey10',
    fill = 'grey30',
    alpha = 0.3,
    shape = 21
  ) +
  # Misc
  scale_size(name = '-log10(q-value)') +
  guides(fill = guide_colorbar(order = 2), size = guide_legend(order = 1)) +
  ggtitle(plot_title) +
  coord_fixed() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 1, size = 11, hjust = 1),
    axis.text.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    axis.line = element_blank()
  ) +
  labs(x = "", y = "")
print(p)

# Save to file if filename is provided
if (!is.null(output_file)) {
  pdf(paste0(project_path, output_file), width = 30, height = 30)
  print(p)
  dev.off()
}

