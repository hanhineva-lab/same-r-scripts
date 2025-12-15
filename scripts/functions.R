read_spss_correlations_sheet <- function(filename, sheet, grouped) {
  df <- read.xlsx(filename, sheet = sheet)
  # Remove footer rows, e.g. '**. Correlation is significant at the 0.01 level (2-tailed).'
  first_col_not_footer <- !grepl("^[*]", df[, 1])
  df <- df[first_col_not_footer, ]

  if (grouped) {
    # Get group header rows
    first_col_not_empty <- !is.na(df[, 1])
    other_cols_empty <- apply(df, 1, function(x) {
      all(is.na(x[2:length(x)]))
    })
    group_header_rows <- which(first_col_not_empty & other_cols_empty)

    # Define cutting poinst for groups
    cuts <- c(group_header_rows, nrow(df))

    correlations_list <- list()
    for (i in 1:(length(cuts) - 1)) {
      correlations_list[[i]] <- df[(cuts[i] + 1):(cuts[i + 1] - 1), ]
      names(correlations_list)[i] <- gsub(" ", "_", df[cuts[i], 1])
    }
    return(correlations_list)
  } else {
    return(df)
  }
}

# Read SPSS correlations tables from excel
# grouped = FALSE -> Returns list of dataframes, one per sheet
# grouped = TRUE -> Returns list of list of dataframes. One list per sheet, one dataframe per subgroup
read_spss_correlations_xlsx <- function(filename, sheets, grouped = FALSE) {
  sheet_list <- as.list(sheets)
  names(sheet_list) <- gsub(" ", "_", sheets)
  sheet_list <- lapply(
    sheet_list,
    read_spss_correlations_sheet,
    filename = filename,
    grouped = grouped
  )
  sheet_list
}

# A helper function for cleaning the string
# Removes asterisks and replaces comma ',' with dot '.'
clean <- function(x) {
  x %>%
    gsub("[*]", "", .) %>%
    gsub(",", ".", .)
}

# The data transformation function
# Cleans the data and transforms it into tidy format
transform_data <- function(df) {
  # Rename columns, clean the strings and convert to numeric
  df <- df %>%
    rename(Relation = X1, Statistic = X2) %>%
    mutate_if(is.character, clean) %>% # Apply the function clean to all character columns
    mutate_at(vars(-Relation, -Statistic), as.numeric) # Change all columns but Relation ad Statistic to numeric

  # Change names of statistics
  df[df == "Correlation Coefficient"] <- "Correlation"
  df[df == "Pearson Correlation"] <- "Correlation"
  df[df == "Sig. (2-tailed)"] <- "P"

  # Fill in the empty slots in the relation column
  # Basically duplicates all relation names
  for (i in 1:nrow(df)) {
    if (is.na(df$Relation[i])) {
      df$Relation[i] <- df$Relation[i - 1]
    }
  }

  # Remove the units from relation names
  df$Relation <- strsplit(df$Relation, " [(]") %>% # Split at " ("
    lapply(., function(l) l[[1]]) %>% # Take only the first element of the split i.e. the relation name
    unlist()

  # Transform data into long format
  df <- df %>%
    # Gather all metabolites and the metric values into one column
    gather("Metabolite", "Value", -Relation, -Statistic) %>%
    # Spread statistic column into two columns: 'Correlation' and 'P'
    spread(Statistic, Value)
  df
}

# Extract correlations as correlation matrix for clustering
extract_corr <- function(df) {
  df %>%
    select(-P) %>%
    spread(Metabolite, Correlation) %>%
    select(-Relation)
}

cluster_relation <- function(spss_df, dist_method, clust_method) {
  corr <- extract_corr(spss_df)
  relation_order <- hclust(
    dist(corr, method = dist_method),
    method = clust_method
  )$order
  relation_levels <- levels(as.factor(spss_df$Relation))[relation_order]
  relation_levels
}

# Get order of relations and metabolites through hirerarchical clustering
# Metabolic and food relations are clustered separately
# metabolites are clustered using information from all relations
apply_clustering <- function(
  spss_list,
  correlations,
  dist_method,
  clust_method,
  clust_separate
) {
  if (clust_separate) {
    relation_levels <- lapply(
      spss_list,
      cluster_relation,
      dist_method = dist_method,
      clust_method = clust_method
    ) %>%
      unlist() %>%
      unname()
  } else {
    relation_levels <- cluster_relation(
      correlations,
      dist_method,
      clust_method
    )
  }
  correlations$Relation <- factor(
    correlations$Relation,
    levels = relation_levels
  )

  corr <- extract_corr(correlations)
  metabolite_order <- hclust(
    dist(t(corr), method = dist_method),
    method = clust_method
  )$order
  metabolite_levels <- levels(as.factor(correlations$Metabolite))[
    metabolite_order
  ]
  correlations$Metabolite <- factor(
    correlations$Metabolite,
    levels = metabolite_levels
  )

  correlations
}

transform_correlations <- function(
  spss_list,
  clustering,
  dist_method = "euclidean",
  clust_method = "complete",
  clust_separate = TRUE
) {
  spss_list <- lapply(spss_list, transform_data)

  correlations <- as.data.frame(bind_rows(spss_list))

  if (
    nrow(unique(correlations[, c("Relation", "Metabolite")])) !=
      nrow(correlations)
  ) {
    stop(
      "There are multiple correlations for a single combination of metabolite and relation"
    )
  }

  if (clustering) {
    correlations <- apply_clustering(
      spss_list,
      correlations,
      dist_method,
      clust_method,
      clust_separate
    )
  } else {
    relation_levels <- lapply(spss_list, function(x) {
      rev(levels(as.factor((x$Relation))))
    }) %>%
      unlist() %>%
      unname()
    correlations$Relation <- factor(
      correlations$Relation,
      levels = relation_levels
    )
  }
  correlations
}
