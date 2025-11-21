# Rhaikonen
# 20221114
# Mediation with same data

# example of mediation code

#vsv
# result = asso_vsv
# for (i in 1:nrow(result)) {
#   cor = cor.test(
#     diet[, as.character(result$diet[i])],
#     vsv[, as.character(result$vSVs[i])],
#     method = "spearman"
#   )
#   result$Cor_diet_sv[i] = cor$estimate
#   result$Pval_diet_sv[i] = cor$p.value
# }
# result$Qval_diet_sv = p.adjust(result$Pval_diet_sv, method = "BH")
# result = result[which(result$Qval_diet_sv < 0.05), ]
# result = result[which(result$Pval_delta_vsv < 0.05), ] #87
# for (i in 1:nrow(result)) {
#   data = data.frame(cbind(
#     diet[, as.character(result$diet[i])],
#     meta[, as.character(result$meta[i])],
#     vsv[, as.character(result$vSVs[i])]
#   ))
#   data = na.omit(data)
#   #diet influence meta through microbiome
#   colnames(data) = c("X", "Y", "M")
#   model.m = lm(M ~ X, data)
#   model.y = lm(Y ~ X + M, data)
#   summary = summary(mediate(
#     model.m,
#     model.y,
#     treat = "X",
#     mediator = "M",
#     boot = T,
#     sims = 1000
#   ))
#   result$Pval_mediate[i] = summary$d.avg.p
#   result$Pval_direct[i] = summary$z.avg.p
#   #inverse mediate
#   colnames(data) = c("X", "M", "Y")
#   model.m = lm(M ~ X, data)
#   model.y = lm(Y ~ X + M, data)
#   summary = summary(mediate(
#     model.m,
#     model.y,
#     treat = "X",
#     mediator = "M",
#     boot = T,
#     sims = 1000
#   ))
#   result$Pval_mediate_inverse[i] = summary$d.avg.p
#   result$Pval_direct_inverse[i] = summary$z.avg.p
# }
# result$Qval_mediate = p.adjust(result$Pval_mediate, method = "BH")
# result$Qval_mediate_inverse = p.adjust(
#   result$Pval_mediate_inverse,
#   method = "BH"
# )
# result = result[
#   which(
#     result$Qval_mediate < 0.05 &
#       result$Pval_mediate_inverse > 0.05 |
#       result$Pval_mediate > 0.05 & result$Qval_mediate_inverse < 0.05
#   ),
# ]
# result = merge(annotation[, c(1, 12:19)], result, by = "meta", all = F)
# write.table(
#   result,
#   file = "../result/medication_diet_impact_meta_through_vSV_FDR.txt",
#   quote = F,
#   sep = "\t",
#   row.names = F
# )
#

##############################################################################################################################
##############################################################################################################################
# first inport the files
# browseVignettes("notame")
library(notame)

# path <- "F:/Post doc/2020 SAME/Food_data/"
# path <- "SAME_project/"
path <- "./data/"

#Read data (note: assumption is that the data contains signals from more than one mode)
data <- read_from_excel(
  file = paste0(path, "All_identified_saliva_for_proteomics.xlsx"),
  sheet = 1,
  split_by = c("Ion_mode")
)

#Construct metabosets
modes <- construct_metabosets(
  exprs = data$exprs,
  pheno_data = data$pheno_data,
  feature_data = data$feature_data
)
merged <- merge_metabosets(modes)
# Chacge the name accordingly
pData(merged)$Sample_ID <- pData(merged)$Check
sampleNames(merged) <- pData(merged)$Check


# food data from elsewhere
extra_data_food <- openxlsx::read.xlsx(paste0(
  path,
  "SAME_food_groups_metadata_curated_AK_VK.xlsx"
))
extra_data_food2 <- data.frame(
  extra_data_food$Sample_ID,
  lapply(extra_data_food[2:71], as.numeric)
)
colnames(extra_data_food2)[1] <- "Sample_ID"
diet <- extra_data_food2
rownames(diet) <- diet$Sample_ID
diet <- diet[, -1]

# The food data is not perfect so need to continue with samples that exist
# in both food data and metabolites data
sub_ms <- merged[, extra_data_food2$Sample_ID]
metab <- as.data.frame(t(exprs(sub_ms)))

# and last for bacteria
View(fData(sub_ms))
View(pData(sub_ms))
bacteria <- pData(sub_ms)[c(12:216)]
temp <- rownames(bacteria)
bacteria <- data.frame(lapply(bacteria, as.numeric))
rownames(bacteria) <- temp
#
# need to make three data frames for diet, metabolites and bacteria
# and also result section that interprets between
result <- expand.grid(
  "Metab" = colnames(metab),
  "Diet" = colnames(diet),
  "Bacu" = colnames(bacteria)
)
res_met_diet <- expand.grid("Metab" = colnames(metab), "Diet" = colnames(diet))
res_met_bac <- expand.grid(
  "Metab" = colnames(metab),
  "Bacu" = colnames(bacteria)
)
res_diet_bac <- expand.grid(
  "Diet" = colnames(diet),
  "Bacu" = colnames(bacteria)
)


# First calculate the correlations
i <- 2
cl <- makeCluster(13)
registerDoParallel(cl)
# correlation between metabolites and diet
cor_results <- foreach::foreach(
  i = seq_len(nrow(res_met_diet)),
  .combine = rbind
) %dopar%
  {
    x_tmp = as.character(res_met_diet$Diet[i])
    y_tmp = as.character(res_met_diet$Metab[i])
    cor_tmp <- NULL
    tryCatch(
      {
        cor_tmp <- cor.test(
          diet[, x_tmp],
          metab[, y_tmp],
          method = "spearman",
          exact = F
        )
      },
      error = function(e) {
        cat(paste0(x_tmp, " vs ", y_tmp, ": ", e$message, "\n"))
      }
    )

    data.frame(
      X = x_tmp,
      Y = y_tmp,
      Correlation_coefficient = cor_tmp$estimate,
      Correlation_P = cor_tmp$p.value,
      stringsAsFactors = FALSE
    )
  }
stopCluster(cl)
# adjust p values
flags <- rep(NA_character_, nrow(cor_results))
cor_results <- adjust_p_values(cor_results, flags)
res_met_diet <- cor_results
colnames(res_met_diet) <- c(
  "Diet",
  "Metab",
  "Cor_diet_metab",
  "Pval_diet_metab",
  "Qval_diet_metab"
)
#
#
#
cl <- makeCluster(13)
registerDoParallel(cl)
# correlation between metabolites and bacteria
res_met_bac <- foreach::foreach(
  i = seq_len(nrow(res_met_bac)),
  .combine = rbind
) %dopar%
  {
    x_tmp = as.character(res_met_bac$Bacu[i])
    y_tmp = as.character(res_met_bac$Metab[i])
    cor_tmp <- NULL
    tryCatch(
      {
        cor_tmp <- cor.test(
          bacteria[, x_tmp],
          metab[, y_tmp],
          method = "spearman",
          exact = F
        )
      },
      error = function(e) {
        cat(paste0(x_tmp, " vs ", y_tmp, ": ", e$message, "\n"))
      }
    )

    data.frame(
      X = x_tmp,
      Y = y_tmp,
      Correlation_coefficient = cor_tmp$estimate,
      Correlation_P = cor_tmp$p.value,
      stringsAsFactors = FALSE
    )
  }
stopCluster(cl)
# adjust p values
flags <- rep(NA_character_, nrow(res_met_bac))
res_met_bac <- adjust_p_values(res_met_bac, flags)
colnames(res_met_bac) <- c(
  "Bacu",
  "Metab",
  "Cor_bacu_metab",
  "Pval_bacu_metab",
  "Qval_bacu_metab"
)
#############################################################################
#############################################################################
cl <- makeCluster(13)
registerDoParallel(cl)
# correlation between diet and bacteria
res_diet_bac <- foreach::foreach(
  i = seq_len(nrow(res_diet_bac)),
  .combine = rbind
) %dopar%
  {
    x_tmp = as.character(res_diet_bac$Bacu[i])
    y_tmp = as.character(res_diet_bac$Diet[i])
    cor_tmp <- NULL
    tryCatch(
      {
        cor_tmp <- cor.test(
          bacteria[, x_tmp],
          diet[, y_tmp],
          method = "spearman",
          exact = F
        )
      },
      error = function(e) {
        cat(paste0(x_tmp, " vs ", y_tmp, ": ", e$message, "\n"))
      }
    )

    data.frame(
      X = x_tmp,
      Y = y_tmp,
      Correlation_coefficient = cor_tmp$estimate,
      Correlation_P = cor_tmp$p.value,
      stringsAsFactors = FALSE
    )
  }
stopCluster(cl)
# adjust p values
flags <- rep(NA_character_, nrow(res_diet_bac))
res_diet_bac <- adjust_p_values(res_diet_bac, flags)
colnames(res_diet_bac) <- c(
  "Bacu",
  "Diet",
  "Cor_bacu_diet",
  "Pval_bacu_diet",
  "Qval_bacu_diet"
)


# Merge all data to one
colnames(result)
data_merge1 <- result[, -c(4:5)]
data_merge1 <- merge(data_merge1, res_diet_bac, by = c("Bacu", "Diet"))
data_merge1 <- merge(data_merge1, res_met_bac, by = c("Metab", "Bacu"))
data_merge1 <- merge(data_merge1, res_met_diet, by = c("Metab", "Diet"))

# saveRDS(data_merge1, file = "SAME_project/Data/correlation_for_mediation.rds")
result <- readRDS(file = "SAME_project/Data/correlation_for_mediation.rds")
# Take the ones with good correlations

result2 <- result[which(result$Qval_bacu_diet < 0.05), ]
result2 <- result2[which(result2$Qval_bacu_metab < 0.05), ]

install.packages("mediation")
library(mediation)

temp2 <- data.frame(NA)
i <- 2
for (i in 1:nrow(result2)) {
  #diet influence meta through microbiome
  data <- data.frame(cbind(
    diet[, as.character(result2$Diet[i])], # diet data
    metab[, as.character(result2$Metab[i])], # metabolite data
    bacteria[, as.character(result2$Bacu[i])]
  )) # microbiome data

  colnames(data) = c("X", "Y", "M")
  model.m = lm(M ~ X, data)
  model.y = lm(Y ~ X + M, data)
  summary = summary(mediate(
    model.m,
    model.y,
    treat = "X",
    mediator = "M",
    boot = T,
    sims = 1000
  ))
  result2$Pval_mediate[i] = summary$d.avg.p
  result2$Pval_direct[i] = summary$z.avg.p
  #inverse mediate
  colnames(data) = c("X", "M", "Y")
  model.m = lm(M ~ X, data)
  model.y = lm(Y ~ X + M, data)
  summary = summary(mediate(
    model.m,
    model.y,
    treat = "X",
    mediator = "M",
    boot = T,
    sims = 1000
  ))
  result2$Pval_mediate_inverse[i] = summary$d.avg.p
  result2$Pval_direct_inverse[i] = summary$z.avg.p
}

result2$Qval_mediate = p.adjust(result2$Pval_mediate, method = "BH")
result2$Qval_mediate_inverse = p.adjust(
  result2$Pval_mediate_inverse,
  method = "BH"
)

result3 <- result2[
  which(
    result2$Qval_mediate < 0.05 &
      result2$Pval_mediate_inverse > 0.05 |
      result2$Pval_mediate > 0.05 & result2$Qval_mediate_inverse < 0.05
  ),
]
saveRDS(result3, file = "SAME_project/Data/Results_mediation.rds")

# trying to illustrate the results
library(ggplot2)
# install.packages("ggalluvial")
library(ggalluvial)
library(gridExtra)
#diet-microbe-meta
net <- result3[
  which(result3$Qval_mediate < 0.05 & result3$Pval_mediate_inverse > 0.05),
]
net$fre = 1
p = ggplot(
  net,
  aes(axis1 = net$Diet, axis2 = net$Bacu, axis3 = net$Metab, y = net$fre)
) +
  scale_x_discrete(limits = c("Diet", "Microbiome", "Meta")) +
  geom_alluvium(aes(fill = net$Metab), cex = 0.1) +
  geom_stratum() +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 5),
    axis.title = element_text(size = 6),
    panel.grid = element_blank()
  ) +
  geom_text(stat = "stratum", cex = 2, aes(label = after_stat(stratum)))
p

# pdf("../figure/fig_mediation_10linkages_sankey.pdf",useDingbats = F)
# grid.arrange(p,ncol=2,nrow = 11)
# dev.off()

#diet-meta-microbe
net = result3[
  which(result3$Qval_mediate > 0.05 & result3$Qval_mediate_inverse < 0.05),
]
net$fre = 1
p2 = ggplot(
  net,
  aes(axis1 = net$Diet, axis2 = net$Metab, axis3 = net$Bacu, y = net$fre)
) +
  scale_x_discrete(limits = c("Diet", "Meta", "Microbiome")) +
  geom_alluvium(aes(fill = net$Metab), cex = 0.1) +
  geom_stratum() +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 5),
    axis.title = element_text(size = 6),
    panel.grid = element_blank()
  ) +
  geom_text(stat = "stratum", cex = 2, aes(label = after_stat(stratum)))
p2

# pdf("../figure/fig_mediation_185linkages_sankey.pdf",useDingbats = F)
# grid.arrange(p,ncol=2,nrow = 1)
# dev.off()
