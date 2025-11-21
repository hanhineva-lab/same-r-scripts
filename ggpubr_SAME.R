# Install and load ggpubr package

install.packages("ggpubr")
library(ggpubr)
library(openxlsx)
library(notame)

# Set working folder where data is located

path <- "F:/Post doc/2020 SAME/"

data <- read.xlsx(paste0(path, "All_identified_for_16S.xlsx"), sheet = 4)

#data$Time[data$Time == "1"] <- "Baseline"
#data$Time[data$Time == "3"] <- "Intervention 1"
#data$Time[data$Time == "5"] <- "Intervention 2"
#data$Time <- factor(data$Time, levels = c("Baseline", "Intervention 1", "Intervention 2"))

# Scatterplot for correlation

ggscatter(
  df,
  x = "Piperine",
  y = "Desulfobulbus_sp._HMT_041",
  add = "reg.line", # Add regression line
  conf.int = TRUE, # Add confidence interval
  add.params = list(color = "blue", fill = "lightgray")
) #+
#       stat_cor(method = "pearson", label.x = 3, label.y = 30)  # Add correlation coefficient

# Line plot with error bars

p <- ggline(
  data,
  x = "month",
  y = "(Iso)valerylcarnitine",
  add = c("mean_se"),
  palette = "npg",
  main = "(Iso)valerylcarnitine",
  ylab = "Signal area, counts",
  xlab = "Month"
)

p <- ggline(
  data,
  x = "month",
  y = "Proline_betaine",
  add = c("mean_se"),
  palette = "npg",
  main = "Proline betaine",
  ylab = "Signal area, counts",
  xlab = "Month",
  ylim = c(0, 2900000)
)

p <- ggline(
  data,
  x = "month",
  y = "Trigonelline",
  add = c("mean_se"),
  palette = "npg",
  main = "Trigonelline",
  ylab = "Signal area, counts",
  xlab = "Month",
  ylim = c(0, 320000)
)

p <- ggline(
  data,
  x = "month",
  y = "Caffeine",
  add = c("mean_se"),
  palette = "npg",
  main = "Caffeine",
  ylab = "Signal area, counts",
  xlab = "Month",
  ylim = c(0, 320000000)
)

# Line plot with error bars and y-axis starting from 0

p <- ggline(
  data,
  x = "Time",
  y = "Propionylcarnitine_(C3)",
  color = "Intervention",
  add = c("mean_se"),
  palette = "npg",
  main = "Propionylcarnitine (C3)",
  ylab = "Signal area, counts",
  xlab = FALSE,
  ylim = c(0, 650000)
)

# Line plot with error bars and dots for individual values

p <- ggline(
  data,
  x = "Time",
  y = "Propionylcarnitine_(C3)",
  color = "Intervention",
  add = c("mean_se", "jitter"),
  palette = "npg",
  main = "Propionylcarnitine (C3)",
  ylab = "Signal area, counts",
  xlab = FALSE,
  ylim = c(0, 1500000)
)

# Line plot with error bars and dots for individual values

p <- ggline(
  data,
  x = "Time",
  y = "Propionylcarnitine_(C3)",
  color = "Intervention",
  add = c("mean_se", "dotplot"),
  palette = "npg",
  main = "Propionylcarnitine (C3)",
  ylab = "Signal area, counts",
  xlab = FALSE
)

# Line plot with error bars and violins

p <- ggline(
  data,
  x = "month",
  y = "(Iso)valerylcarnitine",
  add = c("mean_se", "violin"),
  palette = "npg",
  main = "(Iso)valerylcarnitine",
  ylab = "Signal area, counts",
  xlab = "Month"
)

p <- ggline(
  data,
  x = "month",
  y = "Proline_betaine",
  add = c("mean_se", "violin"),
  palette = "npg",
  main = "Proline betaine",
  ylab = "Signal area, counts",
  xlab = "Month"
)

# Line plot with error bars and violins; y-axis limits to cut off outliers

p <- ggline(
  data,
  x = "Time",
  y = "Propionylcarnitine_(C3)",
  color = "Intervention",
  add = c("mean_se", "violin"),
  palette = "npg",
  main = "Propionylcarnitine (C3)",
  ylab = "Signal area, counts",
  xlab = FALSE,
  ylim = c(0, 1150000)
)

# Save plot

save_plot(
  p,
  file = paste0(path, "line_plot_error_bars_caffeine.pdf"),
  width = 5,
  height = 5
)
