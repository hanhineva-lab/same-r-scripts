# PCA
# SAME

library(ggbiplot)
library(stats)
library(ggplot2)
library(dplyr)
library(babynames)
library(ggrepel)
library(tidyr)
library(microViz)

# Define path
path <- file.path(".", "data")

values <- data$exprs
values <- t(values)

# Need to remove zero variable columns!
values <- values[, which(apply(values, 2, var) != 0)]

dim(values)
PCA1 <- prcomp(values, center = T, scale. = T)

summary(PCA1)
plot <- ggbiplot(
  PCA1,
  var.axes = F,
  groups = data$pheno_data[["Subject_ID"]],
  ellipse = T
) +
  theme_bw()

plot + geom_line(aes(group = data$pheno_data[["Subject_ID"]]))

interaction(data$pheno_data[["month"]], data$pheno_data[["Subject_ID"]])


(inherits(pcobj, "prcomp"))
{
  nobs.factor <- sqrt(nrow(PCA1$x) - 1)
  d <- PCA1$sdev
  u <- sweep(PCA1$x, 2, 1 / (d * nobs.factor), FUN = "*")
  v <- PCA1$rotation
}

choices <- pmin(1:2, ncol(u))
df.u <- as.data.frame(sweep(u[, choices], 2, d[choices]^0, FUN = "*"))
v <- sweep(v, 2, d^1, FUN = "*")
df.v <- as.data.frame(v[, choices])
names(df.u) <- c("xvar", "yvar")
names(df.v) <- names(df.u)
df.u <- df.u * nobs.factor
########
########

r <- sqrt(qchisq(0.69, df = 2)) * prod(colMeans(df.u^2))^(1 / 4)
v.scale <- rowSums(v^2)
df.v <- r * df.v / sqrt(max(v.scale))
u.axis.labs <- paste("standardized PC", choices, sep = "")
u.axis.labs <- paste(
  u.axis.labs,
  sprintf(
    "(%0.1f%% explained var.)",
    100 * PCA1$sdev[choices]^2 / sum(PCA1$sdev^2)
  )
)
df.u$labels <- data$pheno_data[["Check"]]

df.u$groups <- data$pheno_data[["Subject_ID"]]
df.u$month <- data$pheno_data[["month"]]

df.v$varname <- rownames(v)
df.v$angle <- with(df.v, (180 / pi) * atan(yvar / xvar))
df.v$hjust <- with(df.v, (1 - 1.5 * sign(xvar)) / 2)

df.u <- df.u_original
df.u$analysis <- str_sub(data[["pheno_data"]][["Sample"]], start = 5, end = 5)
df.u <- df.u[order(df.u$analysis), ]

g <- ggplot(
  data = df.u,
  aes(x = xvar, y = yvar, colour = groups, label = analysis)
) +
  xlab(u.axis.labs[1]) +
  ylab(u.axis.labs[2]) +
  coord_equal()
g <- g + geom_point(aes(color = groups), alpha = 1)

pdf(
  file.path(path, file.path("Figure", "Individual_monthly_PCA", "Fig.pdf")),
  width = 6,
  height = 8
)
for (temp in 1:length(levels(df.u$groups))) {
  plot(
    g +
      geom_path(
        data = df.u[df.u$groups %in% temp, ],
        aes(),
        arrow = grid::arrow(length = grid::unit(5, units = "mm"))
      ) +
      geom_text(
        data = df.u[df.u$groups %in% temp, ],
        aes(label = month, vjust = 1, hjust = 1)
      )
  )
}
dev.off()

temp <- c(12, 9, 6, 1)
g +
  geom_path(
    data = .data[.data$groups %in% temp, ],
    aes(),
    arrow = grid::arrow(length = grid::unit(5, units = "mm"))
  ) +
  geom_text(
    data = .data[.data$groups %in% temp, ],
    aes(label = month, vjust = 1, hjust = 1)
  )

df.u[df.u$groups == 1, "xvar"]

add_paths(ggplot = g, id_var = "groups", id_values = c(1, 20, 13))

# Save plots
pdf(file, width = 6, height = 8)

for (i in seq_len(nrow(object))) {
  if (i %% 500 == 0) {
    cat(paste0("Iteration ", i, "/", nrow(object), "\n"))
  }
  fname <- Biobase::featureNames(object)[i]
  p <- ggplot(data, aes_string(x = x, y = fname, color = color)) +
    geom_boxplot(position = position_dodge(0.6), width = 0.5) +
    stat_summary(
      fun.data = mean_se,
      geom = "point",
      shape = 18,
      size = 3,
      position = position_dodge(0.6)
    ) +
    color_scale +
    labs(
      title = fData(object)[i, title],
      subtitle = fData(object)[i, subtitle],
      y = "Abundance"
    ) +
    theme_bw()
  plot(p)
}
dev.off()


########################################################
########################################################
orbit.data <- structure(
  list(
    Year = c(
      2006L,
      2006L,
      2007L,
      2007L,
      2008L,
      2008L,
      2009L,
      2009L,
      2010L,
      2010L,
      2011L,
      2011L,
      2012L,
      2012L,
      2013L,
      2013L,
      2014L,
      2014L
    ),
    Subj = structure(
      c(
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L,
        2L,
        1L
      ),
      .Label = c("TMC", "HMC"),
      class = "factor"
    ),
    OPM = c(
      0.088,
      0.09,
      0.095,
      0.078,
      0.085,
      0.08,
      -0.023,
      0.019,
      0.009,
      0.043,
      0.025,
      0.065,
      0.0199,
      0.029,
      0.06,
      0.055,
      0.088,
      0.065
    ),
    Invt = c(
      14.5,
      10.3,
      13.8,
      10,
      13.3,
      9.5,
      12.3,
      8,
      13.5,
      8,
      14.3,
      10,
      13.2,
      8.5,
      13.8,
      9.5,
      13.8,
      9.75
    )
  ),
  .Names = c("Year", "Subj", "OpM", "INVT"),
  class = "data.frame",
  row.names = c(NA, -18L)
)
orbit.plot <- ggplot(
  orbit.data,
  aes(x = OpM, y = INVT, colour = Subj, label = Year)
) +
  geom_point(size = 7, shape = 20)

########################################################
########################################################
df <- data.frame(
  Groupe = rep(c("A", "B"), 4),
  Period = gl(4, 2, 8, c("t0", "t1", "t2", "t3", "t4")),
  rate = c(0.83, 0.96, 0.75, 0.93, 0.67, 0.82, 0.65, 0.73)
)

# Create new grouping variable
df$grp <- c(1, 2)[df$Period %in% c("t2", "t3", "t4") + 1L]

# Create the plot and use the interaction between 'Group' and 'grp' as group
ggplot(
  df,
  aes(
    x = Period,
    y = rate,
    group = interaction(Groupe, grp),
    colour = Groupe,
    shape = Groupe
  )
) +
  geom_line(size = 1.2) +
  geom_point(size = 5)

interaction(df$Groupe, df$grp)


#########################################################
#########################################################

# data
data_baby <- babynames %>%
  filter(name %in% c("Ashley", "Amanda")) %>%
  filter(sex == "F") %>%
  filter(year > 1970) %>%
  select(year, name, n) %>%
  spread(key = name, value = n, -1)

# plot
data_baby %>%
  ggplot(aes(x = Amanda, y = Ashley, label = year)) +
  geom_point() +
  geom_segment(aes(
    xend = c(tail(Amanda, n = -1), NA),
    yend = c(tail(Ashley, n = -1), NA)
  ))

c(tail(data_baby$Amanda, n = -1), NA)

add_paths()
