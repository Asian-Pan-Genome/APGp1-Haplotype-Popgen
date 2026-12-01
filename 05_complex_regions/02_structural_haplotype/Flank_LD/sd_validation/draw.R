library(ggplot2)
library(ggExtra)
library(patchwork)

# Usage: Rscript plot.R input.tsv
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript plot.R input.tsv")
}

input_file <- args[1]

sep <- if (grepl("\\.csv$", input_file, ignore.case = TRUE)) {
  ","
} else {
  "\t"
}

df <- read.table(
  input_file,
  header = FALSE,
  sep = sep,
  check.names = FALSE
)

if (ncol(df) < 4) {
  stop("Input file must contain at least 4 columns")
}

x <- suppressWarnings(as.numeric(as.character(df[[2]])))
y <- suppressWarnings(as.numeric(as.character(df[[3]])))
z <- suppressWarnings(as.numeric(as.character(df[[4]])))

x_label <- colnames(df)[2]
y_label <- colnames(df)[3]
z_label <- colnames(df)[4]

valid <- is.finite(x) & is.finite(y) & is.finite(z) & (z > 0)

data <- data.frame(
  x = x[valid],
  y = y[valid],
  z = z[valid]
)

if (nrow(data) < 2 ||
    length(unique(data$x)) < 2 ||
    length(unique(data$y)) < 2) {
  stop("Insufficient valid data for plotting")
}

z_breaks <- c(1e4, 5e4, 1e5, 5e5, 1e6)
z_labels <- c("10k", "50k", "100k", "500k", "1m")
z_limits <- range(c(z_breaks, data$z))
my_theme <- theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

p_size <- ggplot(data, aes(x = x, y = y)) +
  geom_point(
    aes(size = z),
    color = "steelblue",
    alpha = 0.55
  ) +
  scale_size_continuous(
    trans = "log10",
    breaks = z_breaks,
    limits = z_limits,
    labels = z_labels,
    range = c(1, 4),
    name = z_label
  ) +
  labs(
    x = x_label,
    y = y_label
  ) +
  my_theme

p_size_marginal <- ggMarginal(
  p_size,
  type = "density",
  margins = "both",
  size = 5,
  fill = "skyblue",
  colour = "steelblue",
  alpha = 0.5
)

svg("scatter_size_logZ.svg", width = 7, height = 7)
print(p_size_marginal)
dev.off()

p_color <- ggplot(data, aes(x = x, y = y)) +
  geom_point(
    aes(color = z),
    size = 2,
    alpha = 0.75
  ) +
  scale_color_gradient(
    trans = "log10",
    breaks = z_breaks,
    labels = z_labels,
    low = "#2166AC",
    high = "#B2182B",
    name = z_label
  ) +
  labs(
    x = x_label,
    y = y_label
  ) +
  my_theme

p_color_marginal <- ggMarginal(
  p_color,
  type = "density",
  margins = "both",
  size = 5,
  fill = "skyblue",
  colour = "steelblue",
  alpha = 0.5
)

svg("scatter_color_logZ.svg", width = 7, height = 7)
print(p_color_marginal)
dev.off()

cat("Plots saved:\n")
cat("  scatter_size_logZ.svg\n")
cat("  scatter_color_logZ.svg\n")
