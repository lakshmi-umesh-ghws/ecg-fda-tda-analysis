# Required packages:
# install.packages("fda")
# install.packages("TDA")
# install.packages("ggplot2")
# install.packages("fda.usc") 
# install.packages("rstudioapi")

# LOAD LIBRARIES

library(fda)
library(TDA)
library(ggplot2)
library(fda.usc)


# Set working directory to the folder where this script is saved
if (requireNamespace("rstudioapi", quietly = TRUE)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# LOAD ECG DATA
# Use full dataset if available.
# Otherwise use the small sample dataset for GitHub.

if (file.exists("../data/raw/balanced_ecg_beats.csv")) {
  ecg_data <- read.csv("../data/raw/balanced_ecg_beats.csv")
  message("Full dataset loaded from data/raw/")
} else if (file.exists("../data/sample/sample_ecg_beats.csv")) {
  ecg_data <- read.csv("../data/sample/sample_ecg_beats.csv")
  message("Sample dataset loaded from data/sample/")
} else {
  stop("No ECG data file found. Please place the full dataset in data/raw/ or use the sample dataset in data/sample/.")
}

# CHECK DATA

dim(ecg_data)
table(ecg_data$class)
head(ecg_data[,1:10])


# EXTRACT ECG MATRIX

# Metadata columns are removed; only ECG amplitude values are kept.
ecg_matrix <- as.matrix(
  ecg_data[, 5:ncol(ecg_data)]
)

# Check dimensions
dim(ecg_matrix)

# CREATE TIME GRID
# All heartbeat curves are represented on the common interval [0, 1].

time_grid <- seq(
  0,
  1,
  length.out = 250
)

head(time_grid)

# CREATE B-SPLINE BASIS
# B-splines are used to smooth ECG curves.

nbasis <- 35

basis_obj <- create.bspline.basis(
  rangeval = c(0, 1),
  nbasis = nbasis
)

basis_obj

# SMOOTH ECG CURVES

# fda expects observations as columns:
# rows = time points, columns = heartbeats
ecg_matrix_t <- t(ecg_matrix)

lambda <- 0.001

fd_par <- fdPar(
  basis_obj,
  Lfdobj = 2,
  lambda = lambda
)

smooth_obj <- smooth.basis(
  argvals = time_grid,
  y = ecg_matrix_t,
  fdParobj = fd_par
)

ecg_fd <- smooth_obj$fd

ecg_fd

# MEAN ECG CURVES: NORMAL VS ABNORMAL

ecg_smooth_values <- eval.fd(time_grid, ecg_fd)

normal_idx <- ecg_data$class == "Normal"
abnormal_idx <- ecg_data$class == "Abnormal"

mean_normal <- rowMeans(ecg_smooth_values[, normal_idx])
mean_abnormal <- rowMeans(ecg_smooth_values[, abnormal_idx])

plot(
  time_grid, mean_normal,
  type = "l",
  lwd = 2,
  col = "blue",
  xlab = "Normalized time",
  ylab = "Amplitude",
  main = "Mean ECG Curves: Normal vs Abnormal"
)

lines(time_grid, mean_abnormal, col = "red", lwd = 2)

abline(h = 0, lty = 2)

legend(
  "topright",
  legend = c("Normal", "Abnormal"),
  col = c("blue", "red"),
  lwd = 2
)

# FUNCTIONAL PCA
# To identify the main patterns of variation
fpca_res <- pca.fd(
  ecg_fd,
  nharm = 3
)

# Variance explained
variance_explained <-
  fpca_res$varprop * 100


variance_explained  

# FPCA SCORE PLOT

scores <- fpca_res$scores

plot(
  scores[,1],
  scores[,2],
  col = ifelse(
    ecg_data$class == "Normal",
    "blue",
    "red"
  ),
  pch = 16,
  xlab = "PC1",
  ylab = "PC2",
  main = "FPCA Scores"
)

legend(
  "topright",
  legend = c("Normal", "Abnormal"),
  col = c("blue", "red"),
  pch = 16
)

# FPCA HARMONICS

par(mfrow = c(1,3))

plot(
  fpca_res$harmonics[1],
  main = "First Harmonic"
)

plot(
  fpca_res$harmonics[2],
  main = "Second Harmonic"
)

plot(
  fpca_res$harmonics[3],
  main = "Third Harmonic"
)

par(mfrow = c(1,1))

# FUNCTIONAL DEPTH ANALYSIS

# A balanced subset of 1000 normal and 1000 abnormal beats
# is used to reduce computational cost in functional depth analysis.

set.seed(123)

normal_ids <- which(ecg_data$class == "Normal")
abnormal_ids <- which(ecg_data$class == "Abnormal")

normal_sample_ids <- sample(normal_ids, 1000)
abnormal_sample_ids <- sample(abnormal_ids, 1000)

depth_ids <- c(normal_sample_ids, abnormal_sample_ids)

depth_matrix <- ecg_smooth_values[, depth_ids]

depth_class <- ecg_data$class[depth_ids]

# fda.usc expects curves in rows and time points in columns
depth_fdata <- fdata(
  t(depth_matrix),
  argvals = time_grid
)

depth_values <- depth.mode(depth_fdata)$dep

depth_df <- data.frame(
  class = depth_class,
  depth = depth_values
)

boxplot(
  depth ~ class,
  data = depth_df,
  col = c("red", "blue"),
  main = "Functional Depth: Normal vs Abnormal",
  xlab = "Class",
  ylab = "Depth"
)

wilcox.test(
  depth ~ class,
  data = depth_df
)

# SELECT REPRESENTATIVE ECG CURVES

normal_curve <-
  ecg_smooth_values[, normal_ids[1]]

abnormal_curve <-
  ecg_smooth_values[, abnormal_ids[1]]

plot(
  time_grid,
  normal_curve,
  type = "l",
  col = "blue",
  lwd = 2,
  main = "Representative Normal ECG",
  xlab = "Time",
  ylab = "Amplitude"
)

plot(
  time_grid,
  abnormal_curve,
  type = "l",
  col = "red",
  lwd = 2,
  main = "Representative Abnormal ECG",
  xlab = "Time",
  ylab = "Amplitude"
)

# ECG POINT CLOUDS
# ECG curves are represented as time-amplitude point clouds.

normal_cloud <- cbind(
  time_grid,
  normal_curve
)

abnormal_cloud <- cbind(
  time_grid,
  abnormal_curve
)

# Visualize point clouds

plot(
  normal_cloud,
  col = "blue",
  pch = 16,
  main = "Normal ECG Point Cloud",
  xlab = "Time",
  ylab = "Amplitude"
)

plot(
  abnormal_cloud,
  col = "red",
  pch = 16,
  main = "Abnormal ECG Point Cloud",
  xlab = "Time",
  ylab = "Amplitude"
)                     

# PERSISTENT HOMOLOGY
# Alpha-complex persistent homology is computed.

normal_diag <- alphaComplexDiag(
  X = normal_cloud,
  maxdimension = 1,
  library = "GUDHI",
  printProgress = FALSE
)

abnormal_diag <- alphaComplexDiag(
  X = abnormal_cloud,
  maxdimension = 1,
  library = "GUDHI",
  printProgress = FALSE
)

par(mfrow = c(1,2))

plot(
  normal_diag[["diagram"]],
  main = "Persistence Diagram: Normal ECG"
)

plot(
  abnormal_diag[["diagram"]],
  main = "Persistence Diagram: Abnormal ECG"
)

# STATISTICAL COMPARISON OF DEPTHS
# Statistical tests validate the FDA-based group differences.

normal_depth <- depth_df$depth[
  depth_df$class == "Normal"
]

abnormal_depth <- depth_df$depth[
  depth_df$class == "Abnormal"
]

test_result <- t.test(
  normal_depth,
  abnormal_depth
)

print(test_result)

# -----------------------------------
# SAVE IMPORTANT PLOTS
# -----------------------------------

# Create a folder named "plots" if it does not already exist
if (!dir.exists("plots")) {
  dir.create("plots")
}

# Figure 1: Mean ECG Curves
png("plots/figure1_mean_ecg_curves.png", width = 800, height = 600)

plot(
  time_grid, mean_normal,
  type = "l",
  lwd = 2,
  col = "blue",
  xlab = "Normalized time",
  ylab = "Amplitude",
  main = "Mean ECG Curves: Normal vs Abnormal"
)

lines(time_grid, mean_abnormal, col = "red", lwd = 2)
abline(h = 0, lty = 2)

legend(
  "topright",
  legend = c("Normal", "Abnormal"),
  col = c("blue", "red"),
  lwd = 2
)

dev.off()


# Figure 2: FPCA Score Plot
png("plots/figure2_fpca_scores.png", width = 800, height = 600)

plot(
  scores[,1],
  scores[,2],
  col = ifelse(ecg_data$class == "Normal", "blue", "red"),
  pch = 16,
  xlab = "PC1",
  ylab = "PC2",
  main = "FPCA Scores"
)

legend(
  "topright",
  legend = c("Normal", "Abnormal"),
  col = c("blue", "red"),
  pch = 16
)

dev.off()


# Figure 3: FPCA Harmonics
png("plots/figure3_fpca_harmonics.png", width = 1000, height = 400)

par(mfrow = c(1,3))

plot(fpca_res$harmonics[1], main = "First Harmonic")
plot(fpca_res$harmonics[2], main = "Second Harmonic")
plot(fpca_res$harmonics[3], main = "Third Harmonic")

par(mfrow = c(1,1))

dev.off()


# Figure 4: Functional Depth Boxplot
png("plots/figure4_functional_depth.png", width = 800, height = 600)

boxplot(
  depth ~ class,
  data = depth_df,
  col = c("red", "blue"),
  main = "Functional Depth: Normal vs Abnormal",
  xlab = "Class",
  ylab = "Depth"
)

dev.off()


# Figure 5: Persistence Diagrams
png("plots/figure5_persistence_diagrams.png", width = 1000, height = 500)

par(mfrow = c(1,2))

plot(
  normal_diag[["diagram"]],
  main = "Persistence Diagram: Normal ECG"
)

plot(
  abnormal_diag[["diagram"]],
  main = "Persistence Diagram: Abnormal ECG"
)

par(mfrow = c(1,1))

dev.off()
