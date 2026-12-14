###############################################################################
# Project description:
# This R script contains the code used in the manuscript, R1 revision
# " Common vascular white matter lesions associate with heterogeneous grey
#   matter network alterations"
#
# Author: Guocheng Jiang
# Version: 3.2 (Last edits: Dec 7th 2026)
# R-version: 4.5.0
###############################################################################
# Load related libraries
library(car)
library(corrplot)
library(dplyr)
library(e1071)            # Statistical analysis for skewness, kurtosis.
library(future)           # R Parallel computing
library(future.apply)     # R Parallel computing
library(ggplot2)          # Data visualisation
library(igraph)           # For graph theory calculation and graph visual
library(magick)
library(patchwork)
library(progressr)        # For display of a progress bar
library(splines)          # Natural cubic spline regression
library(stringr)
library(tibble)
library(tidyr)

###############################################################################
# You may import your own datasheet here to use our script for SCN analysis.
older <- read.csv("~")

# Select a seed. The current seed used in the manuscript is generated use:
# as.numeric(Sys.time()). Default seed is "1794875403"
seed <- "1794875403"

# Datasheet format:
# | ID | Demographics | ROI volume 1 | ROI volume 2 | ... |

# In our dataset, we use the different names for the variables. You may map
# these names to match the column name of your own data or "Ctrl+F" to find
# and replace. The following code may be used for remapping
# Example command: colnames(older)[colnames(older) == "Old"] <- "New"

# Log-transformation and eTIV adjustment of WMH volume
# If your dataset contains zero WMH volume, please use "log1P" function.
# You may check use: all(older$WMH_vol_baseline_ml > 0, na.rm = TRUE)

wmh_model <- lm(log(WMH_vol_baseline_ml) ~ eTIV_baseline_L, data = older)
older$WMH_log_eTIV_resid <- residuals(wmh_model)

###############################################################################
# Function Definitions
# Usage note:
#    i). List your ROI column names and covariate in "Normalize_ROI_Volume"
#   ii). Customize the ROI name in the "GenerateNode_Residualized" function
#        Orders of the ROI does not matter here.
###############################################################################

# 1a. ROI Volume residualization for association cortices and subcortex from
# Harvard-Oxford Cortical and Subcortical Atlas.
Normalize_ROI_Volumes <- function(data) {
  
  roi_variables <- c(
    "Amyg_v",
    "Angular_GMV_bilateral",
    "Caud_v_1",
    "Central_opercular_cortex_GMV_bilateral",
    "ACC_GMV_bilateral",
    "PCC_GMV_bilateral",
    "Frontal_medial_cortex_GMV_bilateral",
    "Frontal_operculum_GMV_bilateral",
    "Frontal_Orbital_GMV_bilateral",
    "Frontal_Pole_GMV_bilateral",
    "Hipp_v",
    "Inferior_Frontal_opercularis_GMV_bilateral",
    "Inferior_Frontal_triangularis_GMV_bilateral",
    "Insula_GMV_bilateral",
    "Middle_Frontal_GMV_bilateral",
    "Pall_v",
    "Paracingulate_GMV_bilateral",
    "ParaHippo_ant_GMV_bilateral",
    "ParaHippo_post_GMV_bilateral",
    "Parietal_operculum_GMV_bilateral",
    "Planum_Polare_bilateral",
    "Precuneous_GMV_bilateral",
    "Puta_v",
    "Subcallosal_GMV_bilateral",
    "Superior_Frontal_GMV_bilateral",
    "Supramarginal_ant_GMV_bilateral",
    "Supramarginal_post_GMV_bilateral",
    "Thal_v_1",
    "NAcc_v",
    "Inferior_Temporal_Ant_GMV_bilateral",
    "Inferior_Temporal_Post_GMV_bilateral",
    "Inferior_Temporal_Tempocc_GMV_bilateral",
    "Superior_Temporal_ant_GMV_bilateral",
    "Superior_Temporal_post_GMV_bilateral",
    "Middle_Temporal_ant_GMV_bilateral",
    "Middle_Temporal_post_GMV_bilateral",
    "Middle_Temporal_tempocc_GMV_bilateral"
  )
  
  covariates <- c(
    "Age_baseline_imaging",
    "Sex_value",
    "eTIV_baseline_L",
    "vCSF_vol_ml",
    "Smoking_status_20116",
    "Diabetes",
    "BMI",
    "WHR",
    "PrimaryHypertension",
    "LipoproteinDisorders"
  )
  
  required_variables <- c(
    roi_variables,
    covariates
  )
  
  missing_variables <- setdiff(
    required_variables,
    names(data)
  )
  
  # Terminate execution if any required variables are missing,
  # and report their names for troubleshooting.
  if (length(missing_variables) > 0) {
    
    stop(
      paste0(
        "Missing variables: ",
        paste(
          missing_variables,
          collapse = ", "
        )
      )
    )
  }
  
  # Create a copy of the input data frame
  data_residualized <- data
  
  # Iterate through the ROI variables
  for (roi in roi_variables) {
    
    model_formula <- reformulate(termlabels = covariates, response = roi)
    model <- lm(formula = model_formula, data = data, na.action = na.exclude)
    data_residualized[[roi]] <- residuals(model)
  }
  
  # Return the residualized data frame
  return(data_residualized)
} 

# 1b. ROI Volume residualization for all regions (include sensorimotor) from
# Harvard-Oxford Cortical and Subcortical Atlas.
Normalize_ROI_Volumes_full_ROI <- function(data) {
  
  roi_variables <- c(
    "Amyg_v",
    "Angular_GMV_bilateral",
    "Caud_v_1",
    "Central_opercular_cortex_GMV_bilateral",
    "ACC_GMV_bilateral",
    "PCC_GMV_bilateral",
    "Frontal_medial_cortex_GMV_bilateral",
    "Frontal_operculum_GMV_bilateral",
    "Frontal_Orbital_GMV_bilateral",
    "Frontal_Pole_GMV_bilateral",
    "Hipp_v",
    "Inferior_Frontal_opercularis_GMV_bilateral",
    "Inferior_Frontal_triangularis_GMV_bilateral",
    "Insula_GMV_bilateral",
    "Middle_Frontal_GMV_bilateral",
    "Pall_v",
    "Paracingulate_GMV_bilateral",
    "ParaHippo_ant_GMV_bilateral",
    "ParaHippo_post_GMV_bilateral",
    "Parietal_operculum_GMV_bilateral",
    "Planum_Polare_bilateral",
    "Precuneous_GMV_bilateral",
    "Puta_v",
    "Subcallosal_GMV_bilateral",
    "Superior_Frontal_GMV_bilateral",
    "Supramarginal_ant_GMV_bilateral",
    "Supramarginal_post_GMV_bilateral",
    "Thal_v_1",
    "NAcc_v",
    "Inferior_Temporal_Ant_GMV_bilateral",
    "Inferior_Temporal_Post_GMV_bilateral",
    "Inferior_Temporal_Tempocc_GMV_bilateral",
    "Superior_Temporal_ant_GMV_bilateral",
    "Superior_Temporal_post_GMV_bilateral",
    "Middle_Temporal_ant_GMV_bilateral",
    "Middle_Temporal_post_GMV_bilateral",
    "Middle_Temporal_tempocc_GMV_bilateral",
    
    # Sensorimotor regions
    "Supp_Motor_GMV_bilateral",
    "Precentral_GMV_bilateral",
    "Cuneal_cortex_GMV_bilateral",
    "Intracalcarine_GMV_bilateral",
    "Lateral_occipital_inf_GMV_bilateral",
    "Lateral_occipital_sup_GMV_bilateral",
    "Lingual_GMV_bilateral",
    "Occipital_Fusiform_GMV_bilateral",
    "Occipital_Pole_GMV_bilateral",
    "PostcentralGyrus_Bilateral",
    "Superior_Parietal_GMV_bilateral",
    "Ventral_Striatum_GMV_bilateral",
    "Heschl_GMV_bilateral",
    "Temporal_Pole_GMV_bilateral",
    "Supracalcarine_cortex_GMV_bilateral",
    "Planum_Temporale_GMV_bilateral",
    "Temporal_Fusiform_cortex_Ant_GMV_bilateral",
    "Temporal_Fusiform_cortex_Post_GMV_bilateral",
    "Temporal_Occipital_Fusiform_GMV_bilateral"
  )
  
  covariates <- c(
    "Age_baseline_imaging",
    "Sex_value",
    "eTIV_baseline_L",
    "vCSF_vol_ml",
    "Smoking_status_20116",
    "Diabetes",
    "BMI",
    "WHR",
    "PrimaryHypertension",
    "LipoproteinDisorders"
  )
  
  required_variables <- c(
    roi_variables,
    covariates
  )
  
  missing_variables <- setdiff(
    required_variables,
    names(data)
  )
  
  # Terminate execution if any required variables are missing,
  # and report their names for troubleshooting.
  if (length(missing_variables) > 0) {
    
    stop(
      paste0(
        "Missing variables: ",
        paste(
          missing_variables,
          collapse = ", "
        )
      )
    )
  }
  
  # Create a copy of the input data frame
  data_residualized <- data
  
  # Iterate through the ROI variables
  for (roi in roi_variables) {
    model_formula <- reformulate(termlabels = covariates, response = roi)
    model <- lm(formula = model_formula, data = data, na.action = na.exclude)
    data_residualized[[roi]] <- residuals(model)
  }
  
  return(data_residualized)
}

# 2a. Create adjacency matrix from association cortices and subcortex.
GenerateNode_Residualized <- function(Graph_input) {
  
  Nodes <- data.frame(
    
    Amyg = Graph_input$Amyg_v,
    
    AG = Graph_input$Angular_GMV_bilateral,
    
    Caud = Graph_input$Caud_v_1,
    
    COpe = Graph_input$Central_opercular_cortex_GMV_bilateral,
    
    aCG = Graph_input$ACC_GMV_bilateral,
    
    pCG = Graph_input$PCC_GMV_bilateral,
    
    FMC = Graph_input$Frontal_medial_cortex_GMV_bilateral,
    
    FOpe = Graph_input$Frontal_operculum_GMV_bilateral,
    
    OFC = Graph_input$Frontal_Orbital_GMV_bilateral,
    
    FP = Graph_input$Frontal_Pole_GMV_bilateral,
    
    Hipp = Graph_input$Hipp_v,
    
    IFPO = Graph_input$Inferior_Frontal_opercularis_GMV_bilateral,
    
    IFPT = Graph_input$Inferior_Frontal_triangularis_GMV_bilateral,
    
    Insu = Graph_input$Insula_GMV_bilateral,
    
    MFG = Graph_input$Middle_Frontal_GMV_bilateral,
    
    Pall = Graph_input$Pall_v,
    
    PaCG = Graph_input$Paracingulate_GMV_bilateral,
    
    aPHG = Graph_input$ParaHippo_ant_GMV_bilateral,
    
    pPHG = Graph_input$ParaHippo_post_GMV_bilateral,
    
    POpe = Graph_input$Parietal_operculum_GMV_bilateral,
    
    PP = Graph_input$Planum_Polare_bilateral,
    
    Prec = Graph_input$Precuneous_GMV_bilateral,
    
    Puta = Graph_input$Puta_v,
    
    Scal = Graph_input$Subcallosal_GMV_bilateral,
    
    SFG = Graph_input$Superior_Frontal_GMV_bilateral,
    
    aSMG = Graph_input$Supramarginal_ant_GMV_bilateral,
    
    pSMG = Graph_input$Supramarginal_post_GMV_bilateral,
    
    Thal = Graph_input$Thal_v_1,
    
    NAcc = Graph_input$NAcc_v,
    
    aITG = Graph_input$Inferior_Temporal_Ant_GMV_bilateral,
    
    pITG = Graph_input$Inferior_Temporal_Post_GMV_bilateral,
    
    toITG = Graph_input$Inferior_Temporal_Tempocc_GMV_bilateral,
    
    aSTG = Graph_input$Superior_Temporal_ant_GMV_bilateral,
    
    pSTG = Graph_input$Superior_Temporal_post_GMV_bilateral,
    
    aMTG = Graph_input$Middle_Temporal_ant_GMV_bilateral,
    
    pMTG = Graph_input$Middle_Temporal_post_GMV_bilateral,
    
    toMTG = Graph_input$Middle_Temporal_tempocc_GMV_bilateral
    
  )
  
  return(Nodes)
}

# 2b. Create adjacency matrix from full Harvard-Oxford Atlas
GenerateNode_Residualized_full_ROI <- function(Graph_input) {
  
  Nodes <- data.frame(
    
    Amyg = Graph_input$Amyg_v,
    
    AG = Graph_input$Angular_GMV_bilateral,
    
    Caud = Graph_input$Caud_v_1,
    
    COpe = Graph_input$Central_opercular_cortex_GMV_bilateral,
    
    aCG = Graph_input$ACC_GMV_bilateral,
    
    pCG = Graph_input$PCC_GMV_bilateral,
    
    FMC = Graph_input$Frontal_medial_cortex_GMV_bilateral,
    
    FOpe = Graph_input$Frontal_operculum_GMV_bilateral,
    
    OFC = Graph_input$Frontal_Orbital_GMV_bilateral,
    
    FP = Graph_input$Frontal_Pole_GMV_bilateral,
    
    Hipp = Graph_input$Hipp_v,
    
    IFPO = Graph_input$Inferior_Frontal_opercularis_GMV_bilateral,
    
    IFPT = Graph_input$Inferior_Frontal_triangularis_GMV_bilateral,
    
    Insu = Graph_input$Insula_GMV_bilateral,
    
    MFG = Graph_input$Middle_Frontal_GMV_bilateral,
    
    Pall = Graph_input$Pall_v,
    
    PaCG = Graph_input$Paracingulate_GMV_bilateral,
    
    aPHG = Graph_input$ParaHippo_ant_GMV_bilateral,
    
    pPHG = Graph_input$ParaHippo_post_GMV_bilateral,
    
    POpe = Graph_input$Parietal_operculum_GMV_bilateral,
    
    PP = Graph_input$Planum_Polare_bilateral,
    
    Prec = Graph_input$Precuneous_GMV_bilateral,
    
    Puta = Graph_input$Puta_v,
    
    Scal = Graph_input$Subcallosal_GMV_bilateral,
    
    SFG = Graph_input$Superior_Frontal_GMV_bilateral,
    
    aSMG = Graph_input$Supramarginal_ant_GMV_bilateral,
    
    pSMG = Graph_input$Supramarginal_post_GMV_bilateral,
    
    Thal = Graph_input$Thal_v_1,
    
    NAcc = Graph_input$NAcc_v,
    
    aITG = Graph_input$Inferior_Temporal_Ant_GMV_bilateral,
    
    pITG = Graph_input$Inferior_Temporal_Post_GMV_bilateral,
    
    toITG = Graph_input$Inferior_Temporal_Tempocc_GMV_bilateral,
    
    aSTG = Graph_input$Superior_Temporal_ant_GMV_bilateral,
    
    pSTG = Graph_input$Superior_Temporal_post_GMV_bilateral,
    
    aMTG = Graph_input$Middle_Temporal_ant_GMV_bilateral,
    
    pMTG = Graph_input$Middle_Temporal_post_GMV_bilateral,
    
    toMTG = Graph_input$Middle_Temporal_tempocc_GMV_bilateral,
    
    # Extra to add
    SMA = Graph_input$Supp_Motor_GMV_bilateral,
    
    PreCG = Graph_input$Precentral_GMV_bilateral,
    
    Cuneus = Graph_input$Cuneal_cortex_GMV_bilateral,
    
    ICC = Graph_input$Intracalcarine_GMV_bilateral,
    
    LOCinf = Graph_input$Lateral_occipital_inf_GMV_bilateral,
    
    LOCsup = Graph_input$Lateral_occipital_sup_GMV_bilateral,
    
    Ling = Graph_input$Lingual_GMV_bilateral,
    
    OFus = Graph_input$Occipital_Fusiform_GMV_bilateral,
    
    OP = Graph_input$Occipital_Pole_GMV_bilateral,
    
    PostCG = Graph_input$PostcentralGyrus_Bilateral,
    
    SPL = Graph_input$Superior_Parietal_GMV_bilateral,
    
    VStr = Graph_input$Ventral_Striatum_GMV_bilateral,
    
    Heschl = Graph_input$Heschl_GMV_bilateral,
    
    TP = Graph_input$Temporal_Pole_GMV_bilateral,
    
    SCC = Graph_input$Supracalcarine_cortex_GMV_bilateral,
    
    PT = Graph_input$Planum_Temporale_GMV_bilateral,
    
    aTFus = Graph_input$Temporal_Fusiform_cortex_Ant_GMV_bilateral,
    
    pTFus = Graph_input$Temporal_Fusiform_cortex_Post_GMV_bilateral,
    
    TOFus = Graph_input$Temporal_Occipital_Fusiform_GMV_bilateral
    
  )
  
  return(Nodes)
}

# 3. Get the edge retention curve from the adjacency matrix
get_edge_retention <- function(adjacency_matrix, threshold) {
  
  # Extract unique undirected edges
  edge_weights <- adjacency_matrix[
    upper.tri(adjacency_matrix)
  ]
  
  # Remove non-finite values
  edge_weights <- edge_weights[
    is.finite(edge_weights)
  ]
  
  # Fraction of edges retained at each threshold
  retention <- sapply(
    threshold,
    function(t) {
      mean(edge_weights > t)
    }
  )
  
  return(retention)
}

# 4. Calculate the area under the edge-retention curve
calculate_network_auc <- function(data_subset) {
  
  # Create node table from already residualized data
  node_data <- GenerateNode_Residualized(
    data_subset
  )
  
  # Compute structural covariance adjacency matrix
  adj_matrix <- Compute_AdjacencyMatrix(
    node_data
  )
  
  # Calculate edge-retention curve
  retention <- get_edge_retention(
    adjacency_matrix = adj_matrix,
    threshold = threshold
  )
  
  # Calculate AUC
  auc <- auc_step(
    threshold = threshold,
    retention = retention
  )
  
  return(
    list(
      AUC = auc,
      Retention = retention,
      AdjMat = adj_matrix
    )
  )
}

# 5. Function to threshold the colorbar range in corrplot
mask_threshold <- function(mat, threshold = 0.3) {
  out <- mat
  out[abs(out) >= threshold] <- NA_real_
  return(out)
}

# 6. Function to select candidate of backbone edges
select_top_edges <- function(delta_matrix, direction, proportion = 0.10) {
  
  # A quick check for random input
  stopifnot(direction %in% c("Positive Delta", "Negative Delta"),
            proportion > 0, proportion <= 1)
  
  upper_idx <- which(upper.tri(delta_matrix), arr.ind = TRUE)
  delta_values <- delta_matrix[upper_idx]
  
  eligible <- if (direction == "Positive Delta") {
    which(delta_values > 0)
  } else {
    which(delta_values < 0)
  }
  
  if (length(eligible) == 0L) {
    return(data.frame(i = integer(), j = integer(),
                      Direction = character(), Delta_r = numeric()))
  }
  
  ranked <- eligible[order(abs(delta_values[eligible]), decreasing = TRUE)]
  n_keep <- ceiling(length(ranked) * proportion)
  chosen <- head(ranked, n_keep)
  
  data.frame(
    i = upper_idx[chosen, 1],
    j = upper_idx[chosen, 2],
    Direction = direction,
    Delta_r = delta_values[chosen],
    stringsAsFactors = FALSE
  )
}

# 7. Construction of binary adjacency matrix from selected edges.
make_binary_matrix <- function(edge_table, direction, select_column = NULL) {
  B <- matrix(0L, length(roi_names), length(roi_names),
              dimnames = list(roi_names, roi_names))
  use <- edge_table$Direction == direction
  if (!is.null(select_column)) use <- use & edge_table[[select_column]]
  selected <- edge_table[use, , drop = FALSE]
  if (nrow(selected) > 0L) {
    ij <- as.matrix(selected[, c("i", "j")])
    B[ij] <- 1L
    B[ij[, 2:1, drop = FALSE]] <- 1L
  }
  diag(B) <- 0L
  B
}

# 8. Calculate pearson correlation coefficient from moment matrix
# This implementation uses the algebraic formulation of Pearson
# correlation based on five additive quantities:
# sum(x), sum(y), sum(x^2), sum(y^2), and sum(x*y).
#
# The resulting coefficients are mathematically equivalent to
# conventional Pearson correlations.
cor_from_moments <- function(s, n, m) {
  k <- seq_len(m)
  sx <- s[k]                 # s = sum
  sy <- s[m + k]
  sxx <- s[2L * m + k]       # xx = x^2
  syy <- s[3L * m + k]       # yy = y^2
  sxy <- s[4L * m + k]
  
  # Pearson covariance / square root of product of variances
  cross <- sxy - sx * sy / n
  var_x <- sxx - sx^2 / n
  var_y <- syy - sy^2 / n
  
  # Calculate Pearson correlation coefficients.
  denominator <- sqrt(pmax(var_x, 0) * pmax(var_y, 0))
  
  # Restrict coefficients to a maximum of +1 and min of -1
  pmax(-1, pmin(1, cross / denominator))

  }

###############################################################################
# Analysis 1: Restricted Cubic Spline Regression and WMH Stratification
#
# A restricted cubic spline regression is used to characterise the non-linear 
# relationship between age and WMH volume. Individual deviations from 
# age-expected WMH burden are quantified using residuals from the fitted 
# spline model.
# 
# Dependent libraries: splines, ggplot2
###############################################################################

# 1.1 Defining knots for a four-knot RCS model
knot_probs <- c(0.05, 0.35, 0.65, 0.95)
knots <- quantile(older$Age_baseline_imaging, probs = knot_probs)
boundary_knots <- c(knots[1], knots[length(knots)])
internal_knots <- knots[2:(length(knots)-1)]


# 1.2 Model fitting
spline_fit <- lm(WMH_log_eTIV_resid ~ ns(Age_baseline_imaging, 
                                         knots = internal_knots, 
                                         Boundary.knots = boundary_knots), 
                                         data = older)
summary(spline_fit)


# 1.3 Reconstruct the cubic spline basis matrix and report the position of
# the internal and boundary knots
basis <- ns(older$Age_baseline_imaging, 
            knots = internal_knots, 
            Boundary.knots = boundary_knots)


attr(basis, "knots")
attr(basis, "Boundary.knots")


# 1.4 Calculate spline predictions at the observed age interval
grid <- data.frame(age = older$Age_baseline_imaging)
pred <- predict(spline_fit, newdata = older, se.fit = TRUE)


# 1.5 Calculate the mean and 95% confidence interval
grid$spline_pred <- pred$fit
grid$se <- pred$se.fit
grid$lower <- grid$spline_pred - 1.96 * grid$se
grid$upper <- grid$spline_pred + 1.96 * grid$se


# 1.6 Visualization of the fitted restricted cubic spline:
plot(WMH_log_eTIV_resid ~ Age_baseline_imaging, 
     data = older, col = "grey70", pch = 16)

lines(grid$age, grid$spline_pred, col = "blue", lwd = 3)
legend("topleft", c("Spline fitting"), col = c("blue"), lwd = 3)


# 1.7 Extract residuals from the restricted cubic spline regression.
# Positive residuals: Greater-than-age-expected WMH burden.
# Negative residuals: Lower-than-age-expected WMH burden.
older$RCS_Residual <- residuals(spline_fit)


# 1.8 Define the target sample size per WMH group within each paired contrast:
# In our work we divide our data into 7 folds: 17255 / 7 = 2465
fold_n <- 2465


# 1.9 Create a new column in the dataframe to prepare data storage:
# WMH_Residual_Group:
#   "WMH High" = greater-than-age-expected WMH burden
#   "WMH Low"  = lower-than-age-expected WMH burden
#   "Middle"   = participants not selected for paired contrasts

# Residual_Severity:
#   0 = not selected for paired contrasts
#   1 = mild deviation from age-expected WMH burden
#   2 = moderate deviation from age-expected WMH burden
#   3 = extreme deviation from age-expected WMH burden

older$WMH_Residual_Group <- "Middle"
older$Residual_Severity <- 0L                # Keep it as integer just in case


# 1.10 Identify participants with greater/lower-than-age-expected WMH volume
positive_idx <- which(!is.na(older$RCS_Residual) & older$RCS_Residual > 0)
negative_idx <- which(!is.na(older$RCS_Residual) & older$RCS_Residual < 0)


# 1.11 Checking the number of feasible paired contrasts
# Calculate the number of complete groups that can be formed.
n_positive_folds <- floor(length(positive_idx) / fold_n)
n_negative_folds <- floor(length(negative_idx) / fold_n)
n_severity <- min(n_positive_folds, n_negative_folds)

cat("Positive residual participants:", length(positive_idx), "\n")
cat("Negative residual participants:", length(negative_idx), "\n")
cat("Matched severity levels:", n_severity, "\n")
cat("Participants per group per severity:", fold_n, "\n")


# 1.12 Rank participants from the most extreme residuals toward zero.
positive_order <- positive_idx[
  order(older$RCS_Residual[positive_idx], decreasing = TRUE)]
negative_order <- negative_idx[
  order(older$RCS_Residual[negative_idx], decreasing = FALSE)]


# 1.13 Assign WMH High and WMH Low labels:
# Select participants from the most extreme residuals inward.
n_use <- n_severity * fold_n
positive_use <- positive_order[seq_len(n_use)]
negative_use <- negative_order[seq_len(n_use)]
older$WMH_Residual_Group[positive_use] <- "WMH High"
older$WMH_Residual_Group[negative_use] <- "WMH Low"


# 1.14 Assign temporary ranking indices within each residual direction
positive_rank <- seq_along(positive_use)
negative_rank <- seq_along(negative_use)


# 1.15 Create the severity score
# Fold 1 from the extreme end = most extreme
#   severity 1 = closest complete fold to zero
#   severity N = most extreme fold
positive_extreme_fold <- ceiling(positive_rank / fold_n)
positive_severity <- n_severity - positive_extreme_fold + 1L
negative_extreme_fold <- ceiling(negative_rank / fold_n)
negative_severity <- n_severity - negative_extreme_fold + 1L


# 1.16 Record the residual-based stratification results
older$Residual_Severity[positive_use] <- positive_severity
older$Residual_Severity[negative_use] <- negative_severity
older$Residual_Severity_txt <- factor(
  older$Residual_Severity,
  levels = c(1, 2, 3),
  labels = c("Mild", "Moderate", "Extreme"))


# 1.17 Report the stratification results
table(older$Residual_Severity_txt, older$WMH_Residual_Group)

# 1.18 Create scatterplots and visualizations
max_severity <- max(older$Residual_Severity, na.rm = TRUE)
severity_palette <- colorRampPalette( c("#FE9F6D","#BA643C","#50281F"))(max_severity)
severity_colors <- c("0" = "grey90", setNames(severity_palette, 1:max_severity))

ggplot(older, aes(x = Age_baseline_imaging, y = WMH_log_eTIV_resid)) +
  
  # Plot the middle group, where Severity = 0
  geom_point(data = subset(older, Residual_Severity == 0),
    colour = "white", size = 1, alpha = 0.6) +
  
  # Plot the rest of the points in jitter plot format
  geom_jitter(data = subset(older, Residual_Severity > 0),
    aes(colour = Residual_Severity), size = 1.2, alpha = 0.7) +
  
  # Plot the spline fit
  geom_line(data = grid, aes(x = age, y = spline_pred),
    inherit.aes = FALSE, colour = "grey30", linewidth = 1.2) +
  
  # Define color gradient (Note: Use "gradientn" for two+ gradient)
  scale_colour_gradientn( colours = severity_palette)+
  
  labs(
    title = "Age-adjusted WMH stratification",
    x = "Age (Years)",
    y = "Residualized log(Total WMH volume)"
  ) +
  
  theme_bw(base_size = 25) +
  theme(plot.title = element_text(face = "bold"), legend.position = "right")



###############################################################################
# Analysis 2: Structural covariance network construction and visualization
# This analysis constructs and visualizes group-level structural covariance
# matrices for the WMH-High and WMH-Low subgroups within each of the three
# spline residual-based paired contrasts.
#
# The code is responsible to produce part of the Table 1 and 3.
###############################################################################

# 2.1 Residualize the volumetric data in the dataframe
older_resid <- Normalize_ROI_Volumes(older)


# 2.2 Check the grouping information prior of SCN construction
table(older_resid$WMH_Residual_Group)
table(older_resid$Residual_Severity)


# 2.3 Construct the adjacency matrix visualization
# Change "Residual_Severity == x" to any value to visualize different contrasts
older_resid_WMH_High <- older_resid[older_resid$Residual_Severity == 2 &
                                    older_resid$WMH_Residual_Group == "WMH High",]
older_resid_WMH_Low <- older_resid[older_resid$Residual_Severity == 2 &
                                   older_resid$WMH_Residual_Group == "WMH Low",]


# 2.4 Construct the adjacency matrix
Node_WMH_High <- GenerateNode_Residualized(older_resid_WMH_High)
Node_WMH_Low <- GenerateNode_Residualized(older_resid_WMH_Low)
AdjMat_WMH_High <- Compute_AdjacencyMatrix(Node_WMH_High)
AdjMat_WMH_Low <- Compute_AdjacencyMatrix(Node_WMH_Low)


# 2.5 Visualization of correlation matrix
corr_colors <- colorRampPalette(c(
  "#007F86",  # Dark teal (negative)
  "#7AC3C5",  # Light teal
  "#F7F7F7",  # Neutral (zero)
  "#DFA0BE",  # Light pink
  "#8E2164"   # Dark magenta (positive)
))(201)

# 2.6 Visualize the adjacency matrix
corrplot(AdjMat_WMH_Low, type = "lower", method = "color", col = corr_colors,
         title = paste0("WMH Low"),
         cl.pos = "n", mar = c(0, 0, 2, 0),
         tl.col = "grey40", tl.cex = 0.8)

corrplot(AdjMat_WMH_High, type = "lower", method = "color", col = corr_colors,
         title = paste0("WMH High"),
         cl.pos = "n", mar = c(0, 0, 2, 0),
         tl.col = "grey40", tl.cex = 0.8)


# 2.7 Estimate common hierarchical clustering from the average
Ref_AdjMat <- (AdjMat_WMH_High + AdjMat_WMH_Low) / 2
hc <- hclust( as.dist(1 - Ref_AdjMat),  method = "complete")
roi_order <- hc$order


# 2.8 Reorder all matrices
Low_ordered <- AdjMat_WMH_Low[roi_order, roi_order]
High_ordered <- AdjMat_WMH_High[roi_order, roi_order]
Delta_ordered <- Delta_AdjMat[roi_order, roi_order]


# 2.9 Mask values outside the selected threshold (optional)
# This step is used to increase the color contrast of the difference matrix
# Bypass this step will create a difference matrix ranged between -1 and 1.
# Default: 0.3 for structural covariance difference
# Any absolute difference value > 0.3 will showed black.
threshold <- 0.3 
Delta_plot <- mask_threshold(Delta_ordered, threshold)

# 2.10 Plot the difference image:
corrplot(
  Delta_plot,
  type = "lower",
  method = "color",
  col = corr_colors,
  col.lim = c(-threshold, threshold),
  is.corr = FALSE,
  na.label = "square",
  na.label.col = "black",
  
  title = "WMH difference: High - Low",
  cl.pos = "r",
  mar = c(0, 0, 3, 0),
  tl.col = "black",
  tl.cex = 0.8,
  # order = "original",
  order = "hclust",
  # hclust.method = "complete",
  diag = FALSE,
  addgrid.col = "grey80",
  
  cl.cex = 1.0,
  cl.ratio = 0.15,
  cl.length = 7
)


###############################################################################
# Analysis 3: Edge retention curve visualization and deltaAUC calculation

###############################################################################

# 3.1 Specify the group of contrast of comparison:
older_resid_WMH_High <- older_resid[older_resid$Residual_Severity == 2 &
                                    older_resid$WMH_Residual_Group == "WMH High",]
older_resid_WMH_Low <- older_resid[older_resid$Residual_Severity == 2 &
                                   older_resid$WMH_Residual_Group == "WMH Low",]

Node_WMH_High <- GenerateNode_Residualized(older_resid_WMH_High)
Node_WMH_Low <- GenerateNode_Residualized(older_resid_WMH_Low)
AdjMat_WMH_High <- Compute_AdjacencyMatrix(Node_WMH_High)
AdjMat_WMH_Low <- Compute_AdjacencyMatrix(Node_WMH_Low)


# 3.2 Specify the edge retention curve resolution:
edge_thresholds <- seq(
  from = 0,
  to   = 0.5,
  by   = 0.01
)


# 3.3 Calculate the edge retention curve for the WMH High and WMH Low Group
retention_WMH_High <- get_edge_retention(
  adjacency_matrix = AdjMat_WMH_High,
  threshold = edge_thresholds)

retention_WMH_Low <- get_edge_retention(
  adjacency_matrix = AdjMat_WMH_Low,
  threshold = edge_thresholds)


# 3.4 Calculate the area under the curve (AUC)
AUC_WMH_High <- auc_step(threshold = edge_thresholds,
                         retention = retention_WMH_High)

AUC_WMH_Low <- auc_step(threshold = edge_thresholds,
                        retention = retention_WMH_Low)


# 3.5 Calculate the deltaAUC and prepare the plot data
Delta_AUC <- AUC_WMH_High - AUC_WMH_Low
edge_plot_data <- data.frame(
  Threshold = rep(edge_thresholds, 2),
  Edge_Retention = c(retention_WMH_High, retention_WMH_Low),
  Group = rep(c("WMH High", "WMH Low"), each = length(edge_thresholds))
)


# 3.6 Plot the edge retention curve and deltaAUC
ggplot(edge_plot_data, aes(x = Threshold, y = Edge_Retention, colour = Group)) +
  
  # Step function
  geom_step(direction = "hv", linewidth = 1.1) +
  
  # Pick your favourite color palette!
  scale_colour_manual(values = c("WMH High" = "salmon", "WMH Low"  = "cyan3")) +
  
  # Labeling
  labs(title = "Edge-Retention Curves: WMH High vs WMH Low",
    subtitle = paste0(
      "AUC High = ", round(AUC_WMH_High, 3),
      " | AUC Low = ", round(AUC_WMH_Low, 3),
      " | ΔAUC = ", round(Delta_AUC, 3)),
    
    x = "Correlation Threshold",
    y = "Fraction of Edges Retained",
    colour = "Group") +
  
  # X and Y axis limit
  coord_cartesian(xlim = c(0, 0.5), ylim = c(0, 1)) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))



###############################################################################
# Analysis 4: Auto iteration through all pairs of WMH contrasts and create
# visualiation of dAUC. This piece of code is related to the production of
# Figure 1 and Figure 3. 
###############################################################################

# 4.1 Select a color palette
group_colors <- c("WMH High" = "#50281F", "WMH Low"  = "#FE9F6D")

# 4.2 Conduct a check, such that 
stopifnot(nrow(older_resid) == nrow(older)) 

# 4.3 Create data frames to store the plotting data:
severity_results <- data.frame(
  Severity = integer(),
  n_High = integer(),
  n_Low = integer(),
  High_median_residual = numeric(),
  Low_median_residual = numeric(),
  High_median_WMH = numeric(),
  Low_median_WMH = numeric(),
  AUC_High = numeric(),
  AUC_Low = numeric(),
  Delta_AUC = numeric()
)

# 4.4 Create a dataframe to Record the edge retention information
all_edge_curves <- data.frame(
  Threshold = numeric(),
  Edge_Retention = numeric(),
  Group = character(),
  Severity = integer(),
  AUC = numeric()
)

# 4.5 Start of the main plotting loop
for (s in severity_levels) {
  
  cat("\n",
      "============================================\n",
      "Processing residual severity level:", s, "\n",
      "============================================\n"
      )
  
  # 4.5.1 Filter participants at this severity only
  current_resid <- older_resid %>%
    filter(Residual_Severity == s,
           WMH_Residual_Group %in% c("WMH High", "WMH Low"))

  # 4.5.2 Stratification of WMH High and WMH Low.
  current_high <- current_resid %>%
    filter(WMH_Residual_Group == "WMH High")
  
  current_low <- current_resid %>%
    filter(WMH_Residual_Group == "WMH Low")
  
  # 4.5.3 Extract sample size information
  n_high <- nrow(current_high)
  n_low  <- nrow(current_low)
  
  # 4.5.4. Create index on specific severity + residual group
  high_idx <- (older$Residual_Severity == s &
      older$WMH_Residual_Group == "WMH High")
  
  low_idx <- (older$Residual_Severity == s &
      older$WMH_Residual_Group == "WMH Low")
  
  # 4.5.5. Calculate absolute median WMH volume
  High_median_WMH <- median(
    older$WMH_vol_baseline_ml[high_idx],
    na.rm = TRUE)
  
  Low_median_WMH <- median(
    older$WMH_vol_baseline_ml[low_idx],
    na.rm = TRUE)
  
  # 4.5.6 Record the median residual value
  High_median_residual <- median(
    older$RCS_Residual[high_idx],
    na.rm = TRUE)
  
  Low_median_residual <- median(
    older$RCS_Residual[low_idx],
    na.rm = TRUE)
  
  # 4.5.7 Report the median WMH and residual value in the group
  cat(
    "WMH High: n =", n_high,
    "| median WMH =", round(High_median_WMH, 2), "ml",
    "| median residual =", round(High_median_residual, 3),
    "\n")
  
  cat(
    "WMH Low:  n =", n_low,
    "| median WMH =", round(Low_median_WMH, 2), "ml",
    "| median residual =", round(Low_median_residual, 3),
    "\n")
  
  
  # 4.5.8 FIGURE 1 Left panel: Age vs normalized WMH
  p_age <- ggplot(current_resid,  
                  aes(x = Age_baseline_imaging, y = WMH_log_eTIV_resid,
                  colour = WMH_Residual_Group)) +
    
           geom_jitter(size = 1.8, alpha = 0.75) +
    
           geom_line(data = grid, aes(x = age, y = spline_pred),
                     inherit.aes = FALSE, colour = "grey30", linewidth = 1.2) +
    
           scale_colour_manual(values = group_colors,
                               breaks = c("WMH High", "WMH Low")) +
    
           labs(title = paste0("WMH residual severity level ", s),
                subtitle = paste0(
                  "WMH High: n = ", n_high,
                  ", median WMH = ",
                  round(High_median_WMH, 2), " ml",
                  "\n",
                  "WMH Low: n = ", n_low,
                  ", median WMH = ",
                  round(Low_median_WMH, 2), " ml"
                ),
                x = "Age (Years)",
                y = "Normalized log WMH volume",
                colour = "Group") +
    
          theme_bw(base_size = 13) +
    
          theme(plot.title = element_text(face = "bold"))
  
  print(p_age)
  ggsave(
    filename = file.path(
      save_dir,
      paste0("Severity_", s, "_Age_NormalizedWMH.png")),
    plot = p_age, width = 10, height = 8, dpi = 600)
  
  # 4.5.9 Construct structural covariance networks
  Node_WMH_High <- GenerateNode_Residualized(current_high)
  Node_WMH_Low <- GenerateNode_Residualized(current_low)
  AdjMat_WMH_High <- Compute_AdjacencyMatrix(Node_WMH_High)
  AdjMat_WMH_Low <- Compute_AdjacencyMatrix(Node_WMH_Low)
  
  
  # 4.5.10 Edge-retention curves
  retention_WMH_High <- get_edge_retention(AdjMat_WMH_High, edge_thresholds)
  retention_WMH_Low <- get_edge_retention(AdjMat_WMH_Low, edge_thresholds)
  
  # 4.5.11 Calculate AUC
  AUC_WMH_High <- auc_step(edge_thresholds, retention_WMH_High)
  AUC_WMH_Low <- auc_step(edge_thresholds, retention_WMH_Low)
  
  # 4.5.12 Store the edge retention curve information
  current_edge_curves <- data.frame(
    Threshold = rep(edge_thresholds, 2),
    Edge_Retention = c(retention_WMH_High, retention_WMH_Low),
    Group = rep(c("WMH High", "WMH Low"), each = length(edge_thresholds)),
    Severity = rep(s, 2 * length(edge_thresholds)),
    AUC = c(rep(AUC_WMH_High, length(edge_thresholds)),
            rep(AUC_WMH_Low, length(edge_thresholds))))
  
  # 4.5.13 Save the edge retention information
  all_edge_curves <- rbind(all_edge_curves, current_edge_curves)
  
  # 4.5.14 Calculate the deltaAUC
  Delta_AUC <- AUC_WMH_High - AUC_WMH_Low
  cat(
    "AUC High =", round(AUC_WMH_High, 4),
    "\nAUC Low  =", round(AUC_WMH_Low, 4),
    "\nDelta AUC =", round(Delta_AUC, 4),
    "\n")
  
  # 4.5.14 Prepare the edge-retention plotting data
  edge_plot_data <- data.frame(
    Threshold = rep(edge_thresholds, 2),
    Edge_Retention = c(retention_WMH_High, retention_WMH_Low),
    Group = rep(c("WMH High", "WMH Low"), each = length(edge_thresholds)))
  
  # 4.5.14 Create edge-retention curves
  p_edge <- ggplot(edge_plot_data, aes(x = Threshold, y = Edge_Retention,
                                       colour = Group)) +
    
            geom_step(direction = "hv", linewidth = 1.1) +
    
            scale_colour_manual(values = group_colors) +
    
            labs(
                title = paste0("Edge-Retention Curves — Residual Severity ",s),
                subtitle = paste0("AUC High = ", round(AUC_WMH_High, 3),
                                  " | AUC Low = ", round(AUC_WMH_Low, 3),
                                  " | \u0394AUC = ", round(Delta_AUC, 3),
                                  "\n", 
                                  "High: n = ", n_high,
                                  ", median WMH = ", round(High_median_WMH, 2), " ml",
                                  " | Low: n = ", n_low,
                                  ", median WMH = ", round(Low_median_WMH, 2), " ml"),
               x = "Correlation Threshold",
               y = "Fraction of Edges Retained",
               colour = "Group" ) +
    
            coord_cartesian(xlim = c(0, 0.5), ylim = c(0, 1)) +
    
            theme_bw(base_size = 18) +
    
             theme(plot.title = element_text(face = "bold"),
                   plot.subtitle = element_text(lineheight = 1.15))
  
  print(p_edge)
  ggsave(
    filename = file.path(save_dir, paste0("Severity_", s, "_EdgeRetention.png")),
    plot = p_edge,
    width = 10, height = 8, dpi = 600)
  
  # 4.5.15 Save results as a main data frame
  severity_results <- rbind(severity_results,
    
    data.frame(
      Severity = s,
      n_High = n_high,
      n_Low = n_low,
      High_median_residual =  High_median_residual,
      Low_median_residual = Low_median_residual,
      High_median_WMH = High_median_WMH,
      Low_median_WMH = Low_median_WMH,
      AUC_High = AUC_WMH_High,
      AUC_Low = AUC_WMH_Low,
      Delta_AUC = Delta_AUC))
  
# End of the loop
}


###############################################################################
# Analysis 5: Permutation test
###############################################################################
# 5.1 Set-up
n_perm <- 5000
threshold <- seq(0, 1, by = 0.01)

# 5.2 Select subgroups that undergoes permutation test:
group1 <- older_resid[
    older_resid$Residual_Severity == 2 &
    older_resid$WMH_Residual_Group == "WMH High",]

group2 <- older_resid[
    older_resid$Residual_Severity == 2 &
    older_resid$WMH_Residual_Group == "WMH Low",]

# 5.3 Create data frames for storage
Delta_AUC_perm <- numeric(n_perm)
AUC_high_perm <- numeric(n_perm)
AUC_low_perm <- numeric(n_perm)

# 5.4 Calculate the observed deltaAUC
group1$True_Label <- "WMH High"
group2$True_Label <- "WMH Low"

perm_data <- rbind(group1, group2)
Node_obs_high <- GenerateNode_Residualized(group1)
Node_obs_low  <- GenerateNode_Residualized(group2)

Adj_obs_high <- Compute_AdjacencyMatrix(Node_obs_high)
Adj_obs_low  <- Compute_AdjacencyMatrix(Node_obs_low)

ret_obs_high <- get_edge_retention(Adj_obs_high, threshold)
ret_obs_low  <- get_edge_retention(Adj_obs_low, threshold)

AUC_obs_high <- auc_step(threshold, ret_obs_high)
AUC_obs_low  <- auc_step(threshold, ret_obs_low)
Delta_AUC_obs <- AUC_obs_high - AUC_obs_low

cat(Delta_AUC_obs)

# 5.5 Initiate the progress bar
handlers(global = TRUE)

# 5.6 (optional) Prepare R code runtime with multiple CPU process
# This section of code is needed to speed up the permutation test if you need
# to run a lot of permutations.
plan(multisession, workers = max(1, availableCores() - 2))
set.seed(seed)

# 5.7 Permutation test
with_progress({
  
  p <- progressor(steps = n_perm)
  
  perm_results <- future_lapply(
    1:n_perm,
    function(i) {
      
      # Shuffle the data label without replacement
      permuted_labels <- sample(perm_data$True_Label, replace = FALSE)
      group1_shuffled <- perm_data[permuted_labels == "WMH High",]
      group2_shuffled <- perm_data[permuted_labels == "WMH Low",]
      
      # Recreate the adjacency matrix
      Node_perm_high <- GenerateNode_Residualized(group1_shuffled)
      Node_perm_low  <- GenerateNode_Residualized(group2_shuffled)
      
      Adj_perm_high <- Compute_AdjacencyMatrix(Node_perm_high)
      Adj_perm_low  <- Compute_AdjacencyMatrix(Node_perm_low)
      
      ret_perm_high <- get_edge_retention(Adj_perm_high, threshold)
      ret_perm_low <- get_edge_retention(Adj_perm_low, threshold)
      
      AUC_high <- auc_step(threshold, ret_perm_high)
      AUC_low <- auc_step(threshold, ret_perm_low)
      
      p()
      
      # Store the permutation data
      data.frame(
        Permutation = i,
        AUC_High = AUC_high,
        AUC_Low = AUC_low,
        Delta_AUC = AUC_high - AUC_low
      )
    },
    
    future.seed = TRUE
  )
})


# 5.8 Record the results:
Permutation_results <- do.call(rbind, perm_results)
head(Permutation_results)
Delta_AUC_perm <- Permutation_results$Delta_AUC
mean(Delta_AUC_perm)
sd(Delta_AUC_perm)

# 5.9 Plot the null distribution:
ggplot(Permutation_results, aes(x = Delta_AUC)) +
  
  geom_histogram(bins = 40, fill = "grey75", colour = "grey30") +
  
  geom_vline(xintercept = Delta_AUC_obs, colour = "#D55E00", 
             linetype = "dashed", linewidth = 1.2) +
  
  geom_vline(xintercept = 0, linewidth = 0.8) +
  
  labs(title = "Permutation Null Distribution of ΔAUC",
       subtitle = paste0("Observed ΔAUC = ", round(Delta_AUC_obs, 4)),
       x = expression(Delta*"AUC (WMH High - WMH Low)"),
       y = "Permutation Count") +
  
  theme_bw(base_size = 13)


# 5.10 Calculate the one-sided P-value, with hypothesis that WMH High group 
# shows significantly lower global structural covariance than the WMH Low group.
null_mean <- mean(Delta_AUC_perm)
p_lower <- (sum(Delta_AUC_perm <= Delta_AUC_obs) + 1) / (n_perm + 1)
cat("Observed ΔAUC =", round(Delta_AUC_obs, 5),
  "\nNull mean =", round(null_mean, 5),
  "\nOne-sided p (High < Low) =", signif(p_lower, 4),
  "\n")


###############################################################################
# Analysis 6: Local network comparisons
# Top 10% positive and negative Delta-r edges
# Participant-label permutation tests + BH-FDR + CSV + figures
###############################################################################

# 6.1 Specify the groups of comparison:
older_resid_WMH_High <- older_resid[older_resid$Residual_Severity == 2 &
                                    older_resid$WMH_Residual_Group == "WMH High", ]
older_resid_WMH_Low <- older_resid[older_resid$Residual_Severity == 2 &
                                   older_resid$WMH_Residual_Group == "WMH Low", ]

# 6.2 Specify the backbone detection specification:
top_prop <- 0.1         # Default: Top 10% within each Delta-r sign as candidate
n_perm_edge <- 5000     # Pemutation test 
alpha_fdr <- 0.05       # P-value threshold for FDR correction.
seed_edge <- seed

# Depends on your study scope, you may only interested in positve dAUC, or 
# combined. In this case, you may adjust the following variable for FDR method.
#   1. "combined": BH across ALL selected positive + negative edges.
#   2. "by_direction": BH separately within positive and negative candidate
fdr_scope <- "combined"


# 6.3 Generate regional volume matrices and correlation difference matrix
Node_WMH_High <- GenerateNode_Residualized(older_resid_WMH_High)
Node_WMH_Low <- GenerateNode_Residualized(older_resid_WMH_Low)

X_high <- as.matrix(Node_WMH_High)
X_low <- as.matrix(Node_WMH_Low)
roi_names <- colnames(X_high)

AdjMat_WMH_High <- as.matrix(Compute_AdjacencyMatrix(Node_WMH_High))
AdjMat_WMH_Low <- as.matrix(Compute_AdjacencyMatrix(Node_WMH_Low))

dimnames(AdjMat_WMH_High) <- list(roi_names, roi_names)
dimnames(AdjMat_WMH_Low) <- list(roi_names, roi_names)

Delta_AdjMat <- AdjMat_WMH_High - AdjMat_WMH_Low
diag(Delta_AdjMat) <- 0

# 6.4 Filter and record candidates of backbone edges
# To use the "select_top_edges" function:
#     1. Specify "Positive Delta", "Negative Delta"
#     2. Then define the % threshold using "top_prop" command.
candidate_edges <- rbind(
  select_top_edges(Delta_AdjMat, "Positive Delta", top_prop),
  select_top_edges(Delta_AdjMat, "Negative Delta", top_prop))

# 6.5 Check if there is any candidate edge filtered.
if (nrow(candidate_edges) == 0L) stop("No eligible Delta-r edges found.")

# 6.6 Detailly document the ROI name, Pearson's R, and deltaR in the data frame:
candidate_edges$ROI_1 <- roi_names[candidate_edges$i]
candidate_edges$ROI_2 <- roi_names[candidate_edges$j]
candidate_idx <- as.matrix(candidate_edges[, c("i", "j")])

candidate_edges$r_High <- AdjMat_WMH_High[candidate_idx]
candidate_edges$r_Low <- AdjMat_WMH_Low[candidate_idx]
candidate_edges$Abs_Delta_r <- abs(candidate_edges$Delta_r)

# 6.7 Visualize the candidate edge selection:
AdjBin_Top10_Pos <- make_binary_matrix(candidate_edges, "Positive Delta")
AdjBin_Top10_Neg <- make_binary_matrix(candidate_edges, "Negative Delta")

cat("WMH High N:", nrow(X_high), "| WMH Low N:", nrow(X_low), "\n")
cat("Top-10% positive candidate edges:",
    sum(candidate_edges$Direction == "Positive Delta"), "\n")
cat("Top-10% negative candidate edges:",
    sum(candidate_edges$Direction == "Negative Delta"), "\n")


# 6.8 Permutation test on candidate edges:
X_all <- rbind(X_high, X_low)    # residualised GM volumes for WMH-High&-Low
n_high <- nrow(X_high)           # sample size in WMH-High
n_low <- nrow(X_low)             # sample size in WMH-Low
n_all <- nrow(X_all)             # sample size in paired contrast
m <- nrow(candidate_edges)       # number of candidate backbone edges

# 6.9 Precompute Pearson sufficient statistics
xi <- X_all[, candidate_edges$i, drop = FALSE]  # Extract volumes for the first ROI of every candidate edge
xj <- X_all[, candidate_edges$j, drop = FALSE]  # Extract volumes for the second ROI of every candidate edge


# 6.10 Calculate a moment matrix, which stores all required quantity to 
# calculate Pearson correlation coefficients efficiently during mass univariate testing.
# For details please refer to Function #8 in the Function section
moment_matrix <- cbind(xi, xj, xi^2, xj^2, xi * xj)


# 6.11 Calculate sufficient statistics across all pooled participants.
all_moments <- colSums(moment_matrix)


# 6.12 Verify if the moment matrix works.
observed_moments_high <- colSums(moment_matrix[seq_len(n_high), , drop = FALSE])
observed_moments_low <- all_moments - observed_moments_high
r_high_check <- cor_from_moments(observed_moments_high, n_high, m)
r_low_check <- cor_from_moments(observed_moments_low, n_low, m)


# 6.13 Perform permutation test
extreme_counts <- integer(m)                # Create a vector of length m
observed_delta <- candidate_edges$Delta_r

set.seed(seed_edge)
# Loop permutation
for (b in seq_len(n_perm_edge)) {
  perm_high <- sample.int(n_all, size = n_high, replace = FALSE)
  high_moments <- colSums(moment_matrix[perm_high, , drop = FALSE])
  low_moments <- all_moments - high_moments
  
  r_perm_high <- cor_from_moments(high_moments, n_high, m)
  r_perm_low <- cor_from_moments(low_moments, n_low, m)
  perm_delta <- r_perm_high - r_perm_low

  # Check for floating-point numerical tolerance
  extreme_counts <- extreme_counts +
    as.integer(abs(perm_delta) >= abs(observed_delta))
  
  if (b %% 500L == 0L) {
    cat("Permutations:", b, "/", n_perm_edge, "\n")
  }
}

# If there is a marginal case, you may apply a floating-point tolerance method:
#  extreme_counts <- extreme_counts +
#    as.integer(abs(perm_delta) >= abs(observed_delta) - 1e-12)

candidate_edges$P_raw <- (extreme_counts + 1) / (n_perm_edge + 1)


# 6.14 BH FDR correction
# As specified before -> If indicated "combined", do one FDR correction
# on all positive and negative backbones.
# Otherwise do FDR correction only in positive or negative backbones
# separately.
candidate_edges$P_FDR_combined <- p.adjust(candidate_edges$P_raw, "BH")
candidate_edges$P_FDR_by_direction <- NA_real_

for (d in unique(candidate_edges$Direction)) {
  sel <- candidate_edges$Direction == d
  candidate_edges$P_FDR_by_direction[sel] <-
    p.adjust(candidate_edges$P_raw[sel], "BH")
}

candidate_edges$P_FDR <- if (fdr_scope == "combined") {
    candidate_edges$P_FDR_combined
} else {
    candidate_edges$P_FDR_by_direction
}

candidate_edges$FDR_significant <- candidate_edges$P_FDR < alpha_fdr

AdjBin_FDR_Pos <- make_binary_matrix(candidate_edges, 
                                     "Positive Delta", "FDR_significant")
AdjBin_FDR_Neg <- make_binary_matrix(candidate_edges, 
                                     "Negative Delta", "FDR_significant")


# 6.15 Store the related summary of the permutation test and FDR correction
AdjMat_FDR_Delta <- Delta_AdjMat * (AdjBin_FDR_Pos + AdjBin_FDR_Neg)

FDR_summary <- candidate_edges %>%
  group_by(Direction) %>%
  summarise(
    Candidate_Edges = n(),
    Raw_P_Less_005 = sum(P_raw < 0.05),
    FDR_Significant = sum(FDR_significant),
    .groups = "drop"
  )
print(FDR_summary)


# 6.16 Save all edges, significant-only tables, and matrices.
report_columns <- c("ROI_1", "ROI_2", "Direction", "r_High", "r_Low",
                    "Delta_r", "Abs_Delta_r", "P_raw", "P_FDR",
                    "P_FDR_combined", "P_FDR_by_direction", "FDR_significant")
report <- candidate_edges %>%
  arrange(P_FDR, P_raw, desc(Abs_Delta_r)) %>%
  select(all_of(report_columns))

head(report)
