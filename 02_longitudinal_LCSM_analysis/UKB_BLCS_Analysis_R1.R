###############################################################################
# Project description:
# This R script contains the code used in the manuscript, R1 revision
# " Common vascular white matter lesions associate with heterogeneous grey
#   matter network alterations"
#
# In this piece of revised code, it contains the BLCS analysis for Aim-3
# Author: Guocheng Jiang
# Version: 3.2 (Last edits: Dec 7th 2026)
# R-version: 4.5.0
###############################################################################
# Load related libraries
library(dplyr)
library(ggplot2)
library(lavaan)

###############################################################################
# Step 1: Prepare for the BLCS entry
# Note, the variable entered here must align with the column name defined below.
###############################################################################
Ourdata <- dplyr::select(Longitudinal_BLCS_frame, 
                         
                         # Regional grey matter volume measurements
                         ROI_baseline, 
                         ROI_followup,
                         
                         # Log-transformed WMH volume measurements
                         WMH_vol_baseline_log_ml, 
                         WMH_vol_followup_log_ml,
                         
                         # Confound variables
                         Age_baseline_imaging, 
                         Sex_value, 
                         eTIV_baseline_L,
                         days_elapsed)

colnames(Ourdata) <- c("ROIVol1",
                       "ROIVol2",
                       "WMHVol1",
                       "WMHVol2",
                       "Age",
                       "Sex",
                       "eTIV",
                       "Days_elapsed")


###############################################################################
# Step 2: Run the BLCS analysis
###############################################################################

BLCS_confound_ctrl<-'

ROIVol2 ~ 1*ROIVol1       # This parameter regresses ROIVol2 perfectly on ROIVol1
dROIVol1 =~ 1*ROIVol2     # This defines the latent change score factor as measured perfectly by scores on ROIVol2
dROIVol1 ~ 1              # This estimates the intercept of the change score
ROIVol1 ~ 1               # This estimates the intercept of ROIVol1
ROIVol2 ~ 0*1             # This constrains the intercept of ROIVol2 to 0

WMHVol2 ~ 1*WMHVol1       # This parameter regresses WMHVol2 perfectly on WMHVol1
dWMH1 =~ 1*WMHVol2        # This defines the latent change score factor as measured perfectly by scores on WMHVol2
WMHVol2 ~ 0*1             # This line constrains the intercept of WMHVol2 to 0
WMHVol2 ~~ 0*WMHVol2      # This fixes the residual variance of WMHVol2 to 0

dROIVol1 ~~ dROIVol1      # This estimates the variance of the change scores
ROIVol1 ~~ ROIVol1        # This estimates the variance of ROIVol1
ROIVol2 ~~ 0*ROIVol2      # This fixes the residual variance of ROIVol2 to 0

dWMH1 ~ 1                 # This estimates the intercept of the change score
WMHVol1 ~ 1               # This estimates the intercept of WMHVol1
dWMH1 ~~ dWMH1            # This estimates the variance of the change scores
WMHVol1 ~~ WMHVol1        # This estimates the variance of WMHVol1

# Adjustment for baseline confounding variables

ROIVol1 ~ Age + Sex + eTIV
WMHVol1 ~ Age + Sex + eTIV
dROIVol1 ~ Age + Sex + eTIV + Days_elapsed
dWMH1 ~ Age + Sex + eTIV + Days_elapsed

# BLCS coupling and self-feedback parameters
dWMH1 ~ ROIVol1 + WMHVol1      # ROI-to-WMH coupling and WMH self-feedback
dROIVol1 ~ WMHVol1 + ROIVol1   # WMH-to-ROI coupling and ROI self-feedback
ROIVol1 ~~ WMHVol1             # Baseline ROI and WMH volume covariance
dROIVol1 ~~ dWMH1              # Latent change-score residual covariance

'

# SEM fitting
fitBLCS_fixedx <- sem(
  BLCS_confound_ctrl,
  data = Ourdata,
  estimator = "MLR",
  fixed.x = TRUE,
  missing = "fiml",
  auto.cov.y = FALSE
)

# Check convergence
lavInspect(fitBLCS_fixedx, "converged")

# Inspect model results
summary(
  fitBLCS_fixedx,
  fit.measures = TRUE,
  standardized = TRUE,
  rsquare = TRUE
)
