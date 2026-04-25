# This file creates daily data for the modeling steps.
# Required data:
#     (1) the original data containing all information except time-varying covariates
#     (2) the daily data for time-varying covariates
# Required functions:
#     (1) clone_censor_func to apply predefined clone-censoring rules
#     (2) daily_data_func to convert data to daily format
#===============================================================================
library(tidyverse)
library(splines)

# Define some functions
`%out%` <- function(a,b) ! a %in% b

mischeck <- function(dat) {
  sapply(dat, function(x){sum(is.na(x))}) |> t() |> t()
}

idcheck <- function(dat) {
  dat |> pull(record_id) |> unique() |> length()
}

#----- 2 functions needed
#===============================================================================
# Function to apply clone-censoring rules
source("clone_censor_func.R")
# Function to convert data to daily data
source("daily_data_func.R")


#----- 2 data sets needed
#===============================================================================
# Main data
df <- readRDS("02Data/Analytic/AML_pharmacy_5y.RDS")

# Time-varying covariates data
df_cov_day <- readRDS("02Data/Analytic/df_cov_day.RDS")


# Only select covariates to save memory
sel_cov <- c("age_gr2", "age_gr3", "female", "dex_era2", "dex_era3", "Hispanic", "NH_Black",
             "HI_public", "HI_private", "dexrazoxane", "icu_cv_admit_72h", "cyto_risk_hd2", 
             "cyto_risk_hd3", "rct_enroll_hd", "bmi_gr_hd2", "bmi_gr_hd3",
             "bmi_gr_hd4", "anc_low_hd", "cns_aml_hd", "emd_yn_hd", "year_start")


#----- Create datasets
#===============================================================================
#----- LVSD 2+
# Applying clone-censor rules
df_lvsd2 <- clone_censor_func(bb      = "BB_lvsd2",
                              t_bb    = "t_BB_lvsd2", 
                              acei    = "ACEi_lvsd2", 
                              t_acei  = "t_ACEi_lvsd2",
                              t_fl    = "fl_dur", 
                              event   = "echo_c2", 
                              t_event = "t_echo_c2", 
                              data    = df)  |>
  select(record_id, outcome, t_outcome, cens, t_cens, arm, fl_dur, all_of(sel_cov)) 
# Convert to daily data
lvsd2_daily <- daily_data_func(data = df_lvsd2, data_cov = df_cov_day)



#----- OS
# Applying clone-censor rules
df_os <- clone_censor_func(bb      = "BB_lvsd2",
                           t_bb    = "t_BB_lvsd2", 
                           acei    = "ACEi_lvsd2", 
                           t_acei  = "t_ACEi_lvsd2", 
                           t_fl    = "fl_dur", 
                           event   = "death", 
                           t_event = "t_os", 
                           data    = df) |>
  select(record_id, outcome, t_outcome, cens, t_cens, arm, fl_dur, all_of(sel_cov))
# Convert to daily data
os_daily <- daily_data_func(data = df_os, data_cov = df_cov_day)



#----- EFS
# Applying clone-censor rules
df_efs <- clone_censor_func(bb      = "BB_efs", 
                            t_bb    = "t_BB_efs", 
                            acei    = "ACEi_efs", 
                            t_acei  = "t_ACEi_efs", 
                            t_fl    = "fl_dur", 
                            event   = "efs", 
                            t_event = "t_efs", 
                            data    = df) |>
  select(record_id, outcome, t_outcome, cens, t_cens, arm, fl_dur, all_of(sel_cov))

# Convert to daily data
efs_daily <- daily_data_func(data = df_efs, data_cov = df_cov_day)





#----- RFS 
df <- df |>
  mutate(
    # For relapse but before any LVSD 2+
    BB_lvsd_rel       = if_else(t_BB_lvsd2 < t_rfs, BB_lvsd2, 0),
    t_BB_lvsd_rel     = if_else(BB_lvsd_rel == 1, t_BB_lvsd2, t_os),
    ACEi_lvsd_rel     = if_else(t_ACEi_lvsd2 < t_rfs, ACEi_lvsd2, 0),
    t_ACEi_lvsd_rel   = if_else(ACEi_lvsd_rel == 1, t_ACEi_lvsd2, t_os)
  )

# Applying clone-censor rules
df_rfs <- clone_censor_func(bb      = "BB_lvsd_rel",
                            t_bb    = "t_BB_lvsd_rel", 
                            acei    = "ACEi_lvsd_rel", 
                            t_acei  = "t_ACEi_lvsd_rel", 
                            t_fl    = "fl_dur", 
                            event   = "rfs", 
                            t_event = "t_rfs", 
                            data    = df) |>
  select(record_id, outcome, t_outcome, cens, t_cens, arm, fl_dur, all_of(sel_cov))

# Convert to daily data
rfs_daily <- daily_data_func(data = df_rfs, data_cov = df_cov_day)


# Save all datasets
saveRDS(lvsd2_daily, "clone_lvsd2_daily.RDS")
saveRDS(os_daily, "clone_os_daily.RDS")
saveRDS(efs_daily, "clone_efs_daily.RDS")
saveRDS(rfs_daily, "clone_rfs_daily.RDS")



