## Initiation of ACE Inhibitors or Beta-Blockers During Chemotherapy for Pediatric Acute Myeloid Leukemia and Impacts on Cardiac Function and Survival: A Target Trial Emulation

This GitHub repository contains **sample R code** for the main analyses of this paper.

---

## Main Execution Files

### 1. `01_cloning_censoring_data_creation.R`

Creates daily data for subsequent modeling steps.

**Required data:**
- Original data containing all information except time-varying covariates  
- Daily data for time-varying covariates  

**Required functions:**
- `clone_censor_func`: applies predefined clone-censoring rules  
- `daily_data_func`: converts data to daily format  

---

### 2. `02_MSM_modeling.R`

Contains **sample code** for analyzing the main results.

**Required dataset:**
- Daily data generated from `01_cloning_censoring_data_creation.R`

**Required functions (from `MSM_model.R` file):**
- `MSMmodel`: main function for MSM  
- `run_boot_extract`: bootstrap function to estimate confidence intervals (CIs)  
- Utility functions (e.g., `extract_msm`, `compare_msm`) to extract point estimates and CIs  


