# Main function for point estimate from MSM
MSMmodel <- function(data, fw_length = 1830) {
  
  IPCWfunc <- function(data, group) { 
    df <- data |> filter(arm == group)
    
    # Censoring weights: Both time-fixed and time-varying covariates
    cens_gam <- glm(cens ~ age_gr2 + age_gr3 + female + dex_era2 + dex_era3 +
                      Hispanic + NH_Black + HI_public + HI_private + cyto_risk_hd2 + 
                      cyto_risk_hd3 + rct_enroll_hd + dexrazoxane +
                      anc_low_hd + cns_aml_hd + emd_yn_hd + icu_cv_admit_72h +
                      bmi_gr_hd2 + bmi_gr_hd3 + bmi_gr_hd4 +
                      bsi_pos_l1 + any_icu_care_l1 +  bp_systolic_l1 + 
                      Antifungals_l1 + Treatment_any_l1 + bs(day, df = 3),
                    family   = binomial(link = "logit"),
                    data     = df)
    
    ## Probability of uncensoring (remaining in the sample)
    df$p_uncens <- 1 - predict(cens_gam, newdata = df, type = 'response')
    
    # If day is greater than frontline, assign to 1, as no censoring after frontline
    df <- df |> mutate(p_uncens = if_else(day > fl_dur, 1, p_uncens))
    
    # day 0 = no censoring
    df <- df |> mutate(p_uncens = if_else(day == 0, 1, p_uncens))
    
    # P uncensoring during follow-up
    df <- df |> 
      group_by(record_id) |>
      mutate(p_uncens_cum = cumprod(p_uncens)) |> 
      ungroup()
    
    # Calculate IPCW
    df <- df |> mutate(IPCW = 1/p_uncens_cum)
    
    # Truncate outliers
    w99  <- quantile(df$IPCW, p = 0.99) |> as.numeric()
    df <- df |> mutate(IPCW = if_else(IPCW > w99, w99, IPCW))

    
    #----- Outcome model (prediction)
    #==========================================================================.
    # standardized for baseline covariates (i.e., doubly robust type)
    outcome_m <- glm(outcome ~ age_gr2 + age_gr3 + female + dex_era2 + dex_era3 +
                       Hispanic + NH_Black + HI_public + HI_private + cyto_risk_hd2 + 
                       cyto_risk_hd3 + rct_enroll_hd + dexrazoxane +
                       anc_low_hd + cns_aml_hd + emd_yn_hd + icu_cv_admit_72h +
                       bmi_gr_hd2 + bmi_gr_hd3 + bmi_gr_hd4 + bs(day, df = 3),
                     data = df, weights = IPCW, family = quasibinomial())
    
    
    # Create baseline sample for prediction (for RD estimate later)
    df_bs = df |> filter(day == 0) |>
      select(record_id, day, age_gr2, age_gr3, female, dex_era2, dex_era3, 
             Hispanic, NH_Black,  HI_public, HI_private, cyto_risk_hd2, 
             cyto_risk_hd3, rct_enroll_hd, dexrazoxane, anc_low_hd, 
             cns_aml_hd, emd_yn_hd ,icu_cv_admit_72h, bmi_gr_hd2, 
             bmi_gr_hd3, bmi_gr_hd4)
    
    n <- nrow(df_bs)
    # Create follow-up frame for prediction
    df_fw     <- df_bs[rep(1:n, each = fw_length+1), ]
    df_fw$day <- rep(0:fw_length, times = n)

    # Predict probability of not having event at each visit
    df_fw$p <- 1 - predict(outcome_m, newdata = df_fw, type = "response")
    df_fw   <- df_fw |> mutate(p = if_else(day == 0, 1, p))
    
    # We calculate survival by taking the cumulative product by individual
    df_fw <- df_fw |>
      arrange(record_id, day) |>
      group_by(record_id) |>
      mutate(p_surv = cumprod(p)) |>
      ungroup()
    
    # Average overall all paticipants and calculate CIF
    df_fw_sum <- df_fw |>
      group_by(day) |>
      summarise(p_surv  = mean(p_surv),
                .groups = "drop") |>
      mutate(cum_ind = 1 - p_surv)
    
    df_fw_sum$arm <- group
    
    result_df <- list(df_IPCW = df,
                      df_out = df_fw_sum)
    return(result_df)
  }
  
  # Arm 1: Control group
  #----------------------------------------------------------------------------.
  df_c <- IPCWfunc(data = data, group = "Control")
  
  # Arm 2: BB group
  #----------------------------------------------------------------------------.
  df_bb <- IPCWfunc(data = data, group = "BB")
  
  # Arm 3: ACEi group
  #----------------------------------------------------------------------------.
  df_ace <- IPCWfunc(data = data, group = "ACEi")
  
  # DF with IPCW, combined 3 arms to estimate HR (by pooled logistic)
  df_all_IPCW <- rbind(df_c$df_IPCW, df_bb$df_IPCW, df_ace$df_IPCW)
  
  df_all_IPCW <- df_all_IPCW |>
    mutate(arm_BB = if_else(arm == "BB", 1, 0),
           arm_ACEi = if_else(arm == "ACEi", 1, 0))
  
  # Hazard Ratio via pooled logistic regression  (standardized for baseline covariates)
  pool_logit <- glm(outcome ~ arm_BB + arm_ACEi + age_gr2 + age_gr3 + female + dex_era2 + dex_era3 +
                      Hispanic + NH_Black + HI_public + HI_private + cyto_risk_hd2 + 
                      cyto_risk_hd3 + rct_enroll_hd + dexrazoxane +
                      anc_low_hd + cns_aml_hd + emd_yn_hd + icu_cv_admit_72h +
                      bmi_gr_hd2 + bmi_gr_hd3 + bmi_gr_hd4 + bs(day, df = 3),
                    data = df_all_IPCW, weights = IPCW, family = quasibinomial())
  
  # Only extract point estimate, no need robust SE, we will do bootstrap later
  pool_logit_hz <- pool_logit$coefficients
  
  # Data frame with result (for plots)
  df_out <- rbind(df_c$df_out, df_bb$df_out, df_ace$df_out) |>
    arrange(arm, day)
  
  result_df2 <- list(df_out  = df_out,
                     HR_BB   = exp(pool_logit_hz[2]),
                     HR_ACEi = exp(pool_logit_hz[3]))
  return(result_df2)
  
}




#--- Function to extract point estimates from MSM
extract_msm <- function(model) {
  indat <- model[[1]]
  
  indat <- indat |>
    mutate(p_surv0 = if_else(day == 0, 0, p_surv)) |>
    group_by(arm) |>
    mutate(RMST = cumsum(p_surv0),
           cumhaz = -log(p_surv0),
           cumhaz = if_else(is.infinite(cumhaz), NA, cumhaz)) |>
    ungroup() |>
    select(-p_surv0)
  
  indat2 <- indat |>
    group_by(arm) |>
    summarise(
      cumhaz = mean(cumhaz, na.rm = T)) |> 
    ungroup()
  
  HR_BB = model$HR_BB
  HR_ACEi = model$HR_ACEi
  
  # 1 - 5 years intervals
  indat_out <- indat|>
    filter(day %in% c(365, 730, 1095, 1460, 1830)) |>
    arrange(day, arm) |>
    select(day, arm, p_surv, cum_ind, RMST) |>
    mutate(p_surv = p_surv*100,
           cum_ind = cum_ind*100)
  
  outdat <- list(
    df_surv = indat_out,
    HR_BB = HR_BB,
    HR_ACEi = HR_ACEi
  )
  
  return(outdat)
}



#--- Function to compute survival probability, CIF, and RMST
compare_msm <- function(output) {
  output <- output[[1]]
  outdat <- pivot_wider(output, 
                        names_from = "arm", 
                        id_cols = "day",
                        values_from = c("p_surv", "cum_ind", "RMST"))
  outdat <- outdat |>
    mutate(s_BB_C      = p_surv_BB - p_surv_Control,
           s_ACEi_C    = p_surv_ACEi - p_surv_Control,
           RD_BB_C     = cum_ind_BB - cum_ind_Control,
           RD_ACEi_C   = cum_ind_ACEi - cum_ind_Control,
           RR_BB_C     = cum_ind_BB/cum_ind_Control,
           RR_ACEi_C   = cum_ind_ACEi/cum_ind_Control,
           RMST_BB_C   = RMST_BB - RMST_Control,
           RMST_ACEi_C = RMST_ACEi - RMST_Control) |>
    select(day, s_BB_C, s_ACEi_C, RD_BB_C, RD_ACEi_C, RR_BB_C, RR_ACEi_C,
           RMST_BB_C, RMST_ACEi_C)
  
  return(outdat)
}







#--- Bootstrap function
boot_msm <- function(i, data, fw_length = 1830) {

  # 1. Create bootstrap dataset
  # Resampling based on id and store in `boot` dataset
  clusters <- names(table(data$record_id))
  index    <- sample(1:length(clusters), length(clusters), replace = TRUE)
  bb       <- table(clusters[index])

  resam_arm <- function(indat, group) {
    indat   <- indat |> filter(arm == group)
    boot    <- NULL
    
    for(zzz in 1:max(bb)) {
      cc     <- indat[indat$record_id %in% names(bb[bb %in% c(zzz:max(bb))]), ]
      cc$bid <- paste0(cc$record_id, zzz)
      boot   <- rbind(boot, cc)
    }
    
    boot <- boot |> rename(old_id = record_id,
                           record_id = bid)
    return(boot)
  }
  

  boot_c   <- resam_arm(data, group = "Control")
  boot_bb  <- resam_arm(data, group = "BB")
  boot_ace <- resam_arm(data, group = "ACEi")

  boot_dat <- rbind(boot_c, boot_bb, boot_ace)
  
  # 2. fit MSM model
  fit1o <- MSMmodel(data = boot_dat, fw_length = fw_length) 
  fit1m <- fit1o |> extract_msm()
  fit2m <- fit1m |> compare_msm()

  result_out <- list(fit1 = fit1m[[1]], 
                     fit2 = fit2m, 
                     HR_BB = fit1m$HR_BB,
                     HR_ACEi = fit1m$HR_ACEi)

  return(result_out)
}






# Functions to calculate bias corrected CI
est_BC <- function(model){
  fit1m <- model |> extract_msm()
  fit2m <- fit1m |> compare_msm()
  
  result_out <- list(fit1 = fit1m[[1]], 
                     fit2 = fit2m, 
                     HR_BB = fit1m$HR_BB,
                     HR_ACEi = fit1m$HR_ACEi)
  return(result_out)
}

bc_ci <- function(boot_est, point_est, conf = 0.95) {
  # z0 — Bias-correction factor
  prop_less <- mean(boot_est < point_est)
  z0 <- qnorm(prop_less)
  
  # Adjusted quantiles
  alpha <- (1 - conf) / 2
  z_alpha1 <- qnorm(alpha)
  z_alpha2 <- qnorm(1 - alpha)
  
  adj1 <- pnorm(2 * z0 + z_alpha1)
  adj2 <- pnorm(2 * z0 + z_alpha2)
  
  # Return BC interval
  lower <- quantile(boot_est, adj1)
  upper <- quantile(boot_est, adj2)
  
  return(c(lower = lower, upper = upper))
}




#--- Running bootstrap and extract result (calls previous functions)
run_boot_extract <- function(data, B, model_ori, fw_length = 1830) {
  
  df_all_ori <- est_BC(model_ori)
  
  boot_results <- future_map(
    1:B,
    boot_msm,
    data      = data,
    fw_length = fw_length,
    .options  = furrr_options(
      seed    = TRUE
    ),
    .progress = TRUE
  )
  
  # Align 2 lists
  boot_lists <- purrr::transpose(boot_results)
  
  # Extract 2 output data
  df1_all <- map2_dfr(
    boot_lists$fit1,
    seq_along(boot_lists$fit1),
    ~ mutate(.x, replicate = .y)
  )
  
  df2_all <- map2_dfr(
    boot_lists$fit2,
    seq_along(boot_lists$fit2),
    ~ mutate(.x, replicate = .y)
  )
  
  df_HRBB <- map2_dfr(
    boot_lists$HR_BB,
    seq_along(boot_lists$HR_BB),
    function(HR_BB, i) {
      as.data.frame(HR_BB) |>
        mutate(replicate = i)
    }
  )
  
  df_HRACEi <- map2_dfr(
    boot_lists$HR_ACEi,
    seq_along(boot_lists$HR_ACEi),
    function(HR_ACEi, i) {
      as.data.frame(HR_ACEi) |>
        mutate(replicate = i)
    }
  )

  
  # Extract 95% CIs for "p_surv", "cum_ind", "RMST" (supplementary results)
  # Original estimate
  df1_all_ori <- df_all_ori$fit1

  
  arm_name <- c("ACEi", "BB", "Control")
  time_period <- c(365, 730, 1095, 1460, 1830)
  target_est <- c("p_surv", "cum_ind", "RMST")
  
  
  # create empty data frame
  res1 <- data.frame(
    arm = character(),
    time = numeric(),
    est = character(),
    lb = numeric(),
    ub = numeric(),
    stringsAsFactors = FALSE
  )

  
  for (arm_i in arm_name) {
    for (t in time_period) {
      for (est in target_est) {
        
        df1_b <- df1_all |> 
          filter(arm == arm_i, day == t) |>
          pull(est)
        
        df1_ori <- df1_all_ori |> 
          filter(arm == arm_i & day == t) |>
          pull(est)
        
        res_ci <- bc_ci(boot_est = df1_b, point_est = df1_ori)
        
        # store into results
        res1 <- rbind(
          res1,
          data.frame(
            arm = arm_i,
            time = t,
            est = est,
            lb = res_ci[[1]],
            ub = res_ci[[2]],
            stringsAsFactors = FALSE))
      }
    }
  }
  
  res1 <- res1 |>
    pivot_wider(
      id_cols = c(arm, time),
      names_from = est,
      values_from = c(lb, ub)
    )
  
  
  # Extract 95% CIs for "RD", "RR", "RMST" (main results)
  df2_all_ori <- df_all_ori$fit2
  
  target_est2 <- c("s_BB_C", "s_ACEi_C", "RD_BB_C", "RD_ACEi_C",
                   "RR_BB_C", "RR_ACEi_C", "RMST_BB_C", "RMST_ACEi_C")
  
  
  res2 <- data.frame(
    time = numeric(),
    est = character(),
    lb = numeric(),
    ub = numeric(),
    stringsAsFactors = FALSE
  )
  
  
  for (t in time_period) {
    for (est in target_est2) {
      df2_b <- df2_all |> 
        filter(day == t) |>
        pull(est)
      
      df2_ori <- df2_all_ori |> 
        filter(day == t) |>
        pull(est)
      
      res_ci <- bc_ci(boot_est = df2_b, point_est = df2_ori)
      
      # store into results
      res2 <- rbind(
        res2,
        data.frame(
          time = t,
          est = est,
          lb = res_ci[[1]],
          ub = res_ci[[2]],
          stringsAsFactors = FALSE
        )
      )
    }
  }
  
  res2 <- res2 |>
    pivot_wider(
      id_cols = c(time),
      names_from = est,
      values_from = c(lb, ub)
    )
  
  
  # HR for BB
  HR_BB_ci <- bc_ci(boot_est = df_HRBB$HR_BB, point_est = df_all_ori$HR_BB)
  res_BB <- data.frame(HR_BB_lb = HR_BB_ci[[1]],
                       HR_BB_ub = HR_BB_ci[[2]])
  

  # HR for ACEi
  HR_ACEi_ci <- bc_ci(boot_est = df_HRACEi$HR_ACEi, point_est = df_all_ori$HR_ACEi)
  res_ACEi <- data.frame(HR_ACEi_lb = HR_ACEi_ci[[1]],
                         HR_ACEi_ub = HR_ACEi_ci[[2]])

  outdat <- list(tabsum1       = res1, 
                 tabsum2       = res2,
                 res_BB        = res_BB,
                 res_ACEi      = res_ACEi)
  return(outdat)
}



