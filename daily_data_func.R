# This function converts data into a daily format for merging with
# time-varying covariates in subsequent steps
# The inputs include data after applying clone-censoring (i.e., "data")
# and time-varying covariate data, which is already in daily format (i.e., "data_cov").
#===============================================================================
daily_data_func <- function(data, data_cov) {
  # extract baseline covariates
  # df base
  df_base <- data |> filter(arm == "Control") |>
    select(record_id, all_of(sel_cov))
  
  split_dat <- function(data, group) { 
    indat <- data |> filter(arm == group)
    
    indat <- indat |>
      mutate(t_cens    = ceiling(t_cens*30.5),
             t_outcome = ceiling(t_outcome*30.5),
             fl_dur    = ceiling(fl_dur*30.5))
    
    # df outcome
    df_outcome <- indat |> select(record_id, outcome, t_outcome) |>
      rename(day = t_outcome)
    
    # df censoring
    df_cens <- indat |> select(record_id, cens, t_cens) |>
      rename(day = t_cens)
    
    df_cens2 <- indat |> select(record_id, t_cens) 
    
    # Frontline variable
    df_fl <- indat |> select(record_id, fl_dur) 
    
    # Convert to daily data
    df_day1r <- indat |> select(record_id, t_outcome)
    
    # Create patient-day data
    df_day <- df_day1r |> 
      rename(day = t_outcome) |>
      mutate(day = map(day, ~0:.x)) |>
      unnest(day) |>
      arrange(record_id, day)
    
    
    # merge with data outcome and data censoring
    df_day <- df_day |>
      left_join(df_outcome, by = c("record_id", "day")) |>
      left_join(df_cens, by = c("record_id", "day"))
    
    df_day <- df_day |>
      mutate_at(c("outcome", "cens"), function(x){x = if_else(is.na(x), 0, x)})
    
    # merge with frontline timeline
    df_day <- df_day |> 
      left_join(df_fl, by = "record_id") |> 
      left_join(df_cens2, by = "record_id")
    
    # Merge with time-varying covariates
    df_day <- df_day |>
      left_join(data_cov, by = c("record_id", "day"))
    
    df_day$arm <- group
    
    return(df_day)
  }
  
  # Arm 1: Control group
  #----------------------------------------------------------------------------.
  df_long_c <- split_dat(data = data, group = "Control")
  
  # Arm 2: BB group
  #----------------------------------------------------------------------------.
  df_long_bb <- split_dat(data = data, group = "BB")
  
  # Arm 3: ACEi group
  #----------------------------------------------------------------------------.
  df_long_ace <- split_dat(data = data, group = "ACEi")
  
  # Final dataset
  df_all <- rbind(df_long_c, df_long_bb, df_long_ace) 
  
  df_all <- df_all|> 
    arrange(arm, record_id, day) |>
    select(arm, record_id, day, names(df_all))
  
  # Change censoring = missing
  df_all <- df_all |> 
    mutate(outcome = if_else(cens == 1, NA, outcome))
  
  # merge with baseline data
  df_all <- df_all |> left_join(df_base, by = c("record_id"))
  
  return(df_all)
  
}
