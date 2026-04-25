# This function applies the predefined clone-censoring rules for each outcome.
# The inputs include:
# bb: indicator for BB use
# t_bb: time of first BB use
# acei: indicator for ACEi use
# t_acei: time of first ACEi use
# t_fl: indicator of the frontline chemotherapy period
# event: indicator for the event of interest
# t_event: time to the event of interest
# data: input cleaned original data
# The output is the dataset after applying clone-censoring rules,
# ready to be converted to daily data in the subsequent step.
#===============================================================================
clone_censor_func <- function(bb, t_bb, acei, t_acei, t_fl, event, t_event, data = df) {
  data <- data |>
    rowwise() |>
    mutate(
      bb          = get(bb),
      t_bb        = get(t_bb),
      acei        = get(acei),
      t_acei      = get(t_acei),
      t_fl        = get(t_fl),
      event       = get(event),
      t_event     = get(t_event),
      any_treat   = if_else(bb == 1 | acei == 1, 1, 0),
      t_any_treat = min(t_bb, t_acei)
    ) |> ungroup()
  
  # Clone to each arm
  df_control <- data
  df_BB      <- data
  df_ACE     <- data
  
  df_control$arm <- "Control"
  df_BB$arm      <- "BB"
  df_ACE$arm     <- "ACEi"
  
  
  
  # Censoring for Control clone
  #-----------------------------------------------------------------------------
  #   If receiving no treatment (A --> D)
  #     efs = efs, t_efs = t_efs 
  #     censored = 0, t_cen = min(t_efs, fl_end)
  
  df_control <- df_control |>
    rowwise() |>
    mutate(
      outcome   = if_else(any_treat == 0, event, NA),
      t_outcome = if_else(any_treat == 0, t_event, NA),
      cens      = if_else(any_treat == 0, 0, NA),
      t_cens    = if_else(any_treat == 0, min(t_event, t_fl), NA)
    ) |>
    ungroup()
  
  #   If receiving any treatment 
  #     If t_treatment < fl_end (G N)
  #       efs = 0, t_efs = t_treatment
  #       censored = 1, t_cen = t_treatment
  #     If t_treatment > fl_end (E F)
  #       efs = efs, t_efs = t_efs
  #       censored = 0, t_cen = fl_end
  
  df_control <- df_control |>
    rowwise() |>
    mutate(
      outcome   = if_else(any_treat == 1 & t_any_treat <= t_fl, 0, outcome),
      t_outcome = if_else(any_treat == 1 & t_any_treat <= t_fl, t_any_treat, t_outcome),
      cens      = if_else(any_treat == 1 & t_any_treat <= t_fl, 1, cens),
      t_cens    = if_else(any_treat == 1 & t_any_treat <= t_fl, t_any_treat, t_cens),
      
      outcome   = if_else(any_treat == 1 & t_any_treat > t_fl, event, outcome),
      t_outcome = if_else(any_treat == 1 & t_any_treat > t_fl, t_event, t_outcome),
      cens      = if_else(any_treat == 1 & t_any_treat > t_fl, 0, cens),
      t_cens    = if_else(any_treat == 1 & t_any_treat > t_fl, t_fl, t_cens)
    ) |>
    ungroup()
  
  
  # Censoring for BB clone
  #-----------------------------------------------------------------------------
  # •	If receiving no treatment
  #     o	If t_efs < fl_end (B -> C)
  #         	efs = efs, t_efs = t_efs
  #         	censored = 0, t_cen = t_efs
  #     o	If t_efs > fl_end (A, D)
  #         	efs = 0, t_efs = fl_end 
  #         	censored = 1, t_cen = fl_end
  # •	If receiving any treatment AND t_treatment > fl_end (E  F)
  #     	efs = 0, t_efs = fl_end 
  #    	censored = 1, t_cen = fl_end
  
  df_BB <- df_BB |>
    rowwise() |>
    mutate(
      # B, C
      outcome   = if_else(any_treat == 0 & t_event <= t_fl, event, NA),
      t_outcome = if_else(any_treat == 0 & t_event <= t_fl, t_event, NA),
      cens      = if_else(any_treat == 0 & t_event <= t_fl, 0, NA),
      t_cens    = if_else(any_treat == 0 & t_event <= t_fl, t_event, NA),
      # A, D
      outcome   = if_else(any_treat == 0 & t_event > t_fl, 0, outcome),
      t_outcome = if_else(any_treat == 0 & t_event > t_fl, t_fl, t_outcome),
      cens      = if_else(any_treat == 0 & t_event > t_fl, 1, cens),
      t_cens    = if_else(any_treat == 0 & t_event > t_fl, t_fl, t_cens),
      # E --> F
      outcome   = if_else(any_treat == 1 & t_any_treat > t_fl, 0, outcome),
      t_outcome = if_else(any_treat == 1 & t_any_treat > t_fl, t_fl, t_outcome),
      cens      = if_else(any_treat == 1 & t_any_treat > t_fl, 1, cens),
      t_cens    = if_else(any_treat == 1 & t_any_treat > t_fl, t_fl, t_cens)) |>
    ungroup()
  
  # •	If receiving BB only (G -> H) OR receiving both BB and ACEi with t_BB < t_ACEi (K -> L)
  #     	efs = efs, t_efs = t_efs
  #     	censored = 0, t_cen = t_BB
  
  df_BB <- df_BB |>
    rowwise() |>
    mutate(
      outcome   = if_else(((bb == 1 & acei == 0) | (t_bb <= t_acei)) & t_bb <= t_fl, event, outcome),
      t_outcome = if_else(((bb == 1 & acei == 0) | (t_bb <= t_acei)) & t_bb <= t_fl, t_event, t_outcome),
      cens      = if_else(((bb == 1 & acei == 0) | (t_bb <= t_acei)) & t_bb <= t_fl, 0, cens),
      t_cens    = if_else(((bb == 1 & acei == 0) | (t_bb <= t_acei)) & t_bb <= t_fl, t_bb, t_cens)) |>
    ungroup()
  
  # •	If receiving ACEi only (I  J) OR receiving both BB and ACEi with t_BB > t_ACEi (M  N)
  #     	efs = 0, t_efs = t_ACEi
  #     	censored = 1, t_cen = t_ACEi
  
  df_BB <- df_BB |>
    rowwise() |>
    mutate(
      outcome   = if_else(((bb == 0 & acei == 1) | (t_bb > t_acei)) & t_acei <= t_fl, 0, outcome),
      t_outcome = if_else(((bb == 0 & acei == 1) | (t_bb > t_acei)) & t_acei <= t_fl, t_acei, t_outcome),
      cens      = if_else(((bb == 0 & acei == 1) | (t_bb > t_acei)) & t_acei <= t_fl, 1, cens),
      t_cens    = if_else(((bb == 0 & acei == 1) | (t_bb > t_acei)) & t_acei <= t_fl, t_acei, t_cens)) |>
    ungroup()
  
  # Censoring for ACEi clone
  #-----------------------------------------------------------------------------
  # •	If receiving no treatment
  #     o	If t_efs < fl_end (B C)
  #       	efs = efs, t_efs = t_efs
  #       	censored = 0, t_cen = t_efs
  #     o	If t_efs > fl_end (A, D)
  #       	efs = 0, t_efs = fl_end 
  #       	censored = 1, t_cen = fl_end
  # •	If receiving any treatment AND t_treatment > fl_end (E  F)
  #       	efs = 0, t_efs = fl_end 
  #       	censored = 1, t_cen = fl_end
  
  df_ACE <- df_ACE |>
    rowwise() |>
    mutate(
      # B, C
      outcome   = if_else(any_treat == 0 & t_event <= t_fl, event, NA),
      t_outcome = if_else(any_treat == 0 & t_event <= t_fl, t_event, NA),
      cens      = if_else(any_treat == 0 & t_event <= t_fl, 0, NA),
      t_cens    = if_else(any_treat == 0 & t_event <= t_fl, t_event, NA),
      # A, D
      outcome   = if_else(any_treat == 0 & t_event > t_fl, 0, outcome),
      t_outcome = if_else(any_treat == 0 & t_event > t_fl, t_fl, t_outcome),
      cens      = if_else(any_treat == 0 & t_event > t_fl, 1, cens),
      t_cens    = if_else(any_treat == 0 & t_event > t_fl, t_fl, t_cens),
      # E --> F
      outcome   = if_else(any_treat == 1 & t_any_treat > t_fl, 0, outcome),
      t_outcome = if_else(any_treat == 1 & t_any_treat > t_fl, t_fl, t_outcome),
      cens      = if_else(any_treat == 1 & t_any_treat > t_fl, 1, cens),
      t_cens    = if_else(any_treat == 1 & t_any_treat > t_fl, t_fl, t_cens)) |>
    ungroup()
  
  
  # •	If receiving BB only (G  H) OR receiving both BB and ACEi with t_BB < t_ACEi (K  L)
  #     	efs = 0, t_efs = t_BB
  #     	censored = 1, t_cen = t_BB
  
  df_ACE <- df_ACE |>
    rowwise() |>
    mutate(
      outcome   = if_else(((bb == 1 & acei == 0) | (t_bb < t_acei)) & t_bb <= t_fl, 0, outcome),
      t_outcome = if_else(((bb == 1 & acei == 0) | (t_bb < t_acei)) & t_bb <= t_fl, t_bb, t_outcome),
      cens      = if_else(((bb == 1 & acei == 0) | (t_bb < t_acei)) & t_bb <= t_fl, 1, cens),
      t_cens    = if_else(((bb == 1 & acei == 0) | (t_bb < t_acei)) & t_bb <= t_fl, t_bb, t_cens)) |>
    ungroup()
  
  
  # •	If receiving ACEi only (I  J) OR receiving both BB and ACEi with t_BB > t_ACEi (M  N)
  #     	efs = efs, t_efs = t_efs
  #     	censored = 0, t_cen = t_ACEi
  
  df_ACE <- df_ACE |>
    rowwise() |>
    mutate(
      outcome   = if_else(((bb == 0 & acei == 1) | (t_bb >= t_acei)) & t_acei <= t_fl, event, outcome),
      t_outcome = if_else(((bb == 0 & acei == 1) | (t_bb >= t_acei)) & t_acei <= t_fl, t_event, t_outcome),
      cens      = if_else(((bb == 0 & acei == 1) | (t_bb >= t_acei)) & t_acei <= t_fl, 0, cens),
      t_cens    = if_else(((bb == 0 & acei == 1) | (t_bb >= t_acei)) & t_acei <= t_fl, t_acei, t_cens)) |>
    ungroup()
  
  df_clone <- df_control |>
    bind_rows(df_BB) |>
    bind_rows(df_ACE)
  
  return(df_clone)
}