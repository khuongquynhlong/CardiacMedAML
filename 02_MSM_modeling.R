# This file contains SAMPLE CODE for analyzing the main results.
# Required dataset: daily data from the output of 01_cloning_censoring_data_creation.R
# Required functions: several functions from "MSM_model.R"
#     (1) MSMmodel: main function for MSM
#     (2) run_boot_extract: bootstrap function to estimate CIs
#     (3) utility functions (e.g., extract_msm, compare_msm) to extract point estimates and CIs
#===============================================================================
library(tidyverse)
library(survival)
library(survminer)
library(gmodels)
library(splines)
library(furrr)
library(future)
library(forestplot)

#----- Theme
#==============================================================================.
mytheme <- function(...) {
  theme_classic() +
    theme(
      plot.title = element_text(size = 14,color = "grey10",  face = "bold", hjust = 0.5),
      axis.line = element_line(linetype = "solid"),
      axis.text = element_text(color = "gray10", size = 14),
      axis.title = element_text(color = "gray10", size = 14),
      # plot.background = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks.length = unit(0.15, "cm"),
      axis.ticks = element_line(color = "black"),
      panel.background = element_rect(fill = "white", color = NA),
      legend.title = element_text(size = 14, face = "bold"),
      legend.direction = "horizontal",
      legend.position = "top",
      legend.background = element_rect(fill = NA, color = NA),
      legend.text = element_text(size = 14),
      legend.key.width = unit(2, "line"),
      strip.text = element_text(size = 14, face = "bold"),
      strip.background = element_rect(fill = NA, color = NA)
    )
}

#----- Call the functions needed for the analysis
#===============================================================================
source("MSMmodel.R")


#==============================================================================.
# All data frames daily data in previous steps
df_os   <- readRDS("clone_os_daily.RDS")
df_lvsd <- readRDS("clone_lvsd2_daily.RDS")
df_efs  <- readRDS("clone_efs_daily.RDS")
df_rfs  <- readRDS("clone_rfs_daily.RDS")



#----- Figure. Comparing effects of cardiac remodeling medications, 
# Marginal structural model of IPCW using cloned data 
#===============================================================================
#--- Fit MSMs
lvsd_res <- MSMmodel(data = df_lvsd)
efs_res  <- MSMmodel(data = df_efs)
rfs_res  <- MSMmodel(data = df_rfs)
os_res   <- MSMmodel(data = df_os)


#----- LVSD grade 2+ (CIF)
png("LVSD_CIF_MSM.png", units="in", width = 10, height = 6, res = 300)
lvsd_res$df_out |> ggplot(aes(x = day, y = cum_ind, color = arm)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(limits = c(0, 0.5), breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5)) +
  scale_x_continuous(breaks = seq(0, 1830, by = 365),
                     labels = function(x) round(x / 30.5)) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Time since initiating chemotherapy (month)",
       y = "LVSD cumulative incidence",
       color = NULL) +
  mytheme()
dev.off()



#----- EFS (survival curve)
png("efs_KM_MSM.png", units="in", width = 10, height = 6, res = 300)
efs_res$df_out |> ggplot(aes(x = day, y = p_surv, color = arm)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(limits = c(0.25, 1), breaks = c(0.25, 0.5, 0.75, 1)) +
  scale_x_continuous(breaks = seq(0, 1830, by = 365),
                     labels = function(x) round(x / 30.5)) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Time since initiating chemotherapy (month)",
       y = "Event-free survival",
       color = NULL) +
  mytheme()
dev.off()

#----- RFS (survival curve)
png("rfs_KM_MSM.png", units="in", width = 10, height = 6, res = 300)
rfs_res$df_out |> ggplot(aes(x = day, y = p_surv, color = arm)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(limits = c(0.25, 1), breaks = c(0.25, 0.5, 0.75, 1)) +
  scale_x_continuous(breaks = seq(0, 1830, by = 365),
                     labels = function(x) round(x / 30.5)) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Time since initiating chemotherapy (month)",
       y = "Relapse-free survival",
       color = NULL) +
  mytheme()
dev.off()


#----- OS (survival curve)
png("os_KM_MSM.png", units="in", width = 10, height = 6, res = 300)
os_res$df_out |> ggplot(aes(x = day, y = p_surv, color = arm)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(limits = c(0.25, 1), breaks = c(0.25, 0.5, 0.75, 1)) +
  scale_x_continuous(breaks = seq(0, 1830, by = 365),
                     labels = function(x) round(x / 30.5)) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Time since initiating chemotherapy (month)",
       y = "Overall survival",
       color = NULL) +
  mytheme()
dev.off()




#----- Table. Effects of cardiac remodeling medications (point estimates)
# Both for marginal surv/cif of each arm and their contrasts
#===============================================================================
#----- Point estimates
out_lvsd_res <- extract_msm(lvsd_res)
out_efs_res  <- extract_msm(efs_res)
out_rfs_res  <- extract_msm(rfs_res)
out_os_res   <- extract_msm(os_res)


#----- Extract point estimates for each arm (i.e., surv/cif/RMST)
tab6_LVSD_point1 <- out_lvsd_res[[1]] |> 
  mutate(p_surv  = round(p_surv, 1),
         cum_ind = round(cum_ind, 1),
         RMST    = round(RMST, 1),
         event   = "LVSD") 

tab6_efs_point1 <- out_efs_res[[1]] |> 
  mutate(p_surv  = round(p_surv, 1),
         cum_ind = round(cum_ind, 1),
         RMST    = round(RMST, 1),
         event   = "EFS")

tab6_rfs_point1 <- out_rfs_res[[1]] |> 
  mutate(p_surv  = round(p_surv, 1),
         cum_ind = round(cum_ind, 1),
         RMST    = round(RMST, 1),
         event   = "RFS")

tab6_os_point1 <- out_os_res[[1]] |> 
  mutate(p_surv  = round(p_surv, 1),
         cum_ind = round(cum_ind, 1),
         RMST    = round(RMST, 1),
         event   = "OS")

tab6_point1 <- rbind(tab6_LVSD_point1, tab6_efs_point1, tab6_rfs_point1, tab6_os_point1)


#----- Extract contrasts (i.e., RD, RR, RMST difference)
tab6_LVSD_point2 <- out_lvsd_res |> compare_msm() |> mutate(event = "LVSD")
tab6_efs_point2  <- out_efs_res  |> compare_msm() |> mutate(event = "EFS")
tab6_rfs_point2  <- out_rfs_res  |> compare_msm() |> mutate(event = "RFS")
tab6_os_point2   <- out_os_res   |> compare_msm() |> mutate(event = "OS")

tab6_point2 <- rbind(tab6_LVSD_point2, tab6_efs_point2, tab6_rfs_point2, tab6_os_point2)


#----- HR via pooled logistic regression
df_HR_pool <- data.frame(
  endpoint = c("LVSD", "EFS", "RFS", "OS"),
  HR_BB = c(lvsd_res$HR_BB, efs_res$HR_BB, rfs_res$HR_BB, os_res$HR_BB),
  HR_ACEi = c(lvsd_res$HR_ACEi, efs_res$HR_ACEi, rfs_res$HR_ACEi, os_res$HR_ACEi)
)



#----- Bootstrap CI: Parallel computing with 32 cores
plan(multisession, workers = 32)
opts <- furrr_options(seed = TRUE)

tab6a <- run_boot_extract(data = df_lvsd, B = 1000, model_ori = lvsd_res)
gc()

tab6b <- run_boot_extract(data = df_efs, B = 1000, model_ori = efs_res)
gc()

tab6c <- run_boot_extract(data = df_rfs, B = 1000, model_ori = rfs_res)
gc()

tab6d <- run_boot_extract(data = df_os, B = 1000, model_ori = os_res)
gc()

plan(sequential)


# Save results
save(tab6a, tab6b, tab6c, tab6d, file = "tab6_abcd.RData")



# CIs for estimates of each arm (i.e., surv/cif/RMST) 
tab6a_ci <- rbind(tab6a$tabsum1, tab6b$tabsum1, tab6c$tabsum1, tab6d$tabsum1)
tab6a_ci$event <- rep(c("LVSD", "EFS",  "RFS", "OS"), each = 15)

tab6a_ci <- tab6a_ci |>
  mutate(
    lb_cum_ind = round(lb_cum_ind, 1),
    ub_cum_ind = round(ub_cum_ind, 1),
    RD95 = paste0(lb_cum_ind, ", ", ub_cum_ind)
  )

# CIs for contrasts (i.e., RD, RR, RMST difference)
tab6b_ci <- rbind(tab6a$tabsum2, tab6b$tabsum2, tab6c$tabsum2, tab6d$tabsum2)
tab6b_ci$event <- rep(c("LVSD", "EFS",  "RFS", "OS"), each = 5)

# CIs for HR via pooled logistic regression
tab6b_HRBB <- rbind(tab6a$res_BB, tab6b$res_BB, tab6c$res_BB, tab6d$res_BB)
tab6b_HRBB$event <- rep(c("LVSD", "EFS",  "RFS", "OS"))

tab6b_HRACEi <- rbind(tab6a$res_ACEi, tab6b$res_ACEi, tab6c$res_ACEi, tab6d$res_ACEi)
tab6b_HRACEi$event <- rep(c("LVSD", "EFS",  "RFS", "OS"))





#----- Figure (Forest plots) Effects of cardiac remodeling medications in LVSD, 
# relapse-free survival, and overall survival, MSM of IPCW
#===============================================================================
# mainModel_results.csv is simply the tab6b_ci data above, 
# just re-formated to fit the forestplot style

res_df <- read.csv("mainModel_results.csv")

forest_main <- function(event, pEst, low, up, display, xlab, color = "black", data,
                        xlim, title = NULL, xlog = F, zero = 0) {
  indat <- data |> 
    filter(Event == event) |>
    mutate(pEst  = get(pEst),
           low   = get(low),
           up    = get(up),
           display = get(display)) |>
    select(month, pEst, low, up, display)
  
  
  tabletext <- cbind(c("", indat$month), 
                     c("", indat$display))
  
  
  forestplot(labeltext = tabletext,  
             graph.pos = 2, 
             clip   = c(min(xlim), max(xlim)),
             xticks = xlim, 
             mean   = cbind(c(NA, indat$pEst)), 
             lower  = cbind(c(NA, indat$low)), 
             upper  = cbind(c(NA, indat$up)) ,
             is.summary=c(T,
                          T,rep(FALSE,2),
                          T,rep(FALSE,2),
                          T,rep(FALSE,2),
                          T,rep(FALSE,2),
                          T,rep(FALSE,2)),
             xlog = xlog,
             txt_gp = fpTxtGp(label = list(gpar(cex = 1.5)),
                            summary = list(gpar(cex = 1.5, fontface = 1.5), 
                                           gpar(cex = 1.5, fontface = 1), 
                                           gpar(cex = 1.5, fontface = 1)), 
                            ticks = gpar(cex = 1.5),
                            xlab  = gpar(cex = 1.5), 
                            title = gpar(cex = 1.5)), 
             col = fpColors(box = color, lines = color, zero = "gray50"),
             lty.ci = 1,
             zero = zero, 
             cex = 1.5, 
             lineheight = "auto",
             line.margin = 0.1, 
             colgap = unit(3,"mm"),
             title = title,
             # legend = legend,
             legend_args = fpLegend(title = NULL, pos = "top"),
             boxsize = 0.3,
             lwd.ci = 3, 
             ci.vertices = TRUE, 
             ci.vertices.height = 0.1,
             xlab = xlab) 
}



#----- LVSD
# Incidence
png("Forest_LVSD_RD.png", units="in", width = 10, height = 8, res = 300)
forest_main(data = res_df, event = "LVSD", pEst = "RD", color = "#0b5c9f",
            low = "RD_lb", up = "RD_ub", display = "RD_display", 
            xlab = "Risk difference (%)", xlim = seq(-20, 20, by = 10),
            title = NULL)
dev.off() 


#----- EFS
# Incidence
png("Forest_EFS_RD.png", units="in", width = 10, height = 8, res = 300)
forest_main(data = res_df, event = "EFS", pEst = "RD", color = "#0b5c9f",
            low = "RD_lb", up = "RD_ub", display = "RD_display", 
            xlab = "Risk difference (%)", xlim = seq(-20, 20, by = 10),
            title = NULL)
dev.off() 


#----- RFS
# Incidence
png("Forest_RFS_RD.png", units="in", width = 10, height = 8, res = 300)
forest_main(data = res_df, event = "RFS", pEst = "RD", color = "#0b5c9f",
            low = "RD_lb", up = "RD_ub", display = "RD_display", 
            xlab = "Risk difference (%)", xlim = seq(-20, 20, by = 10),
            title = NULL)
dev.off() 

#----- OS
# Incidence
png("Forest_OS_RD.png", units="in", width = 10, height = 8, res = 300)
forest_main(data = res_df, event = "OS", pEst = "RD", color = "#0b5c9f",
            low = "RD_lb", up = "RD_ub", display = "RD_display", 
            xlab = "Risk difference (%)", xlim = seq(-20, 20, by = 10),
            title = NULL)
dev.off() 



 