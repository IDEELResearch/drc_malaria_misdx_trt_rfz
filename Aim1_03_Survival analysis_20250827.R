# Description -------------------------------------------------------------
# Ruthly François-Zafka
# Updated on August 27th, 2025
# Falciparum malaria misdiagnosis and inappropriate treatment in the DRC
  # Cumulative incidence of first new/incident falciparum infection (observed data)
  # Cumulative incidence of first new/incident false-positive RDT (observed data)
  # Cumulative incidence of first new/incident false-negative RDT (observed data)










# Libraries ----------------------------------------------------------------
library(tidyverse)

library(MetBrewer)
library(ggpubr)

library(survival)
library(survminer)











# Current date ------------------------------------------------------------
current_date <- format(Sys.Date(), "%Y%m%d")










# Datasets ----------------------------------------------------------------
pf_pcr_survival_data_3 <- read_rds("../Output/Data/pf_pcr_survival_data_3_2025-08-27.rds")

rdt_falsepos_survival_data_falsepos_3 <- read_rds("../Output/Data/rdt_falsepos_survival_data_falsepos_3_2025-08-27.rds")

rdt_falseneg_survival_data_falseneg_3 <- read_rds("../Output/Data/rdt_falseneg_survival_data_falseneg_3_2025-08-27.rds")










# Color palettes  -------------------------------------------------------
palette_archambault <- met.brewer("Archambault")
palette_java <- met.brewer("Java")
palette_isfahan2 <- met.brewer("Isfahan2")
palette_kandinsky <- met.brewer("Kandinsky")










# Pf PCR ---------------------------------------------------------
##### IPCW #####
# Create the numerator for the stabilized IPCW.
pf_pcr_ipcw_num <- glm(uncensor ~ 1,
                       family = "binomial",
                       data = pf_pcr_survival_data_3)
summary(pf_pcr_ipcw_num)
pf_pcr_survival_data_3$pf_pcr_ipcw_num_prob <- predict(pf_pcr_ipcw_num, type = "response")



# Create the denominator for the stabilized IPCW.
pf_pcr_ipcw_deno <- glm(uncensor ~ sex_ls_verified_3_factor + agegroup_base_2 + ses_3levels_factor + health_area_2 + factor(interval_starts),
                        family = "binomial",
                        data = pf_pcr_survival_data_3)
summary(pf_pcr_ipcw_deno)
pf_pcr_survival_data_3$pf_pcr_ipcw_deno_prob <- predict(pf_pcr_ipcw_deno, type = "response")



# Create the stabilized weights.
pf_pcr_survival_data_3 <- pf_pcr_survival_data_3 %>% 
  group_by(participant_id_all_verified_2) %>% 
  mutate(
    pf_pcr_ipcw_deno_prob_cumulative = cumprod(pf_pcr_ipcw_deno_prob),
    pf_pcr_ipcw_weights_stab_0 = pf_pcr_ipcw_num_prob/pf_pcr_ipcw_deno_prob_cumulative,
    pf_pcr_ipcw_weights_stab = lag(pf_pcr_ipcw_weights_stab_0, default = 1)
  ) %>% 
  ungroup()



# Check the weights.
summary(pf_pcr_survival_data_3$pf_pcr_ipcw_weights_stab)
quantile(pf_pcr_survival_data_3$pf_pcr_ipcw_weights_stab, probs = c(0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1))
pf_pcr_survival_data_3 <- pf_pcr_survival_data_3 %>% 
  select(participant_id_all_verified_2, date_visit_8, followup_all_2, ltfu_study_factor, uncensor,
         pf_pcr_interval, pf_pcr_original_valid, starts_with("pf_pcr_ipcw"), 
         sex_ls_verified_3_factor, agegroup_base_2, ses_3levels_factor, health_area_2,
         everything())
pf_pcr_survival_data_3 %>% 
  ggplot(aes(x = pf_pcr_ipcw_weights_stab)) +
  geom_histogram()







##### Overall #####
#####* No IPCW #####
pf_pcr_overall_km <- survfit(Surv(interval_starts, 
                                  interval_stops,
                                  pf_pcr_interval) ~ 1,
                             data = pf_pcr_survival_data_3
)
pf_pcr_overall_km_summary <- summary(pf_pcr_overall_km, times = seq(0, max(pf_pcr_overall_km$time), by = 6))

# Table (risk every 6 months)
pf_pcr_overall_km_summary_citable <- data.frame(
  time = pf_pcr_overall_km_summary$time,
  n_risk = pf_pcr_overall_km_summary$n.risk,
  n_event = pf_pcr_overall_km_summary$n.event,
  survival_prob = round(pf_pcr_overall_km_summary$surv, 3),
  cum_incidence = round(1 - pf_pcr_overall_km_summary$surv, 3)
)

# KM curves
ggsurvplot(pf_pcr_overall_km, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE,
           # title = "Kaplan-Meier Curve"
)
pf_pcr_overall_cuminc_plot_xlabel <- ggsurvplot(
  pf_pcr_overall_km,
  data = pf_pcr_survival_data_3,
  fun = "event",  # This automatically plots cumulative incidence (1 - S(t))
  conf.int = TRUE, 
  # title = "Cumulative incidence",
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR"), 
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
pf_pcr_overall_cuminc_plot_xlabel$plot <- pf_pcr_overall_cuminc_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_overall_cuminc_plot_xlabel

## Modified plot to generate combined plots 
pf_pcr_overall_cuminc_plot_noxlabel <- pf_pcr_overall_cuminc_plot_xlabel
pf_pcr_overall_cuminc_plot_noxlabel$plot <- pf_pcr_overall_cuminc_plot_noxlabel$plot +
  theme(axis.title.x = element_blank())
pf_pcr_overall_cuminc_plot_noxlabel



#####* IPCW #####
pf_pcr_overall_km_ipcw <- survfit(Surv(interval_starts, 
                                       interval_stops,
                                       pf_pcr_interval) ~ 1,
                                  weights = pf_pcr_ipcw_weights_stab,
                                  data = pf_pcr_survival_data_3
)
pf_pcr_overall_km_ipcw_summary <- summary(pf_pcr_overall_km_ipcw, times = seq(0, max(pf_pcr_overall_km_ipcw$time), by = 6))

# Table (risk every 6 months)
pf_pcr_overall_km_ipcw_summary_citable <- data.frame(
  time = pf_pcr_overall_km_ipcw_summary$time,
  n_risk_pf_pcr_ipcw = round(pf_pcr_overall_km_ipcw_summary$n.risk, 0),
  n_event_pf_pcr_ipcw = round(pf_pcr_overall_km_ipcw_summary$n.event, 0),
  survival_prob_pf_pcr_ipcw = round(pf_pcr_overall_km_ipcw_summary$surv, 3),
  survival_lower_pf_pcr_ipcw = round(pf_pcr_overall_km_ipcw_summary$lower, 3),
  survival_upper_pf_pcr_ipcw = round(pf_pcr_overall_km_ipcw_summary$upper, 3),
  cum_incidence_pf_pcr_ipcw = round(1 - pf_pcr_overall_km_ipcw_summary$surv, 3),
  cum_risk_lower_pf_pcr_ipcw = round(1 - pf_pcr_overall_km_ipcw_summary$upper, 3),
  cum_risk_upper_pf_pcr_ipcw = round(1 - pf_pcr_overall_km_ipcw_summary$lower, 3)
)

ggsurvplot(pf_pcr_overall_km_ipcw, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE,
           # title = "Kaplan-Meier Curve"
)
pf_pcr_overall_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  pf_pcr_overall_km,
  data = pf_pcr_survival_data_3,
  fun = "event",  # This automatically plots cumulative incidence (1 - S(t))
  conf.int = TRUE, 
  title = expression("A) " * italic("P. falciparum") * " by qPCR"),,
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR (IPCW)"), 
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
pf_pcr_overall_cuminc_ipcw_plot_xlabel$plot <- pf_pcr_overall_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_overall_cuminc_ipcw_plot_xlabel

pf_pcr_overall_cuminc_ipcw_plot_noxlabel <- pf_pcr_overall_cuminc_ipcw_plot_xlabel
pf_pcr_overall_cuminc_ipcw_plot_noxlabel$plot <- pf_pcr_overall_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 20, face = "bold"),
    plot.title = element_text(size = 25)
  )
pf_pcr_overall_cuminc_ipcw_plot_noxlabel

pf_pcr_overall_cuminc_plot_all <- ggarrange(pf_pcr_overall_cuminc_plot_xlabel$plot,
                                            pf_pcr_overall_cuminc_ipcw_plot_xlabel$plot)

pf_pcr_overall_cuminc_plot_all
  # They both look similar.
ggsave(filename = paste0("../Output/new_aim1/Figures/pf_pcr_overall_cuminc_plot_all_",current_date,".png"), 
       plot = pf_pcr_overall_cuminc_plot_all, 
       width = 15, height = 10, dpi = 300) 





##### Health area #####
pf_pcr_healtharea_km_ipcw <- survfit(Surv(interval_starts, 
                                          interval_stops,
                                          pf_pcr_interval) ~ health_area_2,
                                     weights = pf_pcr_ipcw_weights_stab,
                                     data = pf_pcr_survival_data_3
)
summary(pf_pcr_healtharea_km_ipcw, times = c(0, 12, 36, 80))
summary(pf_pcr_healtharea_km_ipcw, times = c(0, 12, 36, 77))

ggsurvplot(pf_pcr_healtharea_km_ipcw, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE
)

pf_pcr_healtharea_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  pf_pcr_healtharea_km_ipcw,
  data = pf_pcr_survival_data_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR (IPCW)"), 
  legend.title = "Health Area",
  legend.labs = c("Rural", "Peri-urban", "Urban"),
  palette = palette_isfahan2
)

pf_pcr_healtharea_cuminc_ipcw_plot_xlabel$plot <- pf_pcr_healtharea_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_healtharea_cuminc_ipcw_plot_xlabel

pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel <- pf_pcr_healtharea_cuminc_ipcw_plot_xlabel
pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel$plot <- pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.text = element_text(size = 20),
    legend.title = element_blank(),
    plot.title = element_text(size = 15)
  )
pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel





##### Study arm #####
pf_pcr_surveillance_km_ipcw <- survfit(Surv(interval_starts, 
                                            interval_stops,
                                            pf_pcr_interval) ~ study_arm,
                                       weights = pf_pcr_ipcw_weights_stab,
                                       data = pf_pcr_survival_data_3
)

ggsurvplot(pf_pcr_surveillance_km_ipcw, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE
)
pf_pcr_surveillance_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  pf_pcr_surveillance_km_ipcw,
  data = pf_pcr_survival_data_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR (IPCW)"), 
  legend.title = "Surveillance arm",
  legend.labs = c("Household visits", "Clinic visits"),
  palette = palette_archambault
)

pf_pcr_surveillance_cuminc_ipcw_plot_xlabel$plot <- pf_pcr_surveillance_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_surveillance_cuminc_ipcw_plot_xlabel

pf_pcr_surveillance_cuminc_ipcw_plot_noxlabel <- pf_pcr_surveillance_cuminc_ipcw_plot_xlabel
pf_pcr_surveillance_cuminc_ipcw_plot_noxlabel$plot <- pf_pcr_surveillance_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.text = element_text(size = 20),
    legend.title = element_blank(),
    plot.title = element_text(size = 15)
  )
pf_pcr_surveillance_cuminc_ipcw_plot_noxlabel





##### Sex #####
pf_pcr_sex_km_ipcw <- survfit(Surv(interval_starts, 
                                   interval_stops,
                                   pf_pcr_interval) ~ sex_ls_verified_3_factor,
                              weights = pf_pcr_ipcw_weights_stab,
                              data = pf_pcr_survival_data_3
)

ggsurvplot(pf_pcr_sex_km_ipcw, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE
)
pf_pcr_sex_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  pf_pcr_sex_km_ipcw,
  data = pf_pcr_survival_data_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR (IPCW)"), 
  legend.title = "Sex",
  legend.labs = c("Male", "Female"),
  palette = palette_archambault
)

pf_pcr_sex_cuminc_ipcw_plot_xlabel$plot <- pf_pcr_sex_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_sex_cuminc_ipcw_plot_xlabel

pf_pcr_sex_cuminc_ipcw_plot_noxlabel <- pf_pcr_sex_cuminc_ipcw_plot_xlabel
pf_pcr_sex_cuminc_ipcw_plot_noxlabel$plot <- pf_pcr_sex_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
  )
pf_pcr_sex_cuminc_ipcw_plot_noxlabel




##### Age group #####
pf_pcr_agegroup_km_ipcw <- survfit(Surv(interval_starts, 
                                        interval_stops,
                                        pf_pcr_interval) ~ agegroup_2,
                                   weights = pf_pcr_ipcw_weights_stab,
                                   data = pf_pcr_survival_data_3
)

ggsurvplot(pf_pcr_agegroup_km_ipcw, 
           data = pf_pcr_survival_data_3, 
           conf.int = TRUE
)

pf_pcr_agegroup_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  pf_pcr_agegroup_km_ipcw,
  data = pf_pcr_survival_data_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = expression("Cumulative incidence of " * italic("P. falciparum") * " by qPCR (IPCW)"), 
  legend.title = "Age group (years)",
  legend.labs = c("Under 5", "5-15", "16+"),
  palette = palette_java
)

pf_pcr_agegroup_cuminc_ipcw_plot_xlabel$plot <- pf_pcr_agegroup_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
pf_pcr_agegroup_cuminc_ipcw_plot_xlabel

pf_pcr_agegroup_cuminc_ipcw_plot_noxlabel <- pf_pcr_agegroup_cuminc_ipcw_plot_xlabel
pf_pcr_agegroup_cuminc_ipcw_plot_noxlabel$plot <- pf_pcr_agegroup_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.text = element_text(size = 20),
    legend.title = element_blank(),
    plot.title = element_text(size = 15)
  )
pf_pcr_agegroup_cuminc_ipcw_plot_noxlabel





##### Overall/area/sex/age #####
pf_pcr_overallareasexage_cuminc_ipcw_plot <- ggarrange(pf_pcr_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                       pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                       pf_pcr_sex_cuminc_ipcw_plot_xlabel$plot,
                                                       pf_pcr_agegroup_cuminc_ipcw_plot_xlabel$plot,
                                                       nrow = 2,
                                                       ncol = 2)

pf_pcr_overallareasexage_cuminc_ipcw_plot
ggsave(filename = paste0("../Output/new_aim1/Figures/pf_pcr_overallareasexage_cuminc_ipcw_plot_",current_date,".png"), 
       plot = pf_pcr_overallareasexage_cuminc_ipcw_plot, 
       width = 15, height = 10, dpi = 300) # to avoid overlapping labels










# False-positive RDT ---------------------------------------------------------
##### IPCW #####
# Create the numerator for the stabilized IPCW.
rdt_fptn_ipcw_num <- glm(uncensor ~ 1,
                         family = "binomial",
                         data = rdt_falsepos_survival_data_falsepos_3)
summary(rdt_fptn_ipcw_num)
rdt_falsepos_survival_data_falsepos_3$rdt_fptn_ipcw_num_prob <- predict(rdt_fptn_ipcw_num, type = "response")


# Create the denominator for the stabilized IPCW.
rdt_fptn_ipcw_deno <- glm(uncensor ~ sex_ls_verified_3_factor + agegroup_base_2 + ses_3levels_factor + health_area_2 + factor(interval_starts),
                          family = "binomial",
                          data = rdt_falsepos_survival_data_falsepos_3)
summary(rdt_fptn_ipcw_deno)
rdt_falsepos_survival_data_falsepos_3$rdt_fptn_ipcw_deno_prob <- predict(rdt_fptn_ipcw_deno, type = "response")



# Create the stabilized weights.
rdt_falsepos_survival_data_falsepos_3 <- rdt_falsepos_survival_data_falsepos_3 %>% 
  group_by(participant_id_all_verified_2) %>% 
  mutate(
    rdt_fptn_ipcw_deno_prob_cumulative = cumprod(rdt_fptn_ipcw_deno_prob),
    rdt_fptn_ipcw_weights_stab_0 = rdt_fptn_ipcw_num_prob/rdt_fptn_ipcw_deno_prob_cumulative,
    rdt_fptn_ipcw_weights_stab = lag(rdt_fptn_ipcw_weights_stab_0, default = 1)
  ) %>% 
  ungroup()


# Check the weights.
summary(rdt_falsepos_survival_data_falsepos_3$rdt_fptn_ipcw_weights_stab)
quantile(rdt_falsepos_survival_data_falsepos_3$rdt_fptn_ipcw_weights_stab, probs = c(0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1))
rdt_falsepos_survival_data_falsepos_3 <- rdt_falsepos_survival_data_falsepos_3 %>% 
  select(participant_id_all_verified_2, date_visit_8, followup_all_2, ltfu_study_factor, uncensor,
         rdt_fptn_interval, pf_rdt_fptn_original_valid, starts_with("rdt_fptn_ipcw"), 
         sex_ls_verified_3_factor, agegroup_base_2, ses_3levels_factor, health_area_2,
         everything())
rdt_falsepos_survival_data_falsepos_3 %>% 
  ggplot(aes(x = rdt_fptn_ipcw_weights_stab)) +
  geom_histogram()





##### Overall #####
#####* Crude #####
rdt_fptn_overall_km <- survfit(Surv(interval_starts, 
                                    interval_stops,
                                    rdt_fptn_interval) ~ 1,
                               data = rdt_falsepos_survival_data_falsepos_3
)
rdt_fptn_overall_km_summary <- summary(rdt_fptn_overall_km)
rdt_fptn_overall_km_summary_citable <- data.frame(
  time = rdt_fptn_overall_km_summary$time,
  n_risk = rdt_fptn_overall_km_summary$n.risk,
  n_event = rdt_fptn_overall_km_summary$n.event,
  survival_prob = rdt_fptn_overall_km_summary$surv,
  cum_incidence = 1 - rdt_fptn_overall_km_summary$surv
)
summary(rdt_fptn_overall_km, times = c(0, 12, 36, 72, 75.5))
ggsurvplot(rdt_fptn_overall_km, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)
rdt_fptn_overall_cuminc_plot_xlabel <- ggsurvplot(
  rdt_fptn_overall_km,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",  
  conf.int = TRUE, 
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative)", 
  title = "False-positive RDT",
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
rdt_fptn_overall_cuminc_plot_xlabel$plot <- rdt_fptn_overall_cuminc_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_overall_cuminc_plot_xlabel



#####* IPCW #####
rdt_fptn_overall_km_ipcw <- survfit(Surv(interval_starts, 
                                         interval_stops,
                                         rdt_fptn_interval) ~ 1,
                                    weights = rdt_fptn_ipcw_weights_stab,
                                    data = rdt_falsepos_survival_data_falsepos_3
)

falsepos_overall_km_ipcw_summary <- summary(rdt_fptn_overall_km_ipcw, times = seq(0, max(rdt_fptn_overall_km_ipcw$time), by = 6))
falsepos_overall_km_ipcw_summary_citable <- data.frame(
  time = falsepos_overall_km_ipcw_summary$time,
  n_risk_falsepos_ipcw = round(falsepos_overall_km_ipcw_summary$n.risk, 0),
  n_event_falsepos_ipcw = round(falsepos_overall_km_ipcw_summary$n.event, 0),
  survival_prob_falsepos_ipcw = round(falsepos_overall_km_ipcw_summary$surv, 3),
  survival_lower_falsepos_ipcw = round(falsepos_overall_km_ipcw_summary$lower, 3),
  survival_upper_falsepos_ipcw = round(falsepos_overall_km_ipcw_summary$upper, 3),
  cum_incidence_falsepos_ipcw = round(1 - falsepos_overall_km_ipcw_summary$surv, 3),
  cum_risk_lower_falsepos_ipcw = round(1 - falsepos_overall_km_ipcw_summary$upper, 3),
  cum_risk_upper_falsepos_ipcw = round(1 - falsepos_overall_km_ipcw_summary$lower, 3)
)


summary(rdt_fptn_overall_km_ipcw, times = c(0, 12, 36, 75.5, 84))
ggsurvplot(rdt_fptn_overall_km_ipcw, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)

rdt_fptn_overall_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fptn_overall_km_ipcw,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",  
  conf.int = TRUE, 
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative) (IPCW)", 
  title = "B) False-positive RDT",
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
rdt_fptn_overall_cuminc_ipcw_plot_xlabel$plot <- rdt_fptn_overall_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_overall_cuminc_ipcw_plot_xlabel

rdt_fptn_overall_cuminc_ipcw_plot_noxlabel <- rdt_fptn_overall_cuminc_ipcw_plot_xlabel
rdt_fptn_overall_cuminc_ipcw_plot_noxlabel$plot <- rdt_fptn_overall_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
    plot.title = element_text(size = 25)
  )
rdt_fptn_overall_cuminc_ipcw_plot_noxlabel





##### Surveillance #####
rdt_fptn_surveillance_km_ipcw <- survfit(Surv(interval_starts, 
                                              interval_stops,
                                              rdt_fptn_interval) ~ study_arm,
                                         weights = rdt_fptn_ipcw_weights_stab,
                                         data = rdt_falsepos_survival_data_falsepos_3
)

ggsurvplot(rdt_fptn_surveillance_km_ipcw, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)

rdt_fptn_surveillance_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fptn_surveillance_km_ipcw,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative) (IPCW)", 
  legend.title = "Surveillance arm",
  legend.labs = c("Household visits", "Clinic visits"),
  palette = palette_archambault
)

rdt_fptn_surveillance_cuminc_ipcw_plot_xlabel$plot <- rdt_fptn_surveillance_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_surveillance_cuminc_ipcw_plot_xlabel

rdt_fptn_surveillance_cuminc_ipcw_plot_noxlabel <- rdt_fptn_surveillance_cuminc_ipcw_plot_xlabel
rdt_fptn_surveillance_cuminc_ipcw_plot_noxlabel$plot <- rdt_fptn_surveillance_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none"
  )
rdt_fptn_surveillance_cuminc_ipcw_plot_noxlabel





##### Health area #####
rdt_fptn_healtharea_km_ipcw <- survfit(Surv(interval_starts, 
                                            interval_stops,
                                            rdt_fptn_interval) ~ health_area_2,
                                       weights = rdt_fptn_ipcw_weights_stab,
                                       data = rdt_falsepos_survival_data_falsepos_3
)

ggsurvplot(rdt_fptn_healtharea_km_ipcw, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)

rdt_fptn_healtharea_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fptn_healtharea_km_ipcw,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative) (IPCW)", 
  legend.title = "Health Area",
  legend.labs = c("Rural", "Peri-urban", "Urban"),
  palette = palette_isfahan2
)

rdt_fptn_healtharea_cuminc_ipcw_plot_xlabel$plot <- rdt_fptn_healtharea_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_healtharea_cuminc_ipcw_plot_xlabel

rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel <- rdt_fptn_healtharea_cuminc_ipcw_plot_xlabel
rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel$plot <- rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
  )
rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel





##### Sex #####
rdt_fptn_sex_km_ipcw <- survfit(Surv(interval_starts, 
                                     interval_stops,
                                     rdt_fptn_interval) ~ sex_ls_verified_3_factor,
                                weights = rdt_fptn_ipcw_weights_stab,
                                data = rdt_falsepos_survival_data_falsepos_3
)

ggsurvplot(rdt_fptn_sex_km_ipcw, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)

rdt_fptn_sex_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fptn_sex_km_ipcw,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative) (IPCW)", 
  legend.title = "Sex",
  legend.labs = c("Male", "Female"),
  palette = palette_archambault
)

rdt_fptn_sex_cuminc_ipcw_plot_xlabel$plot <- rdt_fptn_sex_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_sex_cuminc_ipcw_plot_xlabel

rdt_fptn_sex_cuminc_ipcw_plot_noxlabel <- rdt_fptn_sex_cuminc_ipcw_plot_xlabel
rdt_fptn_sex_cuminc_ipcw_plot_noxlabel$plot <- rdt_fptn_sex_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none"
  )
rdt_fptn_sex_cuminc_ipcw_plot_noxlabel





##### Age group #####
rdt_fptn_agegroup_km_ipcw <- survfit(Surv(interval_starts, 
                                          interval_stops,
                                          rdt_fptn_interval) ~ agegroup_2,
                                     weights = rdt_fptn_ipcw_weights_stab,
                                     data = rdt_falsepos_survival_data_falsepos_3
)

ggsurvplot(rdt_fptn_agegroup_km_ipcw, 
           data = rdt_falsepos_survival_data_falsepos_3, 
           conf.int = TRUE
)

rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fptn_agegroup_km_ipcw,
  data = rdt_falsepos_survival_data_falsepos_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-positive RDT (vs. true-negative) (IPCW)", 
  legend.title = "Age group (years)",
  legend.labs = c("Under 5", "5-15", "16+"),
  palette = palette_java
)

rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel$plot <- rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel

rdt_fptn_agegroup_cuminc_ipcw_plot_noxlabel <- rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel
rdt_fptn_agegroup_cuminc_ipcw_plot_noxlabel$plot <- rdt_fptn_agegroup_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
  )
rdt_fptn_agegroup_cuminc_ipcw_plot_noxlabel





##### Overall/area/sex/age #####
rdt_fptn_overallareasexage_cuminc_ipcw_plot <- ggarrange(rdt_fptn_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                         rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                         rdt_fptn_sex_cuminc_ipcw_plot_xlabel$plot,
                                                         rdt_fptn_agegroup_cuminc_ipcw_plot_xlabel$plot,
                                                         nrow = 2,
                                                         ncol = 2)

rdt_fptn_overallareasexage_cuminc_ipcw_plot
ggsave(filename = paste0("../Output/new_aim1/Figures/rdt_fptn_overallareasexage_cuminc_ipcw_plot_",current_date,".png"), 
       plot = rdt_fptn_overallareasexage_cuminc_ipcw_plot, 
       width = 15, height = 10, dpi = 300) 










# False-negative RDT ---------------------------------------------------------
##### IPCW #####
# Create the numerator for the stabilized IPCW.
rdt_fntp_ipcw_num <- glm(uncensor ~ 1,
                         family = "binomial",
                         data = rdt_falseneg_survival_data_falseneg_3)
summary(rdt_fntp_ipcw_num)
rdt_falseneg_survival_data_falseneg_3$rdt_fntp_ipcw_num_prob <- predict(rdt_fntp_ipcw_num, type = "response")


# Create the denominator for the stabilized IPCW.
rdt_fntp_ipcw_deno <- glm(uncensor ~ sex_ls_verified_3_factor + agegroup_base_2 + ses_3levels_factor + health_area_2 + factor(interval_starts),
                          family = "binomial",
                          data = rdt_falseneg_survival_data_falseneg_3)
summary(rdt_fntp_ipcw_deno)
rdt_falseneg_survival_data_falseneg_3$rdt_fntp_ipcw_deno_prob <- predict(rdt_fntp_ipcw_deno, type = "response")



# Create the stabilized weights.
rdt_falseneg_survival_data_falseneg_3 <- rdt_falseneg_survival_data_falseneg_3 %>% 
  group_by(participant_id_all_verified_2) %>% 
  mutate(
    rdt_fntp_ipcw_deno_prob_cumulative = cumprod(rdt_fntp_ipcw_deno_prob),
    rdt_fntp_ipcw_weights_stab_0 = rdt_fntp_ipcw_num_prob/rdt_fntp_ipcw_deno_prob_cumulative,
    rdt_fntp_ipcw_weights_stab = lag(rdt_fntp_ipcw_weights_stab_0, default = 1)
  ) %>% 
  ungroup()


# Check the weights.
summary(rdt_falseneg_survival_data_falseneg_3$rdt_fntp_ipcw_weights_stab)
quantile(rdt_falseneg_survival_data_falseneg_3$rdt_fntp_ipcw_weights_stab, probs = c(0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1))
rdt_falseneg_survival_data_falseneg_3 <- rdt_falseneg_survival_data_falseneg_3 %>% 
  select(participant_id_all_verified_2, date_visit_8, followup_all_2, ltfu_study_factor, uncensor,
         rdt_fntp_interval, pf_rdt_fntp_original_valid, starts_with("rdt_fntp_ipcw"), 
         sex_ls_verified_3_factor, agegroup_base_2, ses_3levels_factor, health_area_2,
         everything())
rdt_falseneg_survival_data_falseneg_3 %>% 
  ggplot(aes(x = rdt_fntp_ipcw_weights_stab)) +
  geom_histogram()





##### Overall #####
#####* Crude #####
rdt_fntp_overall_km <- survfit(Surv(interval_starts, 
                                    interval_stops,
                                    rdt_fntp_interval) ~ 1,
                               data = rdt_falseneg_survival_data_falseneg_3
)
rdt_fntp_overall_km_summary <- summary(rdt_fntp_overall_km)
rdt_fntp_overall_km_summary_citable <- data.frame(
  time = rdt_fntp_overall_km_summary$time,
  n_risk = rdt_fntp_overall_km_summary$n.risk,
  n_event = rdt_fntp_overall_km_summary$n.event,
  survival_prob = rdt_fntp_overall_km_summary$surv,
  cum_incidence = 1 - rdt_fntp_overall_km_summary$surv
)
summary(rdt_fntp_overall_km, times = c(0, 12, 36, 75.5))
ggsurvplot(rdt_fntp_overall_km, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)
rdt_fntp_overall_cuminc_plot_xlabel <- ggsurvplot(
  rdt_fntp_overall_km,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",  
  conf.int = TRUE, 
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive)", 
  title = "False-negative RDT",
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
rdt_fntp_overall_cuminc_plot_xlabel$plot <- rdt_fntp_overall_cuminc_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_overall_cuminc_plot_xlabel



#####* IPCW #####
rdt_fntp_overall_km_ipcw <- survfit(Surv(interval_starts, 
                                         interval_stops,
                                         rdt_fntp_interval) ~ 1,
                                    weights = rdt_fntp_ipcw_weights_stab,
                                    data = rdt_falseneg_survival_data_falseneg_3
)
falseneg_overall_km_ipcw_summary <- summary(rdt_fntp_overall_km_ipcw, times = seq(0, max(rdt_fntp_overall_km_ipcw$time), by = 6))
falseneg_overall_km_ipcw_summary_citable <- data.frame(
  time = falseneg_overall_km_ipcw_summary$time,
  n_risk_falseneg_ipcw = round(falseneg_overall_km_ipcw_summary$n.risk, 0),
  n_event_falseneg_ipcw = round(falseneg_overall_km_ipcw_summary$n.event, 0),
  survival_prob_falseneg_ipcw = round(falseneg_overall_km_ipcw_summary$surv, 3),
  survival_lower_falseneg_ipcw = round(falseneg_overall_km_ipcw_summary$lower, 3),
  survival_upper_falseneg_ipcw = round(falseneg_overall_km_ipcw_summary$upper, 3),
  cum_incidence_falseneg_ipcw = round(1 - falseneg_overall_km_ipcw_summary$surv, 3),
  cum_risk_lower_falseneg_ipcw = round(1 - falseneg_overall_km_ipcw_summary$upper, 3),
  cum_risk_upper_falseneg_ipcw = round(1 - falseneg_overall_km_ipcw_summary$lower, 3)
)


summary(rdt_fntp_overall_km_ipcw, times = c(0, 12, 36, 75.5, 84))
ggsurvplot(rdt_fntp_overall_km_ipcw, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)

rdt_fntp_overall_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fntp_overall_km_ipcw,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",  
  conf.int = TRUE, 
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive) (IPCW)", 
  title = "C) False-negative RDT",
  ggtheme = theme_classic(),
  legend.title = "Overall",
  legend.labs = ""
)
rdt_fntp_overall_cuminc_ipcw_plot_xlabel$plot <- rdt_fntp_overall_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_overall_cuminc_ipcw_plot_xlabel

rdt_fntp_overall_cuminc_ipcw_plot_noxlabel <- rdt_fntp_overall_cuminc_ipcw_plot_xlabel
rdt_fntp_overall_cuminc_ipcw_plot_noxlabel$plot <- rdt_fntp_overall_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
    plot.title = element_text(size = 25)
  )
rdt_fntp_overall_cuminc_ipcw_plot_noxlabel

ggarrange(rdt_fntp_overall_cuminc_plot_xlabel$plot,
          rdt_fntp_overall_cuminc_ipcw_plot_xlabel$plot)





##### Surveillance #####
rdt_fntp_surveillance_km_ipcw <- survfit(Surv(interval_starts, 
                                              interval_stops,
                                              rdt_fntp_interval) ~ study_arm,
                                         weights = rdt_fntp_ipcw_weights_stab,
                                         data = rdt_falseneg_survival_data_falseneg_3
)

ggsurvplot(rdt_fntp_surveillance_km_ipcw, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)

rdt_fntp_surveillance_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fntp_surveillance_km_ipcw,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive) (IPCW)", 
  legend.title = "Surveillance arm",
  legend.labs = c("Household visits", "Clinic visits"),
  palette = palette_archambault
)

rdt_fntp_surveillance_cuminc_ipcw_plot_xlabel$plot <- rdt_fntp_surveillance_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_surveillance_cuminc_ipcw_plot_xlabel

rdt_fntp_surveillance_cuminc_ipcw_plot_noxlabel <- rdt_fntp_surveillance_cuminc_ipcw_plot_xlabel
rdt_fntp_surveillance_cuminc_ipcw_plot_noxlabel$plot <- rdt_fntp_surveillance_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none"
  )
rdt_fntp_surveillance_cuminc_ipcw_plot_noxlabel





##### Health area #####
rdt_fntp_healtharea_km_ipcw <- survfit(Surv(interval_starts, 
                                            interval_stops,
                                            rdt_fntp_interval) ~ health_area_2,
                                       weights = rdt_fntp_ipcw_weights_stab,
                                       data = rdt_falseneg_survival_data_falseneg_3
)

ggsurvplot(rdt_fntp_healtharea_km_ipcw, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)

rdt_fntp_healtharea_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fntp_healtharea_km_ipcw,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive) (IPCW)", 
  legend.title = "Health Area",
  legend.labs = c("Rural", "Peri-urban", "Urban"),
  palette = palette_isfahan2
)

rdt_fntp_healtharea_cuminc_ipcw_plot_xlabel$plot <- rdt_fntp_healtharea_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_healtharea_cuminc_ipcw_plot_xlabel

rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel <- rdt_fntp_healtharea_cuminc_ipcw_plot_xlabel
rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel$plot <- rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
  )
rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel





##### Sex #####
rdt_fntp_sex_km_ipcw <- survfit(Surv(interval_starts, 
                                     interval_stops,
                                     rdt_fntp_interval) ~ sex_ls_verified_3_factor,
                                weights = rdt_fntp_ipcw_weights_stab,
                                data = rdt_falseneg_survival_data_falseneg_3
)

ggsurvplot(rdt_fntp_sex_km_ipcw, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)

rdt_fntp_sex_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fntp_sex_km_ipcw,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive) (IPCW)", 
  legend.title = "Sex",
  legend.labs = c("Male", "Female"),
  palette = palette_archambault
)

rdt_fntp_sex_cuminc_ipcw_plot_xlabel$plot <- rdt_fntp_sex_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_sex_cuminc_ipcw_plot_xlabel

rdt_fntp_sex_cuminc_ipcw_plot_noxlabel <- rdt_fntp_sex_cuminc_ipcw_plot_xlabel
rdt_fntp_sex_cuminc_ipcw_plot_noxlabel$plot <- rdt_fntp_sex_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none"
  )
rdt_fntp_sex_cuminc_ipcw_plot_noxlabel





##### Age group #####
rdt_fntp_agegroup_km_ipcw <- survfit(Surv(interval_starts, 
                                          interval_stops,
                                          rdt_fntp_interval) ~ agegroup_2,
                                     weights = rdt_fntp_ipcw_weights_stab,
                                     data = rdt_falseneg_survival_data_falseneg_3
)

ggsurvplot(rdt_fntp_agegroup_km_ipcw, 
           data = rdt_falseneg_survival_data_falseneg_3, 
           conf.int = TRUE
)

rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel <- ggsurvplot(
  rdt_fntp_agegroup_km_ipcw,
  data = rdt_falseneg_survival_data_falseneg_3,
  fun = "event",
  conf.int = TRUE, 
  ggtheme = theme_classic(),
  xlab = "Time since study start (months)",  
  ylab = "Cumulative incidence of false-negative RDT (vs. true-positive) (IPCW)", 
  legend.title = "Age group (years)",
  legend.labs = c("Under 5", "5-15", "16+"),
  palette = palette_java
)

rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel$plot <- rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel$plot +
  scale_x_continuous(limits = c(0, 96), breaks = seq(0, 96, by = 12)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) 
rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel

rdt_fntp_agegroup_cuminc_ipcw_plot_noxlabel <- rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel
rdt_fntp_agegroup_cuminc_ipcw_plot_noxlabel$plot <- rdt_fntp_agegroup_cuminc_ipcw_plot_noxlabel$plot +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",
  )
rdt_fntp_agegroup_cuminc_ipcw_plot_noxlabel





##### Overall/area/sex/age #####
rdt_fntp_overallareasexage_cuminc_ipcw_plot <- ggarrange(rdt_fntp_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                         rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                         rdt_fntp_sex_cuminc_ipcw_plot_xlabel$plot,
                                                         rdt_fntp_agegroup_cuminc_ipcw_plot_xlabel$plot,
                                                         nrow = 2,
                                                         ncol = 2)

rdt_fntp_overallareasexage_cuminc_ipcw_plot
ggsave(filename = paste0("../Output/new_aim1/Figures/rdt_fntp_overallareasexage_cuminc_ipcw_plot_",current_date,".png"), 
       plot = rdt_fntp_overallareasexage_cuminc_ipcw_plot, 
       width = 15, height = 10, dpi = 300) 










# Pf PCR, FP, FN RDT (Figure 2) ----------------------------
pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot <- ggarrange(pf_pcr_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                                  pf_pcr_surveillance_cuminc_ipcw_plot_noxlabel$plot,
                                                                  pf_pcr_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                                  pf_pcr_agegroup_cuminc_ipcw_plot_noxlabel$plot,
                                                                  
                                                                  rdt_fptn_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fptn_surveillance_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fptn_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fptn_agegroup_cuminc_ipcw_plot_noxlabel$plot,
                                                                  
                                                                  rdt_fntp_overall_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fntp_surveillance_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fntp_healtharea_cuminc_ipcw_plot_noxlabel$plot,
                                                                  rdt_fntp_agegroup_cuminc_ipcw_plot_noxlabel$plot,
                                                                  
                                                                  nrow = 3,
                                                                  ncol = 4)
pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot
pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot_2 <- annotate_figure(
  pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot,
  left = text_grob("Cumulative incidence", rot = 90, size = 25),
  bottom = text_grob("Time since study start (months)", size = 25)
) 
pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot_2
ggsave(filename = paste0("../Output/new_aim1/Figures/pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot_", current_date, ".png"), 
       plot = pfpcr_rdtfptnfntp_overallarmareaage_cuminc_ipcw_plot_2, 
       width = 20, height = 12, dpi = 300) # to avoid overlapping labels




