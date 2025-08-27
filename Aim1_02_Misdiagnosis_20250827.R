# Description -------------------------------------------------------------
# Ruthly François-Zafka
# Updated on August 27th, 2025
# Falciparum malaria misdiagnosis and inappropriate treatment in the DRC
  # Falciparum malaria burden (observed data)
  # RDT performance (observed data)
  # Proportion of visits with the outcome of interest ("prevalence") (observed data)
  # Correlates of misdiagnosis (imputed data)
    # public health surveillance perspective
    # RDT diagnostic performance perspective










# Libraries ---------------------------------------------------------------
library(tidyverse)
library(dplyr)
library(gtsummary)
library(flextable)
library(table1)
library(tableone)
library(crosstable)
library(ggpubr)
library(purrr)
library(broom)
library(MetBrewer)
library(scales)

library(mice)

library(irr)

library(geepack)











# Current date ------------------------------------------------------------
current_date <- format(Sys.Date(), "%Y-%m-%d")










# Datasets ----------------------------------------------------------------
# Dataset with attended visits
drc <- read_rds("../Output/Data/drc_phase1and2_observeddata_2025-08-27.rds")





# Imputed datasets
drc_imp <- read_rds("../Output/Data/drc_phase1and2_imputeddata_2025-08-27.rds")

drc_imp_long <- complete(drc_imp, "long", include = TRUE)



drc_imp_long_nooriginal <- drc_imp_long %>%
  filter(.imp != 0)

drc_imp_long_nooriginal <- drc_imp_long_nooriginal %>% 
  select(.imp, participant_id_all_verified_2, date_visit_8, followup_vnp_all, visit_attended_2_factor,
         n_phase_2_factor, visit_count_3, n_visits_3, n_fuvisits_all_2, pf_pcr_original_valid_factor, 
         everything()
  ) %>% 
  arrange(.imp, participant_id_all_verified_2, date_visit_8)










# Color palettes  -------------------------------------------------------
palette_archambault <- met.brewer("Archambault")
palette_isfahan2 <- met.brewer("Isfahan2")













# Falciparum malaria burden ----------------------------------------------------------
# Number of positive samples over the study period, overall, by surveillance arm, by health area
crosstable(drc, pf_pcr_original_valid_factor)
crosstable(drc, study_arm, by = pf_pcr_original_valid_factor)
crosstable(drc, health_area_2, by = pf_pcr_original_valid_factor)

crosstable(drc, pf_rdt_binary_factor)
crosstable(drc, study_arm, by = pf_rdt_binary_factor)
crosstable(drc, health_area_2, by = pf_rdt_binary_factor)










# RDT performance -------------------------------------------------------
# With qPCR as gold standard, estimate percent agreement, sensitivity, specificity, positive predictive value, and negative predictive value.
##### Overall
crosstable(drc, pf_pcr_original_valid_factor)
crosstable(drc, pf_rdt_binary_factor)

crosstable(drc, pf_pcr_original_valid_factor, by=pf_rdt_binary_factor)
crosstable(drc, pf_rdt_binary_factor, by=pf_pcr_original_valid_factor)

kappa2(drc[, c("pf_pcr_original_valid_factor", "pf_rdt_binary_factor")])
  # Low-moderate agreement: 0.575



##### Health area
# Rural
drc_rural <- drc %>% 
  filter(health_area_2 == "Rural")

crosstable(drc_rural, pf_pcr_original_valid_factor)
crosstable(drc_rural, pf_rdt_binary_factor)

crosstable(drc_rural, pf_pcr_original_valid_factor, by=pf_rdt_binary_factor)
crosstable(drc_rural, pf_rdt_binary_factor, by=pf_pcr_original_valid_factor)

kappa2(drc_rural[, c("pf_pcr_original_valid_factor", "pf_rdt_binary_factor")])
  # Low agreement: 0.448


# Peri-urban
drc_periurban <- drc %>% 
  filter(health_area_2 == "Peri-urban")

crosstable(drc_periurban, pf_pcr_original_valid_factor)
crosstable(drc_periurban, pf_rdt_binary_factor)

crosstable(drc_periurban, pf_pcr_original_valid_factor, by=pf_rdt_binary_factor)
crosstable(drc_periurban, pf_rdt_binary_factor, by=pf_pcr_original_valid_factor)

kappa2(drc_periurban[, c("pf_pcr_original_valid_factor", "pf_rdt_binary_factor")])
  # Low agreement: 0.554


# Urban
drc_urban <- drc %>% 
  filter(health_area_2 == "Urban")

crosstable(drc_urban, pf_pcr_original_valid_factor)
crosstable(drc_urban, pf_rdt_binary_factor)

crosstable(drc_urban, pf_pcr_original_valid_factor, by=pf_rdt_binary_factor)
crosstable(drc_urban, pf_rdt_binary_factor, by=pf_pcr_original_valid_factor)

kappa2(drc_urban[, c("pf_pcr_original_valid_factor", "pf_rdt_binary_factor")])
  # Low agreement: 0.553










# "Prevalence" over time (Figure S2) -----------------------------------------------
# By follow-up period using the original dataset
table(drc$followup_vnp_all, useNA = 'ifany')
table(drc$followup_vnp_all, drc$pf_pcr_original_valid, useNA = 'ifany')

drc %>% 
  count(pf_pcr_original_valid)
drc %>% 
  count(pf_rdt_binary)
drc %>% 
  count(pf_rdt_falsepos_vs_others_original_valid)
drc %>% 
  count(pf_rdt_fptn_original_valid)
drc %>% 
  count(pf_rdt_fn_vs_others_original_valid)
drc %>% 
  count(pf_rdt_fntp_original_valid)

prevalence_by_fuvnp <- drc %>% 
  group_by(followup_vnp_all) %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2),
    n_samples = n(),
    
    # Pf PCR 
    n_samples_missing_pf_pcr = sum(is.na(pf_pcr_original_valid)),
    pct_samples_missing_pf_pcr = round(n_samples_missing_pf_pcr/n_samples, 4),
    
    n_samples_withdata_pf_pcr = n_samples - n_samples_missing_pf_pcr,
    pct_samples_withdata_pf_pcr = round(n_samples_withdata_pf_pcr/n_samples, 4),
    
    n_samples_positive_pf_pcr = sum(pf_pcr_original_valid, na.rm = TRUE),
    pct_samples_positive_pf_pcr = round(mean(pf_pcr_original_valid, na.rm = TRUE), 4), 
    
    
    # Pf RDT 
    n_samples_missing_pf_rdt = sum(is.na(pf_rdt_binary)),
    pct_samples_missing_pf_rdt = round(n_samples_missing_pf_rdt/n_samples, 4),
    
    n_samples_withdata_pf_rdt = n_samples - n_samples_missing_pf_rdt,
    pct_samples_withdata_pf_rdt = round(n_samples_withdata_pf_rdt/n_samples, 4),
    
    n_samples_positive_pf_rdt = sum(pf_rdt_binary, na.rm = TRUE),
    pct_samples_positive_pf_rdt = round(mean(pf_rdt_binary, na.rm = TRUE), 4),
    
    
    # False-positive RDT 
    n_samples_missing_rdt_falsepos = sum(is.na(pf_rdt_falsepos_vs_others_original_valid)),
    pct_samples_missing_rdt_falsepos = round(n_samples_missing_rdt_falsepos/n_samples, 4),
    
    n_samples_withdata_rdt_falsepos = n_samples - n_samples_missing_rdt_falsepos,
    pct_samples_withdata_rdt_falsepos = round(n_samples_withdata_rdt_falsepos/n_samples, 4),
    
    n_samples_rdt_falsepos = sum(pf_rdt_falsepos_vs_others_original_valid, na.rm = TRUE),
    pct_samples_rdt_falsepos = round(mean(pf_rdt_falsepos_vs_others_original_valid, na.rm = TRUE), 4),
    
    
    # False-positive RDT  (only Pf-negative)
    n_samples_missing_rdt_fptn = sum(is.na(pf_rdt_fptn_original_valid)),
    pct_samples_missing_rdt_fptn = round(n_samples_missing_rdt_fptn/n_samples, 4),
    
    n_samples_withdata_rdt_fptn = n_samples - n_samples_missing_rdt_fptn,
    pct_samples_withdata_rdt_fptn = round(n_samples_withdata_rdt_fptn/n_samples, 4),
    
    n_samples_rdt_fptn = sum(pf_rdt_fptn_original_valid, na.rm = TRUE),
    pct_samples_rdt_fptn = round(mean(pf_rdt_fptn_original_valid, na.rm = TRUE), 4),
    
    
    # False-negative RDT 
    n_samples_missing_rdt_falseneg = sum(is.na(pf_rdt_fn_vs_others_original_valid)),
    pct_samples_missing_rdt_falseneg = round(n_samples_missing_rdt_falseneg/n_samples, 4),
    
    n_samples_withdata_rdt_falseneg = n_samples - n_samples_missing_rdt_falseneg,
    pct_samples_withdata_rdt_falseneg = round(n_samples_withdata_rdt_falseneg/n_samples, 4),
    
    n_samples_rdt_falseneg = sum(pf_rdt_fn_vs_others_original_valid, na.rm = TRUE),
    pct_samples_rdt_falseneg = round(mean(pf_rdt_fn_vs_others_original_valid, na.rm = TRUE), 4),
    
    
    # False-negative RDT (only Pf-positive)
    n_samples_missing_rdt_fntp = sum(is.na(pf_rdt_fntp_original_valid)),
    pct_samples_missing_rdt_fntp = round(n_samples_missing_rdt_fntp/n_samples, 4),
    
    n_samples_withdata_rdt_fntp = n_samples - n_samples_missing_rdt_fntp,
    pct_samples_withdata_rdt_fntp = round(n_samples_withdata_rdt_fntp/n_samples, 4),
    
    n_samples_rdt_fntp = sum(pf_rdt_fntp_original_valid, na.rm = TRUE),
    pct_samples_rdt_fntp = round(mean(pf_rdt_fntp_original_valid, na.rm = TRUE), 4)
    
  ) %>% 
  ungroup() 


prevalence_by_fuvnp_2 <- prevalence_by_fuvnp %>% 
  filter(!is.na(followup_vnp_all)) %>% 
  select(followup_vnp_all, n_people, n_samples, 
         pct_samples_positive_pf_pcr, pct_samples_positive_pf_rdt, 
         pct_samples_rdt_falsepos, pct_samples_rdt_fptn,
         pct_samples_rdt_falseneg, pct_samples_rdt_fntp) %>% 
  rename(
    followup_vnp_all_0 = followup_vnp_all
  ) %>% 
  mutate(
    followup_vnp_all = case_when(
      followup_vnp_all_0 == "FU6" ~ "FU6*",
      followup_vnp_all_0 == "VNP6" ~ "VNP6*",
      .default = followup_vnp_all_0
    )
  )


prevalence_by_fuvnp_2_pffalseposfalseneg_long <- prevalence_by_fuvnp_2 %>% 
  pivot_longer(cols = c(pct_samples_positive_pf_pcr, pct_samples_positive_pf_rdt, 
                        pct_samples_rdt_falsepos,
                        pct_samples_rdt_falseneg
  ),
  names_to = "variable",
  values_to = "prevalence") %>% 
  mutate(
    variable = recode(variable,
                      "pct_samples_positive_pf_pcr" = "P. falciparum (qPCR)",
                      "pct_samples_positive_pf_rdt" = "P. falciparum (RDT)",
                      "pct_samples_rdt_falsepos" = "False-positive RDT (RDT+/qPCR-)",
                      "pct_samples_rdt_falseneg" = "False-negative RDT (RDT-/qPCR+)"
    ),
    variable = factor(variable, 
                      levels = c("P. falciparum (qPCR)", "P. falciparum (RDT)", 
                                 "False-positive RDT (RDT+/qPCR-)",
                                 "False-negative RDT (RDT-/qPCR+)")
    )
  )

plot_prev_pffalseposfalseneg_fu <- prevalence_by_fuvnp_2_pffalseposfalseneg_long %>% 
  filter(!grepl("VNP", followup_vnp_all)) %>% 
  ggplot(aes(x = followup_vnp_all, 
             y = prevalence, 
             fill = variable)) +
  geom_bar(stat = "identity",
           position = "dodge") +
  theme_classic() +
  labs(
    title = "A) Household visit period",
    # x = "Household visit period",
    y = "Prevalence",
    fill = "") +
  scale_y_continuous(limits = c(0, 0.8), breaks = seq(0, 0.8, by = 0.2)) +
  scale_fill_manual(values = palette_archambault) +
  theme(
    axis.text.x = element_text(size = 15, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 15),
    # axis.title.x = element_text(size = 20),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.title = element_blank(),
    legend.position = "none",
    plot.title = element_text(size = 20)
  )
plot_prev_pffalseposfalseneg_fu

plot_prev_pffalseposfalseneg_vnp <- prevalence_by_fuvnp_2_pffalseposfalseneg_long %>% 
  filter(!grepl("FU", followup_vnp_all)) %>% 
  ggplot(aes(x = followup_vnp_all, 
             y = prevalence, 
             fill = variable)) +
  geom_bar(stat = "identity",
           position = "dodge") +
  theme_classic() +
  labs(
    title = "B) Clinic visit period",
    # x = "Clinic visit period",
    y = "Prevalence",
    fill = ""
  ) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(
    values = palette_archambault,
    labels = c(
      expression(italic("P. falciparum") ~ "(qPCR)"),
      expression(italic("P. falciparum") ~ "(RDT)"),
      "False-positive RDT (RDT+/qPCR-)",
      "False-negative RDT (RDT-/qPCR+)"
    )
  ) +
  theme(
    axis.text.x = element_text(size = 15, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 15),
    # axis.title.x = element_text(size = 20),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.title = element_blank(),    
    legend.position = "bottom",
    legend.text = element_text(size = 15),
    plot.title = element_text(size = 20)
  )
plot_prev_pffalseposfalseneg_vnp


plot_prev_pffalseposfalseneg_fuvnp <- ggarrange(plot_prev_pffalseposfalseneg_fu,
                                                plot_prev_pffalseposfalseneg_vnp,
                                                
                                                nrow = 2,
                                                ncol = 1)
plot_prev_pffalseposfalseneg_fuvnp
plot_prev_pffalseposfalseneg_fuvnp_2 <- annotate_figure(
  plot_prev_pffalseposfalseneg_fuvnp,
  left = text_grob("Prevalence", rot = 90, size = 20),
  bottom = text_grob("* Change in RDT brand", hjust = 0, x = 0, size = 15, face = "italic")
) 
plot_prev_pffalseposfalseneg_fuvnp_2
ggsave(filename = paste0("../Output/new_aim1/Figures/pffalseposfalseneg_fuvnp_prev_plot_",current_date,".png"), 
       plot = plot_prev_pffalseposfalseneg_fuvnp_2,
       width = 12.5, height = 10, dpi = 300)










# Characteristics (Table 2) ---------------------------------------------------------
# by qPCR/RDT 
drc %>% 
  count(pf_pcr_original_valid_factor, pf_rdt_binary_factor, rdt_cat_3_factor)

drc %>% 
  count(pf_pcr_original_valid_factor, pf_rdt_binary_factor)
  # A lot of samples don't have data for both qPCR and RDT.

drc_pfpcrrddt_complete <- drc %>% 
  filter(!is.na(pf_pcr_original_valid) & !is.na(pf_rdt_binary)) %>% 
  mutate(
    pf_pcr_original_valid_factor_2 = case_when(
      pf_pcr_original_valid == 0 ~ "qPCR negative",
      pf_pcr_original_valid == 1 ~ "qPCR positive",
    ),
    pf_rdt_binary_factor_2 = case_when(
      pf_rdt_binary == 0 ~ "RDT negative",
      pf_rdt_binary == 1 ~ "RDT positive",
    )
  )
drc_pfpcrrddt_complete %>% 
  count(pf_pcr_original_valid, pf_pcr_original_valid_factor_2)
drc_pfpcrrddt_complete %>% 
  count(pf_rdt_binary, pf_rdt_binary_factor_2)

drc_pfpcrrddt_complete_visitpast30d <- drc_pfpcrrddt_complete %>% 
  filter(visit_within_30d == 1)


table1_characteristics_by_pfpcrrdt <- table1(~ sex_ls_verified_3_factor + agegroup_2 + ses_factor +
                                               
                                               fever_nowpast7d_2_factor + trt_nowpast7d_factor +
                                               
                                               rdt_brand_factor +
                                               
                                               study_arm + season_month + 
                                               
                                               health_area_2 + 
                                               
                                               prior_pf_pcr_pos_30d_2_factor + trt_within_30d_2_factor +

                                               pf_parasitemia_original_valid_log
                                             
                                             |
                                               pf_pcr_original_valid_factor_2*pf_rdt_binary_factor_2,
                                             
                                             data = drc_pfpcrrddt_complete,
                                             overall = F
)
table1_characteristics_by_pfpcrrdt










# For the models ----------------------------------------------------------
# Clean up.
rm(list = ls(pattern = "^(plot_|prevalence_)"))
rm(drc, drc_rural, drc_urban, drc_periurban,
   drc_imp_long)

# Get number of imputations.
m <- drc_imp$m

# Create a list of imputed datasets.
imp_list <- lapply(1:m, function(i) complete(drc_imp, i))










# Correlates -FP/others RDT -----------------------------------------------
# This is false-positive RDT vs. all the other RDT results (This is from the public health surveillance perspective).
##### Sex #####
models_falsepos_sex <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_sex <- lapply(models_falsepos_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_sex <- bind_rows(results_falsepos_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_sex <- all_results_falsepos_sex %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_sex





##### Age group #####
models_falsepos_agegroup <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_agegroup <- lapply(models_falsepos_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_agegroup <- bind_rows(results_falsepos_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_agegroup <- all_results_falsepos_agegroup %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_agegroup





##### Health area #####
models_falsepos_healtharea <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_healtharea <- lapply(models_falsepos_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_healtharea <- bind_rows(results_falsepos_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_healtharea <- all_results_falsepos_healtharea %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_healtharea





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Urbanicity #####
models_falsepos_urban <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_urban <- lapply(models_falsepos_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_urban <- bind_rows(results_falsepos_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_urban <- all_results_falsepos_urban %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_urban





##### Surveillance arm #####
models_falsepos_surveillance <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ study_arm,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_surveillance <- lapply(models_falsepos_surveillance, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_surveillance <- bind_rows(results_falsepos_surveillance, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_surveillance <- all_results_falsepos_surveillance %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_surveillance





##### RDT brand #####
models_falsepos_rdtbrand <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ rdt_brand_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_rdtbrand <- lapply(models_falsepos_rdtbrand, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_rdtbrand <- bind_rows(results_falsepos_rdtbrand, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_rdtbrand <- all_results_falsepos_rdtbrand %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_rdtbrand





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Season #####
models_falsepos_season <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ season_month,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_season <- lapply(models_falsepos_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_season <- bind_rows(results_falsepos_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_season <- all_results_falsepos_season %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_season





##### COVID #####
models_falsepos_covid <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_covid <- lapply(models_falsepos_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_covid <- bind_rows(results_falsepos_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_covid <- all_results_falsepos_covid %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_covid





##### Fever now #####
models_falsepos_fever <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falsepos_fever <- lapply(models_falsepos_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_fever <- bind_rows(results_falsepos_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_fever <- all_results_falsepos_fever %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_fever





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### qPCR Pf in past month #####
# If recent visit
  # This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_falsepos_pfqpcrprior30d <- lapply(imp_list, function(data_i) {
  data_visit30d <- data_i %>% 
    filter(visit_within_30d == 1)
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ prior_pf_pcr_pos_30d_factor,
    family = binomial(link = "identity"),
    id = data_visit30d$participant_id_all_verified_2,
    data = data_visit30d,
    corstr = "exchangeable"
  )
})
results_falsepos_pfqpcrprior30d <- lapply(models_falsepos_pfqpcrprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_pfqpcrprior30d <- bind_rows(results_falsepos_pfqpcrprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_pfqpcrprior30d <- all_results_falsepos_pfqpcrprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_pfqpcrprior30d





##### Treatment in past month #####
# If recent visit
# This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_falsepos_trtprior30d <- lapply(imp_list, function(data_i) {
  data_visit30d <- data_i %>% 
    filter(visit_within_30d == 1)
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_visit30d$participant_id_all_verified_2,
    data = data_visit30d,
    corstr = "exchangeable"
  )
})
results_falsepos_trtprior30d <- lapply(models_falsepos_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falsepos_trtprior30d <- bind_rows(results_falsepos_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falsepos_trtprior30d <- all_results_falsepos_trtprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falsepos_trtprior30d

rm(list = ls(pattern = "^(models_|results_|all_results_)"))










# Correlates -FN/others RDT -----------------------------------------------
# This is false-negative RDT vs. all the other RDT results (This is from the public health surveillance point of view).
##### Sex #####
models_falseneg_sex <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_sex <- lapply(models_falseneg_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_sex <- bind_rows(results_falseneg_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_sex <- all_results_falseneg_sex %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_sex





##### Age group #####
models_falseneg_agegroup <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_agegroup <- lapply(models_falseneg_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_agegroup <- bind_rows(results_falseneg_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_agegroup <- all_results_falseneg_agegroup %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_agegroup





##### Health area #####
models_falseneg_healtharea <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_healtharea <- lapply(models_falseneg_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_healtharea <- bind_rows(results_falseneg_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_healtharea <- all_results_falseneg_healtharea %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_healtharea





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Urbanicity #####
models_falseneg_urban <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_urban <- lapply(models_falseneg_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_urban <- bind_rows(results_falseneg_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_urban <- all_results_falseneg_urban %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_urban





##### Surveillance arm #####
models_falseneg_surveillance <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ study_arm,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_surveillance <- lapply(models_falseneg_surveillance, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_surveillance <- bind_rows(results_falseneg_surveillance, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_surveillance <- all_results_falseneg_surveillance %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_surveillance





##### RDT brand #####
models_falseneg_rdtbrand <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ rdt_brand_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_rdtbrand <- lapply(models_falseneg_rdtbrand, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_rdtbrand <- bind_rows(results_falseneg_rdtbrand, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_rdtbrand <- all_results_falseneg_rdtbrand %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_rdtbrand





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Season #####
models_falseneg_season <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ season_month,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_season <- lapply(models_falseneg_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_season <- bind_rows(results_falseneg_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_season <- all_results_falseneg_season %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_season





##### COVID #####
models_falseneg_covid <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_covid <- lapply(models_falseneg_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_covid <- bind_rows(results_falseneg_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_covid <- all_results_falseneg_covid %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_covid





##### Fever now #####
models_falseneg_fever <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_fever <- lapply(models_falseneg_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_fever <- bind_rows(results_falseneg_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_fever <- all_results_falseneg_fever %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_fever





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Pf200 #####
models_falseneg_pf200 <- lapply(imp_list, function(data_i) {
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ pf_parasitemia_original_valid_200_factor,
    family = binomial(link = "identity"),
    id = data_i$participant_id_all_verified_2,
    data = data_i,
    corstr = "exchangeable"
  )
})
results_falseneg_pf200 <- lapply(models_falseneg_pf200, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_pf200 <- bind_rows(results_falseneg_pf200, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_pf200 <- all_results_falseneg_pf200 %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_pf200





##### qPCR Pf in past month #####
# If recent visit
# This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_falseneg_pfqpcrprior30d <- lapply(imp_list, function(data_i) {
  data_visit30d <- data_i %>% 
    filter(visit_within_30d == 1)
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ prior_pf_pcr_pos_30d_factor,
    family = binomial(link = "identity"),
    id = data_visit30d$participant_id_all_verified_2,
    data = data_visit30d,
    corstr = "exchangeable"
  )
})
results_falseneg_pfqpcrprior30d <- lapply(models_falseneg_pfqpcrprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_pfqpcrprior30d <- bind_rows(results_falseneg_pfqpcrprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_pfqpcrprior30d <- all_results_falseneg_pfqpcrprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_pfqpcrprior30d





##### Treatment in past month #####
# If recent visit
# This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_falseneg_trtprior30d <- lapply(imp_list, function(data_i) {
  data_visit30d <- data_i %>% 
    filter(visit_within_30d == 1)
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_visit30d$participant_id_all_verified_2,
    data = data_visit30d,
    corstr = "exchangeable"
  )
})
results_falseneg_trtprior30d <- lapply(models_falseneg_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_falseneg_trtprior30d <- bind_rows(results_falseneg_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_falseneg_trtprior30d <- all_results_falseneg_trtprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_falseneg_trtprior30d

rm(list = ls(pattern = "^(models_|results_|all_results_)"))










# Correlates -FP/TN RDT -----------------------------------------------
# This is false-positive RDT vs. true-negative RDT (This is from the diagnostic performance/accuracy point of view).
##### Sex #####
models_fptn_sex <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_sex <- lapply(models_fptn_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_sex <- bind_rows(results_fptn_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_sex <- all_results_fptn_sex %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_sex





##### Age group #####
models_fptn_agegroup <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_agegroup <- lapply(models_fptn_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_agegroup <- bind_rows(results_fptn_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_agegroup <- all_results_fptn_agegroup %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_agegroup





##### Health area #####
models_fptn_healtharea <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_healtharea <- lapply(models_fptn_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_healtharea <- bind_rows(results_fptn_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_healtharea <- all_results_fptn_healtharea %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_healtharea





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Urbanicity #####
models_fptn_urban <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_urban <- lapply(models_fptn_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_urban <- bind_rows(results_fptn_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_urban <- all_results_fptn_urban %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_urban





##### Surveillance arm #####
models_fptn_surveillance <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ study_arm,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_surveillance <- lapply(models_fptn_surveillance, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_surveillance <- bind_rows(results_fptn_surveillance, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_surveillance <- all_results_fptn_surveillance %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_surveillance





##### RDT brand #####
models_fptn_rdtbrand <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ rdt_brand_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_rdtbrand <- lapply(models_fptn_rdtbrand, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_rdtbrand <- bind_rows(results_fptn_rdtbrand, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_rdtbrand <- all_results_fptn_rdtbrand %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_rdtbrand





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Season #####
models_fptn_season <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ season_month,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_season <- lapply(models_fptn_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_season <- bind_rows(results_fptn_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_season <- all_results_fptn_season %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_season





##### COVID #####
models_fptn_covid <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_covid <- lapply(models_fptn_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_covid <- bind_rows(results_fptn_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_covid <- all_results_fptn_covid %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_covid





##### Fever now #####
models_fptn_fever <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_fever <- lapply(models_fptn_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_fever <- bind_rows(results_fptn_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_fever <- all_results_fptn_fever %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_fever





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### qPCR Pf in past month #####
# If recent visit
# This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_fptn_pfqpcrprior30d <- lapply(imp_list, function(data_i) {
  
  data_fptn_visit30d <- data_i %>% 
    filter(visit_within_30d == 1 & 
             (pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
    )
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ prior_pf_pcr_pos_30d_factor,
    family = binomial(link = "identity"),
    id = data_fptn_visit30d$participant_id_all_verified_2,
    data = data_fptn_visit30d,
    corstr = "exchangeable"
  )
})
results_fptn_pfqpcrprior30d <- lapply(models_fptn_pfqpcrprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_pfqpcrprior30d <- bind_rows(results_fptn_pfqpcrprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_pfqpcrprior30d <- all_results_fptn_pfqpcrprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_pfqpcrprior30d





##### Treatment in past month #####
#####* Regardless of recent visit #####
models_fptn_trtprior30d <- lapply(imp_list, function(data_i) {
  
  data_fptn <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False positive" |
             pf_rdt_correct_cat_original_valid_factor == "True negative")
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_fptn$participant_id_all_verified_2,
    data = data_fptn,
    corstr = "exchangeable"
  )
})
results_fptn_trtprior30d <- lapply(models_fptn_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_trtprior30d <- bind_rows(results_fptn_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_trtprior30d <- all_results_fptn_trtprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_trtprior30d



#####* If recent visit #####
models_fptn_trtprior30d_2 <- lapply(imp_list, function(data_i) {
  
  data_fptn_visit30d <- data_i %>% 
    filter(visit_within_30d == 1 & 
             (pf_rdt_correct_cat_original_valid_factor == "False positive" |
                pf_rdt_correct_cat_original_valid_factor == "True negative")
    )
  
  geeglm(
    pf_rdt_falsepos_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_fptn_visit30d$participant_id_all_verified_2,
    data = data_fptn_visit30d,
    corstr = "exchangeable"
  )
})
results_fptn_trtprior30d_2 <- lapply(models_fptn_trtprior30d_2, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fptn_trtprior30d_2 <- bind_rows(results_fptn_trtprior30d_2, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fptn_trtprior30d_2 <- all_results_fptn_trtprior30d_2 %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fptn_trtprior30d_2

rm(list = ls(pattern = "^(models_|results_|all_results_)"))









# Correlates -FN/TP RDT -----------------------------------------------
# This is false-negative RDT vs. true-positive RDT (This is from the diagnostic performance/accuracy point of view).
##### Sex #####
models_fntp_sex <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_sex <- lapply(models_fntp_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_sex <- bind_rows(results_fntp_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_sex <- all_results_fntp_sex %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_sex





##### Age group #####
models_fntp_agegroup <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_agegroup <- lapply(models_fntp_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_agegroup <- bind_rows(results_fntp_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_agegroup <- all_results_fntp_agegroup %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_agegroup





##### Health area #####
models_fntp_healtharea <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_healtharea <- lapply(models_fntp_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_healtharea <- bind_rows(results_fntp_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_healtharea <- all_results_fntp_healtharea %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_healtharea





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Urbanicity #####
models_fntp_urban <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_urban <- lapply(models_fntp_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_urban <- bind_rows(results_fntp_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_urban <- all_results_fntp_urban %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_urban





##### Surveillance arm #####
models_fntp_surveillance <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ study_arm,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_surveillance <- lapply(models_fntp_surveillance, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_surveillance <- bind_rows(results_fntp_surveillance, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_surveillance <- all_results_fntp_surveillance %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_surveillance





##### RDT brand #####
models_fntp_rdtbrand <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ rdt_brand_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_rdtbrand <- lapply(models_fntp_rdtbrand, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_rdtbrand <- bind_rows(results_fntp_rdtbrand, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_rdtbrand <- all_results_fntp_rdtbrand %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_rdtbrand





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Season #####
models_fntp_season <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ season_month,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_season <- lapply(models_fntp_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_season <- bind_rows(results_fntp_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_season <- all_results_fntp_season %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_season





##### COVID #####
models_fntp_covid <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_covid <- lapply(models_fntp_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_covid <- bind_rows(results_fntp_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_covid <- all_results_fntp_covid %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_covid





##### Fever now #####
models_fntp_fever <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_fever <- lapply(models_fntp_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_fever <- bind_rows(results_fntp_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_fever <- all_results_fntp_fever %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_fever





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Pf200 #####
models_fntp_pf200 <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ pf_parasitemia_original_valid_200_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_pf200 <- lapply(models_fntp_pf200, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_pf200 <- bind_rows(results_fntp_pf200, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_pf200 <- all_results_fntp_pf200 %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_pf200





##### qPCR Pf in past month #####
# If recent visit
# This means that analysis is limited to those with 2 visits within 30 days of each other. 
models_fntp_pfqpcrprior30d <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(visit_within_30d == 1 & 
             (pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
    )
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ prior_pf_pcr_pos_30d_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_pfqpcrprior30d <- lapply(models_fntp_pfqpcrprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_pfqpcrprior30d <- bind_rows(results_fntp_pfqpcrprior30d, .id = "imp")

# Number of imputations
m <- length(models_fntp_pfqpcrprior30d)

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_pfqpcrprior30d <- all_results_fntp_pfqpcrprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_pfqpcrprior30d





##### Treatment in past month #####
#####* Regardless of recent visit #####
models_fntp_trtprior30d <- lapply(imp_list, function(data_i) {
  
  data_fntp <- data_i %>% 
    filter(pf_rdt_correct_cat_original_valid_factor == "False negative" |
             pf_rdt_correct_cat_original_valid_factor == "True positive")
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_fntp$participant_id_all_verified_2,
    data = data_fntp,
    corstr = "exchangeable"
  )
})
results_fntp_trtprior30d <- lapply(models_fntp_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_trtprior30d <- bind_rows(results_fntp_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_trtprior30d <- all_results_fntp_trtprior30d %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_trtprior30d



#####* If recent visit #####
models_fntp_trtprior30d_2 <- lapply(imp_list, function(data_i) {
  
  data_fntp_visit30d <- data_i %>% 
    filter(visit_within_30d == 1 & 
             (pf_rdt_correct_cat_original_valid_factor == "False negative" |
                pf_rdt_correct_cat_original_valid_factor == "True positive")
    )
  
  geeglm(
    pf_rdt_fn_vs_others_original_valid ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_fntp_visit30d$participant_id_all_verified_2,
    data = data_fntp_visit30d,
    corstr = "exchangeable"
  )
})
results_fntp_trtprior30d_2 <- lapply(models_fntp_trtprior30d_2, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_fntp_trtprior30d_2 <- bind_rows(results_fntp_trtprior30d_2, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_fntp_trtprior30d_2 <- all_results_fntp_trtprior30d_2 %>%
  group_by(term) %>%
  summarise(
    qbar = mean(estimate),
    ubar = mean(std.error^2),
    b = var(estimate),
    t = ubar + (1 + 1/m) * b,
    df_old = (m - 1) * (1 + ubar / ((1 + 1/m) * b))^2,  # old (Rubin 1987) df
    se = sqrt(t),
    p_value = 2 * pt(-abs(qbar / se), df = df_old),
    ci_lower = qbar - 1.96 * se,
    ci_upper = qbar + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(across(c(qbar, se, p_value, ci_lower, ci_upper), ~ round(.x, 4)))
pooled_results_fntp_trtprior30d_2

rm(list = ls(pattern = "^(models_|results_|all_results_)"))










# Forest plots ------------------------------------------------------------
variable_level_cleaned_list <- c("COVID vs. pre-COVID",
                                 
                                 "Clinic vs. Household visits",
                                 
                                 "Rainy vs. Dry season",
                                 
                                 "Urban vs. Peri-urban/Rural",
                                 
                                 "Urban vs. Rural", 
                                 "Peri-urban vs. Rural",

                                 "Any vs. no treatment in past month",

                                 "Pf vs. no Pf in past month",

                                 "HRP2 only vs. HRP2/pan-LDH RDT",
                                 
                                 "200+ vs. under 200 Pf/uL*",

                                 "Symptomatic vs. Asymptomatic",
                                 
                                 "15+ y/o vs. Under 5", 
                                 "5-14 y/o vs. Under 5",
                                 
                                 "Female vs. Male")





##### False-positive #####
#####* Vs. others #####
# Combine all the results.
prevdiff_pooled_results_falsepos <- bind_rows(pooled_results_falsepos_sex, pooled_results_falsepos_agegroup,
                                              pooled_results_falsepos_healtharea, pooled_results_falsepos_urban,
                                              pooled_results_falsepos_surveillance, 
                                              pooled_results_falsepos_rdtbrand, pooled_results_falsepos_season,
                                             # pooled_results_falsepos_covid,
                                              pooled_results_falsepos_fever,
                                              pooled_results_falsepos_pfqpcrprior30d, pooled_results_falsepos_trtprior30d
                                              )

# Order the variable levels.
prevdiff_pooled_results_falsepos_cleaned <- prevdiff_pooled_results_falsepos %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",
      
      term == "study_armClinic visits" ~ "Clinic vs. Household visits",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",

      term == "rdt_brand_factorCareStart" ~ "HRP2 only vs. HRP2/pan-LDH RDT",
      
      term == "trt_anyact_within_30d_factorYes" ~ "ACT vs. no ACT in past month",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month",
      
      term == "prior_pf_pcr_pos_30d_factorYes" ~ "Pf vs. no Pf in past month",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "pf_parasitemia_original_valid_200_factorAt least 200 Pf/uL" ~ "200+ vs. under 200 Pf/uL*"
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                           levels = variable_level_cleaned_list),
    
    outcome = "False-positive vs. non-false-positive RDT"
  ) 


# Generate the forest plot.
prevdiff_pooled_results_falsepos_cleaned_forestplot <- ggplot(prevdiff_pooled_results_falsepos_cleaned, 
                                                              aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of false-positive RDT",
    # title = ""
  )
prevdiff_pooled_results_falsepos_cleaned_forestplot



#####* Vs. true-negative #####
# Combine all the results.
prevdiff_pooled_results_fptn <- bind_rows(pooled_results_fptn_sex, pooled_results_fptn_agegroup,
                                          pooled_results_fptn_healtharea, pooled_results_fptn_urban,
                                          pooled_results_fptn_surveillance, 
                                          pooled_results_fptn_rdtbrand, pooled_results_fptn_season,
                                         # pooled_results_fptn_covid,
                                          pooled_results_fptn_fever,
                                          pooled_results_fptn_pfqpcrprior30d, pooled_results_fptn_trtprior30d
)

# Order the variable levels.
prevdiff_pooled_results_fptn_cleaned <- prevdiff_pooled_results_fptn %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",
      
      term == "study_armClinic visits" ~ "Clinic vs. Household visits",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",
      
      term == "rdt_brand_factorCareStart" ~ "HRP2 only vs. HRP2/pan-LDH RDT",
      
      term == "trt_anyact_within_30d_factorYes" ~ "ACT vs. no ACT in past month",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month",
      
      term == "prior_pf_pcr_pos_30d_factorYes" ~ "Pf vs. no Pf in past month",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "pf_parasitemia_original_valid_200_factorAt least 200 Pf/uL" ~ "200+ vs. under 200 Pf/uL*"
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                           levels = variable_level_cleaned_list),
    
    outcome = "False-positive vs. true-negative RDT"
  ) 


# Generate the forest plot.
prevdiff_pooled_results_fptn_cleaned_forestplot <- ggplot(prevdiff_pooled_results_fptn_cleaned, 
                                                          aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of false-positive RDT",
    # title = ""
  )
prevdiff_pooled_results_fptn_cleaned_forestplot





##### False-negative #####
#####* Vs. others #####
# Combine all the results.
prevdiff_pooled_results_falseneg <- bind_rows(pooled_results_falseneg_sex, pooled_results_falseneg_agegroup,
                                              pooled_results_falseneg_healtharea, pooled_results_falseneg_urban,
                                              pooled_results_falseneg_surveillance, 
                                              pooled_results_falseneg_rdtbrand, pooled_results_falseneg_season,
                                             # pooled_results_falseneg_covid, 
                                              pooled_results_falseneg_fever,
                                              pooled_results_falseneg_pf200, pooled_results_falseneg_pfqpcrprior30d, pooled_results_falseneg_trtprior30d
)

# Order the variable levels.
prevdiff_pooled_results_falseneg_cleaned <- prevdiff_pooled_results_falseneg %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",
      
      term == "study_armClinic visits" ~ "Clinic vs. Household visits",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",
      
      term == "rdt_brand_factorCareStart" ~ "HRP2 only vs. HRP2/pan-LDH RDT",
      
      term == "trt_anyact_within_30d_factorYes" ~ "ACT vs. no ACT in past month",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month",
      
      term == "prior_pf_pcr_pos_30d_factorYes" ~ "Pf vs. no Pf in past month",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "pf_parasitemia_original_valid_200_factorAt least 200 Pf/uL" ~ "200+ vs. under 200 Pf/uL*"
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                           levels = variable_level_cleaned_list),
    
    outcome = "False-negative vs. non-false-negative RDT"
  ) 

# Generate the forest plot.
prevdiff_pooled_results_falseneg_cleaned_forestplot <- ggplot(prevdiff_pooled_results_falseneg_cleaned, 
                                                              aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of false-negative RDT",
    # title = ""
  )
prevdiff_pooled_results_falseneg_cleaned_forestplot



#####* Vs. true-positive #####
# Combine all the results.
prevdiff_pooled_results_fntp <- bind_rows(pooled_results_fntp_sex, pooled_results_fntp_agegroup,
                                          pooled_results_fntp_healtharea, pooled_results_fntp_urban,
                                          pooled_results_fntp_surveillance, 
                                          pooled_results_fntp_rdtbrand, pooled_results_fntp_season,
                                         # pooled_results_fntp_covid, 
                                          pooled_results_fntp_fever,
                                          pooled_results_fntp_pf200, pooled_results_fntp_pfqpcrprior30d, pooled_results_fntp_trtprior30d
)

# Order the variable levels.
prevdiff_pooled_results_fntp_cleaned <- prevdiff_pooled_results_fntp %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",
      
      term == "study_armClinic visits" ~ "Clinic vs. Household visits",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",
      
      term == "rdt_brand_factorCareStart" ~ "HRP2 only vs. HRP2/pan-LDH RDT",
      
      term == "trt_anyact_within_30d_factorYes" ~ "ACT vs. no ACT in past month",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month",
      
      term == "prior_pf_pcr_pos_30d_factorYes" ~ "Pf vs. no Pf in past month",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "pf_parasitemia_original_valid_200_factorAt least 200 Pf/uL" ~ "200+ vs. under 200 Pf/uL*"
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                           levels = variable_level_cleaned_list),
    
    outcome = "False-negative vs. true-positive RDT"
  ) 

# Generate the forest plot.
prevdiff_pooled_results_fntp_cleaned_forestplot <- ggplot(prevdiff_pooled_results_fntp_cleaned, 
                                                          aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of false-negative RDT",
    # title = ""
  )
prevdiff_pooled_results_fntp_cleaned_forestplot





##### False-positive & false-negative #####
#####* FP/others and FN/others (Figure 3) #####
falsepos_falseneg_combined_prevdiff_results_pooled <- bind_rows(prevdiff_pooled_results_falsepos_cleaned, prevdiff_pooled_results_falseneg_cleaned)
falsepos_falseneg_combined_prevdiff_results_pooled <- falsepos_falseneg_combined_prevdiff_results_pooled %>% 
  mutate(
    outcome_group = factor(outcome,
                           levels = c("False-positive RDT", "False-negative RDT"))
  )
write_csv(falsepos_falseneg_combined_prevdiff_results_pooled, paste0("../Output/new_aim1/Tables/falsepos_falseneg_combined_prevdiff_results_pooled_",current_date,".csv"))

falsepos_falseneg_combined_prevdiff_results_pooled_forestplot <- ggplot(falsepos_falseneg_combined_prevdiff_results_pooled, 
                                                                        aes(x = qbar, y = variable_level_cleaned_factor, color = outcome)) +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), position = position_dodge(width = 0.5), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_color_manual(values = palette_archambault, guide = guide_legend(reverse = TRUE)) +
  # scale_color_manual(values = palette_archambault) +
  scale_x_continuous(
    breaks = seq(-0.4, 0.4, by = 0.05)  
  ) +
  labs(
    x = "Prevalence difference (95% CI)",
    y = NULL,
    color = "Outcome"
  ) +
  theme_classic(base_size = 15) +
  theme(legend.position = "bottom")
falsepos_falseneg_combined_prevdiff_results_pooled_forestplot
ggsave(paste0("../Output/new_aim1/Figures/falsepos_falseneg_combined_prevdiff_results_pooled_forestplot_",current_date,".png"),
       falsepos_falseneg_combined_prevdiff_results_pooled_forestplot,
       width = 10, height = 8, dpi = 300)



#####* FP/TN and FN/TP (Figure S3) #####
fptn_fntp_combined_prevdiff_results_pooled <- bind_rows(prevdiff_pooled_results_fptn_cleaned, prevdiff_pooled_results_fntp_cleaned)
fptn_fntp_combined_prevdiff_results_pooled <- fptn_fntp_combined_prevdiff_results_pooled %>% 
  mutate(
    outcome_group = factor(outcome,
                           levels = c("False-positive RDT", "False-negative RDT"))
  )
write_csv(fptn_fntp_combined_prevdiff_results_pooled, paste0("../Output/new_aim1/Tables/fptn_fntp_combined_prevdiff_results_pooled_",current_date,".csv"))


fptn_fntp_combined_prevdiff_results_pooled_forestplot <- ggplot(fptn_fntp_combined_prevdiff_results_pooled, 
                                                                aes(x = qbar, y = variable_level_cleaned_factor, color = outcome)) +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), position = position_dodge(width = 0.5), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_color_manual(values = palette_archambault, guide = guide_legend(reverse = TRUE)) +
  # scale_color_manual(values = palette_archambault) +
  scale_x_continuous(
    breaks = seq(-0.4, 0.6, by = 0.10)  
  ) +
  labs(
    x = "Prevalence difference (95% CI)",
    y = NULL,
    color = "Outcome"
  ) +
  theme_classic(base_size = 15) +
  theme(legend.position = "bottom")
fptn_fntp_combined_prevdiff_results_pooled_forestplot
ggsave(paste0("../Output/new_aim1/Figures/fptn_fntp_combined_prevdiff_results_pooled_forestplot_",current_date,".png"),
       fptn_fntp_combined_prevdiff_results_pooled_forestplot,
       width = 10, height = 8, dpi = 300)





# Disclaimer -Some help from ChatGPT and GitHub Copilot
