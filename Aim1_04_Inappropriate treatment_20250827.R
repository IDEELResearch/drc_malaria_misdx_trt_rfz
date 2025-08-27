# Description -------------------------------------------------------------
# Ruthly François-Zafka
# Updated on August 27th, 2025
# Falciparum malaria misdiagnosis and inappropriate treatment in the DRC
  # Extent of inappropriate treatment (observed data)
  # Correlates of under- and over-treatment (imputed data)
  # Effect of RDT on treatment, overall and by fever status (imputed data)










# Libraries ----------------------------------------------------------------
library(tidyverse)
library(gtsummary)
library(flextable)
library(table1)
library(tableone)
library(crosstable)
library(purrr)
library(broom)
library(MetBrewer)
library(ggalluvial) 
library(ggpubr)

library(mice)
library(mitools)

library(geepack)


library(furrr)
library(future)
library(future.apply)











# Current date ------------------------------------------------------------
current_date <- format(Sys.Date(), "%Y%m%d")









# Datasets ----------------------------------------------------------------
# Dataset with attended visits
drc <- read_rds("../Output/Data/drc_phase1and2_observeddata_2025-08-27.rds")

drc_passive <- drc %>% 
  filter(study_arm == "Clinic visits")





# Imputed datasets
drc_imp <- read_rds("../Output/Data/drc_phase1and2_imputeddata_2025-08-27.rds")



drc_imp_long <- complete(drc_imp, "long", include = TRUE)

drc_imp_long_passive <- drc_imp_long %>% 
  filter(study_arm == "Clinic visits")



drc_imp_long_nooriginal <- drc_imp_long %>% 
  filter(.imp != 0)

drc_imp_long_nooriginal_passive <- drc_imp_long %>% 
  filter(.imp != 0) %>% 
  filter(study_arm == "Clinic visits")










# Color palettes  -------------------------------------------------------
palette_archambault <- met.brewer("Archambault")
palette_isfahan2 <- met.brewer("Isfahan2")










# Treatment ---------------------------------------------------------------
##### Any Plasmodium #####
# I am interested in whether people received proper treatment for a current episode. 
# These data are collected primarily during the clinic visits (VNP = visite non-planifiée or unscheduled visit).

# Get a sense of missingness.
drc_passive %>% 
  count(trt_nowpast7d_factor)
  # 20% missingness (1779 out of 9020)



# Number of infections treated correctly
drc_passive %>% count(rdt_cat_3_factor, trt_nowpast7d_factor, trt_proper_rdt_cat_factor, trt_proper_pfrdt_cat_factor)
drc_passive %>% count(rdt_cat_3_factor, trt_nowpast7d_factor, trt_proper_rdt_cat_factor)

table(drc_passive$trt_proper_rdt_binary_factor, useNA = 'ifany')
table(drc_passive$trt_proper_rdt_cat_factor, useNA = 'ifany')



# Number of RDT-negative who received treatment and RDT-positive who did not
table(drc_passive$rdt_binary_factor, drc_passive$trt_nowpast7d_factor, useNA = 'ifany')
crosstable(drc_passive, rdt_done_2_factor, by = trt_nowpast7d_factor)
crosstable(drc_passive, rdt_binary_factor, by = trt_nowpast7d_factor)



#####* Original dataset #####
trt_rdt <- drc_passive %>%
  group_by(rdt_binary_factor) %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2),
    n_samples = n(),
    
    n_trt_missing = sum(is.na(trt_nowpast7d)),
    pct_trt_missing  = round(n_trt_missing/n_samples, 2),
    
    n_trt_withdata = sum(!is.na(trt_nowpast7d)),
    pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
    
    n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
    pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
    
    n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
    pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2) # round(n_trt_notreceived/n_samples, 2)
    
  ) %>% 
  ungroup() %>% 
  select(rdt_binary_factor, n_people, n_samples, pct_trt_missing, pct_trt_received, pct_trt_notreceived, everything())



#####* Imputed dataset #####
# For comparison
trt_rdt_by_imp <- map_dfr(1:50, function(i) {
  drc_imp_long_nooriginal_passive %>%
    filter(.imp == i) %>%
    group_by(rdt_binary_factor) %>%
    summarise(
      n_people = n_distinct(participant_id_all_verified_2),
      n_samples = n(),
      
      n_trt_missing = sum(is.na(trt_nowpast7d)),
      pct_trt_missing  = round(n_trt_missing/n_samples, 2),
      
      n_trt_withdata = sum(!is.na(trt_nowpast7d)),
      pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
      
      n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
      pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
      
      n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
      pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2),
      
      .groups = "drop"
    ) %>%
    mutate(.imp = i)
})

trt_rdt_pooled <- trt_rdt_by_imp %>%
  group_by(rdt_binary_factor) %>%
  summarise(across(
    starts_with("pct_"),
    \(x) mean(x, na.rm = TRUE)
  )) %>%
  ungroup()





##### P. falciparum #####
# Removing the non-falciparum infections (to avoid cases when treatment being marked as 'inappropriate' when given to Pf RDT-negative but positive for other Plasmodium)
drc_passive %>% 
  count(rdt_cat_3, rdt_cat_3_factor, pf_rdt_binary_factor)
  # 174 to be removed

drc_passive_pf <- drc_passive %>% 
  filter(rdt_cat_3 != 2)
  # 174 removed as well as the missing values
drc_passive_pf %>% 
  count(rdt_cat_3, rdt_cat_3_factor, pf_rdt_binary_factor)


# Number of infections treated correctly
drc_passive_pf %>% count(rdt_cat_3_factor, trt_nowpast7d_factor, trt_proper_rdt_cat_factor, trt_proper_pfrdt_cat_factor)
drc_passive_pf %>% count(rdt_cat_3_factor, trt_nowpast7d_factor, trt_proper_pfrdt_cat_factor)

table(drc_passive_pf$trt_proper_pfrdt_binary_factor, useNA = 'ifany')
table(drc_passive_pf$trt_proper_pfrdt_cat_factor, useNA = 'ifany')


# Number of RDT-negative who received treatment and RDT-positive who did not
table(drc_passive_pf$pf_rdt_binary_factor, drc_passive_pf$trt_nowpast7d_factor, useNA = 'ifany')
crosstable(drc_passive_pf, rdt_done_2_factor, by = trt_nowpast7d_factor)
crosstable(drc_passive_pf, pf_rdt_binary_factor, by = trt_nowpast7d_factor)


#####* Original dataset #####
trt_pfrdt <- drc_passive_pf %>%
  group_by(pf_rdt_binary_factor) %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2),
    n_samples = n(),
    
    n_trt_missing = sum(is.na(trt_nowpast7d)),
    pct_trt_missing  = round(n_trt_missing/n_samples, 2),
    
    n_trt_withdata = sum(!is.na(trt_nowpast7d)),
    pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
    
    n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
    pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
    
    n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
    pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2) # round(n_trt_notreceived/n_samples, 2)
    
  ) %>% 
  ungroup() %>% 
  select(pf_rdt_binary_factor, n_people, n_samples, pct_trt_missing, pct_trt_received, pct_trt_notreceived, everything())



#####* Imputed dataset #####
# For comparison
drc_imp_long_nooriginal_passive %>% 
  count(rdt_cat_3, rdt_cat_3_factor, pf_rdt_binary_factor)

drc_imp_long_nooriginal_passive_pf <- drc_imp_long_nooriginal_passive %>%
  filter(rdt_cat_3 != 2)
drc_imp_long_nooriginal_passive_pf %>% 
  count(rdt_cat_3, rdt_cat_3_factor, pf_rdt_binary_factor)

trt_pfrdt_by_imp <- map_dfr(1:50, function(i) {
  drc_imp_long_nooriginal_passive_pf %>%
    filter(.imp == i) %>%
    group_by(pf_rdt_binary_factor) %>%
    summarise(
      n_people = n_distinct(participant_id_all_verified_2),
      n_samples = n(),
      
      n_trt_missing = sum(is.na(trt_nowpast7d)),
      pct_trt_missing  = round(n_trt_missing/n_samples, 2),
      
      n_trt_withdata = sum(!is.na(trt_nowpast7d)),
      pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
      
      n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
      pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
      
      n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
      pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2),
      
      .groups = "drop"
    ) %>%
    mutate(.imp = i)
})

trt_pfrdt_pooled <- trt_pfrdt_by_imp %>%
  group_by(pf_rdt_binary_factor) %>%
  summarise(across(
    starts_with("pct_"),
    \(x) mean(x, na.rm = TRUE)
  )) %>%
  ungroup()










# Pf infection to Dx to treatment ---------------------------------------------
# All non-Pf RDTs were removed.

##### Original dataset (Figure 4) #####
# Get a sense of the infection-diagnosis-treatment cascade.
drc_passive_pf %>% 
  filter(!is.na(pf_pcr_original_valid_factor) & !is.na(rdt_binary_factor) & !is.na(trt_nowpast7d_factor)) %>% 
  count(pf_pcr_original_valid_factor, rdt_binary_factor, trt_nowpast7d_factor)

trt_pcr_rdt_nononpf <- drc_passive_pf %>%
  group_by(pf_pcr_original_valid_factor, rdt_binary_factor) %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2),
    n_samples = n(),
    
    n_trt_missing = sum(is.na(trt_nowpast7d)),
    pct_trt_missing  = round(n_trt_missing/n_samples, 2),
    
    n_trt_withdata = sum(!is.na(trt_nowpast7d)),
    pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
    
    n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
    pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
    
    n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
    pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2) # round(n_trt_notreceived/n_samples, 2)
    
  ) %>% 
  ungroup() %>% 
  select(pf_pcr_original_valid_factor, rdt_binary_factor, n_people, n_samples, pct_trt_missing, pct_trt_received, pct_trt_notreceived, everything())

# Get count for Sankey plot removing missing values.
trt_pcr_rdtnononpf_2 <- drc_passive_pf %>% 
  filter(!is.na(pf_pcr_original_valid_factor) & !is.na(rdt_binary_factor) & !is.na(trt_nowpast7d_factor)) %>% 
  count(pf_pcr_original_valid_factor, rdt_binary_factor, trt_nowpast7d_factor)
trt_pcr_rdtnononpf_2

trt_pcr_rdtnononpf_2 <- trt_pcr_rdtnononpf_2 %>%
  mutate(alluvium_id = paste0(pf_pcr_original_valid_factor, "_", 
                              rdt_binary_factor, "_", 
                              trt_nowpast7d_factor))

# Convert to long format.
trt_pcr_rdtnononpf_2_long <- trt_pcr_rdtnononpf_2 %>%
  pivot_longer(cols = c(pf_pcr_original_valid_factor, rdt_binary_factor, 
                        trt_nowpast7d_factor),
               names_to = "stage", values_to = "category")

# Define order for x-axis (stages).
trt_pcr_rdtnononpf_2_long$stage <- factor(trt_pcr_rdtnononpf_2_long$stage, 
                                          levels = c("pf_pcr_original_valid_factor", "rdt_binary_factor", 
                                                     "trt_nowpast7d_factor"),
                                          labels = c("P. falciparum qPCR", "P. falciparum RDT", "Treatment"))

# Sankey plot
sankeyplot_pfpcrrdttrt_nononpf_noyaxis <- ggplot(trt_pcr_rdtnononpf_2_long, aes(x = stage, stratum = category, alluvium = alluvium_id, y = n)) +
  geom_flow(stat = "alluvium", aes(fill = alluvium_id), alpha = 0.6, curve_type = "sigmoid") +  # Smooth curved flow
  geom_stratum(fill = "gray80", color = "black", size = 0.5) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), 
            size = 4,  angle = 90) +
  theme_classic() +
  # scale_y_continuous(limits = c(0, 7000), breaks = seq(0, 7000, by = 1000)) +
  scale_x_discrete(expand = c(0.1, 0.1)) +  # Ensures proper spacing
  # scale_fill_manual(values = palette_archambault) +
  scale_fill_viridis_d(option = "plasma", guide = "none") +  # Better color scheme
  labs(
    # title = "Sankey diagram of P. falciparum diagnosis and treatment",
    x = "", 
    y = "") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )
sankeyplot_pfpcrrdttrt_nononpf_noyaxis
ggsave(paste0("../Output/new_aim1/Figures/sankeyplot_pfpcrrdttrt_nononpf_noyaxis_",current_date,".png"),
       sankeyplot_pfpcrrdttrt_nononpf_noyaxis)





##### Imputed dataset #####
# For comparison
# Get a sense of the infection-diagnosis-treatment cascade.
drc_imp_long_nooriginal_passive_pf %>% 
  filter(!is.na(pf_pcr_original_valid_factor) & !is.na(rdt_binary_factor) & !is.na(trt_nowpast7d_factor)) %>% 
  count(pf_pcr_original_valid_factor, rdt_binary_factor, trt_nowpast7d_factor)

trt_pcr_rdt_nononpf_imp <- drc_imp_long_nooriginal_passive_pf %>%
  group_by(pf_pcr_original_valid_factor, rdt_binary_factor) %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2),
    n_samples = n(),
    
    n_trt_missing = sum(is.na(trt_nowpast7d)),
    pct_trt_missing  = round(n_trt_missing/n_samples, 2),
    
    n_trt_withdata = sum(!is.na(trt_nowpast7d)),
    pct_trt_withdata  = round(n_trt_withdata/n_samples, 2),
    
    n_trt_received = sum(trt_nowpast7d, na.rm = TRUE),
    pct_trt_received = round(mean(trt_nowpast7d, na.rm = TRUE), 2),
    
    n_trt_notreceived = sum(trt_nowpast7d == 0, na.rm = TRUE),
    pct_trt_notreceived = round(mean(trt_nowpast7d == 0, na.rm = TRUE), 2) # round(n_trt_notreceived/n_samples, 2)
    
  ) %>% 
  ungroup() %>% 
  select(pf_pcr_original_valid_factor, rdt_binary_factor, n_people, n_samples, pct_trt_missing, pct_trt_received, pct_trt_notreceived, everything())

# Get count for Sankey plot removing missing values.
trt_pcr_rdtnononpf_imp_2 <- drc_imp_long_nooriginal_passive_pf %>% 
  filter(!is.na(pf_pcr_original_valid_factor) & !is.na(rdt_binary_factor) & !is.na(trt_nowpast7d_factor)) %>% 
  count(pf_pcr_original_valid_factor, rdt_binary_factor, trt_nowpast7d_factor)
trt_pcr_rdtnononpf_2

trt_pcr_rdtnononpf_imp_2 <- trt_pcr_rdtnononpf_imp_2 %>%
  mutate(alluvium_id = paste0(pf_pcr_original_valid_factor, "_", 
                              rdt_binary_factor, "_", 
                              trt_nowpast7d_factor))

# Convert to long format.
trt_pcr_rdtnononpf_imp_2_long <- trt_pcr_rdtnononpf_imp_2 %>%
  pivot_longer(cols = c(pf_pcr_original_valid_factor, rdt_binary_factor, 
                        trt_nowpast7d_factor),
               names_to = "stage", values_to = "category")

# Define order for x-axis (stages).
trt_pcr_rdtnononpf_imp_2_long$stage <- factor(trt_pcr_rdtnononpf_imp_2_long$stage, 
                                          levels = c("pf_pcr_original_valid_factor", "rdt_binary_factor", 
                                                     "trt_nowpast7d_factor"),
                                          labels = c("P. falciparum qPCR", "P. falciparum RDT", "Treatment"))

# Sankey plot
sankeyplot_pfpcrrdttrt_nononpf_imp_noyaxis <- ggplot(trt_pcr_rdtnononpf_imp_2_long, aes(x = stage, stratum = category, alluvium = alluvium_id, y = n)) +
  geom_flow(stat = "alluvium", aes(fill = alluvium_id), alpha = 0.6, curve_type = "sigmoid") +  # Smooth curved flow
  geom_stratum(fill = "gray80", color = "black", size = 0.5) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), 
            size = 4,  angle = 90) +
  theme_classic() +
  # scale_y_continuous(limits = c(0, 7000), breaks = seq(0, 7000, by = 1000)) +
  scale_x_discrete(expand = c(0.1, 0.1)) +  # Ensures proper spacing
  # scale_fill_manual(values = palette_archambault) +
  scale_fill_viridis_d(option = "plasma", guide = "none") +  # Better color scheme
  labs(
    # title = "Sankey diagram of P. falciparum diagnosis and treatment",
    x = "", 
    y = "") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )
sankeyplot_pfpcrrdttrt_nononpf_imp_noyaxis
ggsave(paste0("../Output/new_aim1/Figures/sankeyplot_pfpcrrdttrt_nononpf_imp_noyaxis_",current_date,".png"),
       sankeyplot_pfpcrrdttrt_nononpf_imp_noyaxis)



sankeyplot_pfpcrrdttrt_nononpf_comparison <- ggarrange(sankeyplot_pfpcrrdttrt_nononpf_noyaxis,
                                                       sankeyplot_pfpcrrdttrt_nononpf_imp_noyaxis)
sankeyplot_pfpcrrdttrt_nononpf_comparison
  # Plot on left is original dataset










# For the models ----------------------------------------------------------
# Clean up.
rm(trt_rdt, trt_rdt_by_imp, trt_rdt_pooled, trt_pfrdt, trt_pfrdt_by_imp, trt_pfrdt_pooled,
   drc_imp_long_nooriginal, drc_imp_long_nooriginal_passive, 
   drc_imp_long_original, drc_passive,
   drc_imp_long)

# Get number of imputations.
m <- drc_imp$m

# Create a list of imputed datasets.
imp_list <- lapply(1:m, function(i) complete(drc_imp, i))










# Correlates of over-treatment ---------------------------------------------
# Over-treatment vs proper treatment
##### Sex #####
models_trt_overproper_sex <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & 
             (rdt_binary == 0 | rdt_done_2_factor == "No")
           )
  
  geeglm(
    trt_nowpast7d ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_sex <- lapply(models_trt_overproper_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_sex <- bind_rows(results_trt_overproper_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_sex <- all_results_trt_overproper_sex %>%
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
pooled_results_trt_overproper_sex


# More efficient way discovered on August 12th, 2025 -same results (but I had already coded the models)
gee_fits <- map(imp_list, ~.x %>%
                  filter(study_arm == "Clinic visits" & 
                           (rdt_binary == 0 | rdt_done_2_factor == "No")
                  ) %>%
                  geeglm(trt_nowpast7d ~ sex_ls_verified_3_factor, 
                         family = binomial(link = "identity"), 
                         id = participant_id_all_verified_2, 
                         corstr = "exchangeable",
                         data = .)
)
betas <- map(gee_fits, coef)
vars <- map(gee_fits, vcov)
pooled <- MIcombine(betas, vars)
summary(pooled)




##### Age group #####
models_trt_overproper_agegroup <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_agegroup <- lapply(models_trt_overproper_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_agegroup <- bind_rows(results_trt_overproper_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_agegroup <- all_results_trt_overproper_agegroup %>%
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
pooled_results_trt_overproper_agegroup



##### SES #####
models_trt_overproper_ses_3levels <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ as.character(ses_3levels_factor),
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_ses_3levels <- lapply(models_trt_overproper_ses_3levels, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_ses_3levels <- bind_rows(results_trt_overproper_ses_3levels, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_ses_3levels <- all_results_trt_overproper_ses_3levels %>%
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
pooled_results_trt_overproper_ses_3levels



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Health area #####
models_trt_overproper_healtharea <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_healtharea <- lapply(models_trt_overproper_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_healtharea <- bind_rows(results_trt_overproper_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_healtharea <- all_results_trt_overproper_healtharea %>%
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
pooled_results_trt_overproper_healtharea



##### Urbanicity #####
models_trt_overproper_urban <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_urban <- lapply(models_trt_overproper_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_urban <- bind_rows(results_trt_overproper_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_urban <- all_results_trt_overproper_urban %>%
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
pooled_results_trt_overproper_urban



##### Season #####
models_trt_overproper_season <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ season_month,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_season <- lapply(models_trt_overproper_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_season <- bind_rows(results_trt_overproper_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_season <- all_results_trt_overproper_season %>%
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
pooled_results_trt_overproper_season



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### COVID #####
models_trt_overproper_covid <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_covid <- lapply(models_trt_overproper_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_covid <- bind_rows(results_trt_overproper_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_covid <- all_results_trt_overproper_covid %>%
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
pooled_results_trt_overproper_covid



##### Fever now #####
models_trt_overproper_fever <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_fever <- lapply(models_trt_overproper_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_fever <- bind_rows(results_trt_overproper_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_fever <- all_results_trt_overproper_fever %>%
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
pooled_results_trt_overproper_fever



##### Treatment in past month #####
models_trt_overproper_trtprior30d <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & 
             (rdt_binary == 0 | rdt_done_2_factor == "No") & 
             visit_within_30d == 1
           )
  
  geeglm(
    trt_nowpast7d ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_trtprior30d <- lapply(models_trt_overproper_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_trtprior30d <- bind_rows(results_trt_overproper_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_trtprior30d <- all_results_trt_overproper_trtprior30d %>%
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
pooled_results_trt_overproper_trtprior30d



##### Previous clinic treatment (yes/no) #####
models_trt_overproper_priorclinictrt <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 0 | rdt_done_2_factor == "No"))
  
  geeglm(
    trt_nowpast7d ~ trt_prior_clinic_binary_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_overproper_priorclinictrt <- lapply(models_trt_overproper_priorclinictrt, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_overproper_priorclinictrt <- bind_rows(results_trt_overproper_priorclinictrt, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_overproper_priorclinictrt <- all_results_trt_overproper_priorclinictrt %>%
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
pooled_results_trt_overproper_priorclinictrt

rm(list = ls(pattern = "^(models_|results_|all_results_)"))










# Correlates of under-treatment ---------------------------------------------
# Under-treatment vs proper treatment
##### Sex #####
models_trt_underproper_sex <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & 
             (rdt_binary == 1)
    ) 
  
  geeglm(
    trt_nowpast7d_1asref ~ sex_ls_verified_3_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_sex <- lapply(models_trt_underproper_sex, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_sex <- bind_rows(results_trt_underproper_sex, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_sex <- all_results_trt_underproper_sex %>%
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
pooled_results_trt_underproper_sex



##### Age group #####
models_trt_underproper_agegroup <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ agegroup_2,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_agegroup <- lapply(models_trt_underproper_agegroup, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_agegroup <- bind_rows(results_trt_underproper_agegroup, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_agegroup <- all_results_trt_underproper_agegroup %>%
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
pooled_results_trt_underproper_agegroup



##### SES #####
models_trt_underproper_ses_3levels <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ as.character(ses_3levels_factor),
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_ses_3levels <- lapply(models_trt_underproper_ses_3levels, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_ses_3levels <- bind_rows(results_trt_underproper_ses_3levels, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_ses_3levels <- all_results_trt_underproper_ses_3levels %>%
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
pooled_results_trt_underproper_ses_3levels



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Health area #####
models_trt_underproper_healtharea <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ health_area_2,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_healtharea <- lapply(models_trt_underproper_healtharea, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_healtharea <- bind_rows(results_trt_underproper_healtharea, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_healtharea <- all_results_trt_underproper_healtharea %>%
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
pooled_results_trt_underproper_healtharea



##### Urbanicity #####
models_trt_underproper_urban <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ urban_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_urban <- lapply(models_trt_underproper_urban, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_urban <- bind_rows(results_trt_underproper_urban, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_urban <- all_results_trt_underproper_urban %>%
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
pooled_results_trt_underproper_urban



##### Season #####
models_trt_underproper_season <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ season_month,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_season <- lapply(models_trt_underproper_season, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_season <- bind_rows(results_trt_underproper_season, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_season <- all_results_trt_underproper_season %>%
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
pooled_results_trt_underproper_season



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### COVID #####
models_trt_underproper_covid <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ covid_pandemic_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_covid <- lapply(models_trt_underproper_covid, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_covid <- bind_rows(results_trt_underproper_covid, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_covid <- all_results_trt_underproper_covid %>%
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
pooled_results_trt_underproper_covid




##### Fever now #####
models_trt_underproper_fever <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ fever_nowpast7d_2_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_fever <- lapply(models_trt_underproper_fever, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_fever <- bind_rows(results_trt_underproper_fever, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_fever <- all_results_trt_underproper_fever %>%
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
pooled_results_trt_underproper_fever





##### Treatment in past month #####
models_trt_underproper_trtprior30d <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & 
             (rdt_binary == 1) & 
             visit_within_30d == 1
    )
  
  geeglm(
    trt_nowpast7d_1asref ~ trt_within_30d_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_trtprior30d <- lapply(models_trt_underproper_trtprior30d, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_trtprior30d <- bind_rows(results_trt_underproper_trtprior30d, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_trtprior30d <- all_results_trt_underproper_trtprior30d %>%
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
pooled_results_trt_underproper_trtprior30d



##### Previous clinic treatment (yes/no) #####
models_trt_underproper_priorclinictrt <- lapply(imp_list, function(data_i) {
  data_clinic <- data_i %>% 
    filter(study_arm == "Clinic visits" & (rdt_binary == 1))
  
  geeglm(
    trt_nowpast7d_1asref ~ trt_prior_clinic_binary_factor,
    family = binomial(link = "identity"),
    id = data_clinic$participant_id_all_verified_2,
    data = data_clinic,
    corstr = "exchangeable"
  )
})
results_trt_underproper_priorclinictrt <- lapply(models_trt_underproper_priorclinictrt, function(model) {
  tidy(model)[, c("term", "estimate", "std.error")]
})
all_results_trt_underproper_priorclinictrt <- bind_rows(results_trt_underproper_priorclinictrt, .id = "imp")

# Pooling estimates, SEs, CIs, and p-values
pooled_results_trt_underproper_priorclinictrt <- all_results_trt_underproper_priorclinictrt %>%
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
pooled_results_trt_underproper_priorclinictrt

rm(list = ls(pattern = "^(models_|results_|all_results_)"))









# Forest plots ------------------------------------------------------------
variable_level_cleaned_list <- c("COVID vs. pre-COVID",
                                 
                                  "Rainy vs. Dry season",
                                 
                                  "Urban vs. Peri-urban/Rural",
                                 
                                  "Urban vs. Rural", 
                                 "Peri-urban vs. Rural",
                                   
                                 "Prior vs. no prior clinic treatment",
                                 
                                 "Any vs. no treatment in past month",
                                 
                                  "Symptomatic vs. Asymptomatic",
                                   
                                 "Richer/Richest vs. Poorer/Poorest", "Middle vs. Poorer/Poorest",
                                 
                                  "15+ y/o vs. Under 5", 
                                 "5-14 y/o vs. Under 5",
                                   
                                  "Female vs. Male")





##### Over-treatment #####
# Combine the model results of interest
prevdiff_pooled_results_trt_overproper <- bind_rows(pooled_results_trt_overproper_sex, pooled_results_trt_overproper_agegroup, pooled_results_trt_overproper_ses_3levels,
                                                    pooled_results_trt_overproper_fever,
                                                    pooled_results_trt_overproper_priorclinictrt,
                                                    pooled_results_trt_overproper_trtprior30d,
                                                    pooled_results_trt_overproper_healtharea, pooled_results_trt_overproper_urban,
                                                    pooled_results_trt_overproper_season, 
                                                    pooled_results_trt_overproper_covid
                                                   ) 
prevdiff_pooled_results_trt_overproper_cleaned <- prevdiff_pooled_results_trt_overproper %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "age_years_overall_dividedby10" ~ "Age (years/10)",
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "as.character(ses_3levels_factor)Poorest/Poorer" ~ "Middle vs. Poorer/Poorest",
      term == "as.character(ses_3levels_factor)Richer/Richest" ~ "Richer/Richest vs. Poorer/Poorest",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",
      
      term == "health_area_2Kimpoko (peri-urban)" ~ "Peri-urban vs. Rural",
      term == "health_area_2Voix du Peuple (urban)" ~ "Urban vs. Rural",
      
      term == "urban_factorYes" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",

      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "trt_prior_clinic_binary_factorYes" ~ "Prior vs. no prior clinic treatment",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month"
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                 levels = variable_level_cleaned_list),
    
    outcome = "Over-treatment vs. proper treatment"
  )

# Generate the forest plot.
prevdiff_pooled_results_trt_overproper_forestplot <- ggplot(prevdiff_pooled_results_trt_overproper_cleaned, 
                                                 aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of over-treatment"
  )
prevdiff_pooled_results_trt_overproper_forestplot
ggsave(paste0("../Output/new_aim1/Figures/prevdiff_pooled_results_trt_overproper_forestplot_",current_date,".png"),
       prevdiff_pooled_results_trt_overproper_forestplot)





##### Under-treatment #####
# Combine the model results of interest
prevdiff_pooled_results_trt_underproper <- bind_rows(pooled_results_trt_underproper_sex, pooled_results_trt_underproper_agegroup, pooled_results_trt_underproper_ses_3levels,
                                                   # pooled_results_trt_underproper_agriculture_cat,
                                                    pooled_results_trt_underproper_fever,
                                                    pooled_results_trt_underproper_priorclinictrt,
                                                    pooled_results_trt_underproper_trtprior30d,
                                                    # pooled_results_trt_underproper_site,
                                                    pooled_results_trt_underproper_healtharea, pooled_results_trt_underproper_urban,
                                                    pooled_results_trt_underproper_season, 
                                                    pooled_results_trt_underproper_covid,
                                                   # pooled_results_trt_underproper_phase
                                                   ) 
prevdiff_pooled_results_trt_underproper_cleaned <- prevdiff_pooled_results_trt_underproper %>% 
  filter(term != "(Intercept)") %>% 
  mutate(
    variable_level_cleaned = case_when(
      term == "sex_ls_verified_3_factorFemale" ~ "Female vs. Male",
      
      term == "age_years_overall_dividedby10" ~ "Age (years/10)",
      term == "agegroup_25-14" ~ "5-14 y/o vs. Under 5",
      term == "agegroup_215+" ~ "15+ y/o vs. Under 5",
      
      term == "as.character(ses_3levels_factor)Poorest/Poorer" ~ "Middle vs. Poorer/Poorest",
      term == "as.character(ses_3levels_factor)Richer/Richest" ~ "Richer/Richest vs. Poorer/Poorest",
      
      term == "fever_nowpast7d_2_factorYes" ~ "Symptomatic vs. Asymptomatic",
      
      term == "health_area_2Kimpoko (peri-urban)" ~ "Peri-urban vs. Rural",
      term == "health_area_2Voix du Peuple (urban)" ~ "Urban vs. Rural",
      
      term == "urban_factorYes" ~ "Urban vs. Peri-urban/Rural",
      
      term == "season_monthRainy season" ~ "Rainy vs. Dry season",
      
      term == "health_area_2Peri-urban" ~ "Peri-urban vs. Rural",
      term == "health_area_2Urban" ~ "Urban vs. Rural",
      
      term == "urban_factorUrban" ~ "Urban vs. Peri-urban/Rural",
      
      term == "covid_pandemic_factorCOVID/post" ~ "COVID vs. pre-COVID",
      
      term == "trt_prior_clinic_binary_factorYes" ~ "Prior vs. no prior clinic treatment",
      
      term == "trt_within_30d_factorYes" ~ "Any vs. no treatment in past month"
      
    ),
    variable_level_cleaned_factor = factor(variable_level_cleaned,
                                 levels = variable_level_cleaned_list),
    
    outcome = "Under-treatment vs. proper treatment"
    
  )

# Generate the forest plot.
prevdiff_pooled_results_trt_underproper_forestplot <- ggplot(prevdiff_pooled_results_trt_underproper_cleaned, 
                                                            aes(x = qbar, y = variable_level_cleaned_factor)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Prevalence difference (95% CI)",
    y = "Correlates of over-treatment"
  )
prevdiff_pooled_results_trt_underproper_forestplot
ggsave(paste0("../Output/new_aim1/Figures/prevdiff_pooled_results_trt_underproper_forestplot_",current_date,".png"),
       prevdiff_pooled_results_trt_underproper_forestplot)





##### Over- and under-treatment #####
#####* Over/proper and under/proper (Figure S4) #####
trt_overproper_underproper_combined_prevdiff_results_pooled <- bind_rows(prevdiff_pooled_results_trt_overproper_cleaned, prevdiff_pooled_results_trt_underproper_cleaned)
trt_overproper_underproper_combined_prevdiff_results_pooled <- trt_overproper_underproper_combined_prevdiff_results_pooled %>% 
  mutate(
    outcome_group = factor(outcome,
                           levels = c("Over-treatment vs. proper treatment", "Under-treatment  vs. proper treatment"))
  )
write_csv(trt_overproper_underproper_combined_prevdiff_results_pooled, 
          paste0("../Output/new_aim1/Tables/trt_overproper_underproper_combined_prevdiff_results_pooled_",current_date,".csv")
          )

trt_overproper_underproper_combined_prevdiff_results_pooled_forestplot <- ggplot(trt_overproper_underproper_combined_prevdiff_results_pooled, 
                                                                        aes(x = qbar, y = variable_level_cleaned_factor, color = outcome)) +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), position = position_dodge(width = 0.5), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_color_manual(values = palette_archambault, guide = guide_legend(reverse = TRUE)) +
  # scale_color_manual(values = palette_archambault) +
  scale_x_continuous(
    breaks = seq(-0.4, 0.6, by = 0.05)  
  ) +
  labs(
    x = "Prevalence difference (95% CI)",
    y = NULL,
    color = "Outcome"
  ) +
  theme_classic(base_size = 15) +
  theme(legend.position = "bottom")
trt_overproper_underproper_combined_prevdiff_results_pooled_forestplot
ggsave(paste0("../Output/new_aim1/Figures/trt_overproper_underproper_combined_prevdiff_results_pooled_forestplot_",current_date,".png"),
       trt_overproper_underproper_combined_prevdiff_results_pooled_forestplot,
       width = 12, height = 8, dpi = 300)

# rm(list = ls(pattern = "^(pooled_|prevdiff)"))










# RDT/treatment/fever -----------------------------------------------------
##### Weights #####
# Function to calculate weights for a single imputed dataset
  # A directed acyclic graph (DAG) was used to identify the minimally sufficient adjustment set. 
  # Baseline correlates of loss to follow-up were hypothesized to be sex, age, wealth, health area, and time (since first visit; COVID).
calc_weights <- function(data) {
  # IPCW numerator
  model_ipcw_num <- glm(uncensored_study_visit ~ 1, family = "binomial", data = data)
  data$ipcw_num_prob <- predict(model_ipcw_num, type = "response")
  
  # IPCW denominator
  data$ses_3levels_factor <- factor(data$ses_3levels_factor, ordered = FALSE)
  model_ipcw_deno <- glm(uncensored_study_visit ~ sex_ls_verified_3_factor + agegroup_base_2 + ses_3levels_factor + health_area_2 + 
                           time_since_first_visit_all_months + covid_pandemic_factor, 
                         family = "binomial", data = data)
  data$ipcw_deno_prob <- predict(model_ipcw_deno, type = "response")
  
  # IPCW cumulative probabilities and weights (stabilized)
  data <- data %>%
    group_by(participant_id_all_verified_2) %>%
    arrange(date_visit_8) %>% 
    mutate(
      ipcw_deno_prob_cumulative = cumprod(ipcw_deno_prob),
      ipcw_weights_stab_0 = ipcw_num_prob / ipcw_deno_prob_cumulative,
      ipcw_weights_stab = lag(ipcw_weights_stab_0, default = 1)
    ) %>%
    ungroup()
  
  # IPCW truncated at 2.5th and 97.5th percentiles
  ipcw_weights_stab_lower <- quantile(data$ipcw_weights_stab, 0.025, na.rm = TRUE)
  ipcw_weights_stab_upper <- quantile(data$ipcw_weights_stab, 0.975, na.rm = TRUE)
  data$ipcw_weights_stab_trunc <- pmin(pmax(data$ipcw_weights_stab, ipcw_weights_stab_lower), ipcw_weights_stab_upper)
  
  
  
  # IPTW numerator
  trt_rdt_iptw_num <- glm(rdt_binary_factor ~ 1, family = "binomial", data = data)
  data$trt_rdt_iptw_num_prob = predict(trt_rdt_iptw_num, type = "response")
  
  # IPTW denominator
  trt_rdt_iptw_deno <- glm(rdt_binary_factor ~ sex_ls_verified_3_factor + agegroup_base_2 + ses_3levels_factor +
                             health_area_2 + pf_pcr_original_valid_factor +
                             prior_pf_pcr_pos_30d_factor + trt_anyact_within_30d_factor +
                             number_rdt_malariapast6m_todate_all + trt_prior_clinic_binary_factor,
                           family = "binomial", data = data)
  data$trt_rdt_iptw_deno_prob = predict(trt_rdt_iptw_deno, type = "response")
  
  # IPTW stabilized weights
  data <- data %>%
    mutate(
      trt_rdt_iptw_weights_stab = case_when(
        rdt_binary == 1 ~ trt_rdt_iptw_num_prob / trt_rdt_iptw_deno_prob,
        rdt_binary == 0 ~ (1 - trt_rdt_iptw_num_prob) / (1 - trt_rdt_iptw_deno_prob)
      )
    )
  
  # IPTW truncated at 2.5th and 97.5th percentiles
  trt_rdt_iptw_weights_stab_lower <- quantile(data$trt_rdt_iptw_weights_stab, 0.025, na.rm = TRUE)
  trt_rdt_iptw_weights_stab_upper <- quantile(data$trt_rdt_iptw_weights_stab, 0.975, na.rm = TRUE)
  data$trt_rdt_iptw_weights_stab_trunc <- pmin(pmax(data$trt_rdt_iptw_weights_stab, trt_rdt_iptw_weights_stab_lower), trt_rdt_iptw_weights_stab_upper)
  
  
  
  # Final combined weights (IPCW and IPTW)
  data <- data %>%
    mutate(
      trt_rdt_iptw_ipcw_weights_stab = trt_rdt_iptw_weights_stab * ipcw_weights_stab,
      trt_rdt_iptw_ipcw_weights_stab_trunc = trt_rdt_iptw_weights_stab_trunc * ipcw_weights_stab_trunc
    )
  
  
  
  # Data with weights
  data
}


# Apply to each imputed dataset and bind results.
imp_list_clinic <- map(imp_list, ~ filter(.x, study_arm == "Clinic visits"))
imputed_weighted <- imap(imp_list_clinic, ~mutate(calc_weights(.x), .imp = .y)) 


# Combine into one long data frame for later analysis.
mi_weights_long <- bind_rows(imputed_weighted)

summary(mi_weights_long$ipcw_weights_stab)
summary(mi_weights_long$ipcw_weights_stab_trunc)

summary(mi_weights_long$trt_rdt_iptw_weights_stab)
summary(mi_weights_long$trt_rdt_iptw_weights_stab_trunc)

summary(mi_weights_long$trt_rdt_iptw_ipcw_weights_stab)
summary(mi_weights_long$trt_rdt_iptw_ipcw_weights_stab_trunc)





##### Models #####
#####* Crude #####
#####** Overall #####
models_trt_rdt_crude_diff <- map(imp_list_clinic, ~.x %>%
                                     geeglm(trt_nowpast7d ~ rdt_binary_factor, 
                                            family = binomial(link = "identity"), 
                                            id = participant_id_all_verified_2, 
                                            corstr = "exchangeable",
                                            data = .)
)
betas <- map(models_trt_rdt_crude_diff, coef)
vars <- map(models_trt_rdt_crude_diff, vcov)
pooled_results_trt_rdt_crude_diff <- MIcombine(betas, vars)
summary(pooled_results_trt_rdt_crude_diff)



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
#####** By fever ##### 
models_trt_rdt_crude_fever_diff <- map(imp_list_clinic, ~.x %>%
                                     geeglm(trt_nowpast7d ~ rdt_binary_factor*fever_nowpast7d_2_factor, 
                                            family = binomial(link = "identity"), 
                                            id = participant_id_all_verified_2, 
                                            corstr = "exchangeable",
                                            data = .)
)
betas <- map(models_trt_rdt_crude_fever_diff, coef)
vars <- map(models_trt_rdt_crude_fever_diff, vcov)
pooled_results_trt_rdt_crude_fever_diff <- MIcombine(betas, vars)
summary(pooled_results_trt_rdt_crude_fever_diff)


# Proportion difference when fever = No
coef_nf <- pooled_results_trt_rdt_crude_fever_diff$coefficients[2]
se_nf <- sqrt(pooled_results_trt_rdt_crude_fever_diff$variance[2,2])
ci_nf <- coef_nf + c(-1.96, 1.96) * se_nf

pooled_results_trt_rdt_crude_fever_no_fever_diff <- data.frame(
  coefficient = round(coef_nf, 3),
  ci_lower = round(ci_nf[1], 3),
  ci_upper = round(ci_nf[2], 3)
)

# Proportion difference when fever = Yes
coef_wf <- pooled_results_trt_rdt_crude_fever_diff$coefficients[2] + pooled_results_trt_rdt_crude_fever_diff$coefficients[4]
se_wf <- sqrt(pooled_results_trt_rdt_crude_fever_diff$variance[2,2] + pooled_results_trt_rdt_crude_fever_diff$variance[4,4] + 2 * pooled_results_trt_rdt_crude_fever_diff$variance[2,4])
ci_wf <- coef_wf + c(-1.96, 1.96) * se_wf

pooled_results_trt_rdt_crude_fever_yes_fever_diff <- data.frame(
  coefficient = round(coef_wf, 3),
  ci_lower = round(ci_wf[1], 3),
  ci_upper = round(ci_wf[2], 3)
)

summary(pooled_results_trt_rdt_crude_fever_diff)
pooled_results_trt_rdt_crude_fever_no_fever_diff
pooled_results_trt_rdt_crude_fever_yes_fever_diff





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
#####* Weighted #####
# Split the long-format MI weights data into a list by imputation
imp_list_clinic_weighted <- split(mi_weights_long, mi_weights_long$.imp)

#####** Overall #####
models_trt_rdt_weighted_diff <- map(imp_list_clinic_weighted,
                                    ~ geeglm(trt_nowpast7d ~ rdt_binary_factor, 
                                             family = binomial(link = "identity"), 
                                             id = participant_id_all_verified_2, 
                                             corstr = "exchangeable",
                                             weights = trt_rdt_iptw_ipcw_weights_stab_trunc,
                                             data = .)
)
betas <- map(models_trt_rdt_weighted_diff, coef)
vars <- map(models_trt_rdt_weighted_diff, vcov)
pooled_results_trt_rdt_weighted_diff <- MIcombine(betas, vars)
summary(pooled_results_trt_rdt_weighted_diff)



rm(list = ls(pattern = "^(models_|results_|all_results_)"))
#####** By fever #####
models_trt_rdt_weighted_fever_diff <- map(imp_list_clinic_weighted, ~.x %>%
                                           geeglm(trt_nowpast7d ~ rdt_binary_factor*fever_nowpast7d_2_factor, 
                                                  family = binomial(link = "identity"), 
                                                  id = participant_id_all_verified_2, 
                                                  corstr = "exchangeable",
                                                  weights = trt_rdt_iptw_ipcw_weights_stab_trunc,
                                                  data = .)
)
betas <- map(models_trt_rdt_weighted_fever_diff, coef)
vars <- map(models_trt_rdt_weighted_fever_diff, vcov)
pooled_results_trt_rdt_weighted_fever_diff <- MIcombine(betas, vars)
summary(pooled_results_trt_rdt_weighted_fever_diff)

# Proportion difference when fever = No
coef_nf <- pooled_results_trt_rdt_weighted_fever_diff$coefficients[2]
se_nf <- sqrt(pooled_results_trt_rdt_weighted_fever_diff$variance[2,2])
ci_nf <- coef_nf + c(-1.96, 1.96) * se_nf

pooled_results_trt_rdt_weighted_fever_no_fever_diff <- data.frame(
  coefficient = round(coef_nf, 3),
  ci_lower = round(ci_nf[1], 3),
  ci_upper = round(ci_nf[2], 3)
)

# Proportion difference when fever = Yes
coef_wf <- pooled_results_trt_rdt_weighted_fever_diff$coefficients[2] + pooled_results_trt_rdt_weighted_fever_diff$coefficients[4]
se_wf <- sqrt(pooled_results_trt_rdt_weighted_fever_diff$variance[2,2] + pooled_results_trt_rdt_weighted_fever_diff$variance[4,4] + 2 * pooled_results_trt_rdt_weighted_fever_diff$variance[2,4])
ci_wf <- coef_wf + c(-1.96, 1.96) * se_wf

pooled_results_trt_rdt_weighted_fever_yes_fever_diff <- data.frame(
  coefficient = round(coef_wf, 3),
  ci_lower = round(ci_wf[1], 3),
  ci_upper = round(ci_wf[2], 3)
)

summary(pooled_results_trt_rdt_weighted_fever_diff)
pooled_results_trt_rdt_weighted_fever_no_fever_diff
pooled_results_trt_rdt_weighted_fever_yes_fever_diff


rm(list = ls(pattern = "^(models_|results_|all_results_|betas|vars)"))
# All results
summary(pooled_results_trt_rdt_crude_diff)
summary(pooled_results_trt_rdt_weighted_diff)

pooled_results_trt_rdt_crude_fever_no_fever_diff
pooled_results_trt_rdt_weighted_fever_no_fever_diff

pooled_results_trt_rdt_crude_fever_yes_fever_diff
pooled_results_trt_rdt_weighted_fever_yes_fever_diff





rm(list = ls(pattern = "^(models_|results_|all_results_)"))
##### Bootstrap #####
options(future.globals.maxSize = 2 * 1024^3)
# Use all but one core
plan(multisession, workers = parallel::detectCores() - 1)

set.seed(5)

# Number of bootstrap iterations
n_boot <- 1000
M <- length(imp_list_clinic_weighted)

# Precompute: store row indices by cluster for each imputed dataset
cluster_indices <- lapply(imp_list_clinic_weighted, function(data) {
  split(seq_len(nrow(data)), data$participant_id_all_verified_2)
})

bootstrap_function <- function(dummy) {
  
  # 1. Bootstrap each imputed dataset by cluster
  boot_imps <- vector("list", M)
  for (m in seq_len(M)) {
    ids <- names(cluster_indices[[m]])
    sampled_ids <- sample(ids, length(ids), replace = TRUE)
    boot_rows <- unlist(cluster_indices[[m]][sampled_ids], use.names = FALSE)
    boot_imps[[m]] <- imp_list_clinic_weighted[[m]][boot_rows, ]
  }
  
  # 2. Fit overall model
  betas_overall <- vector("list", M)
  vars_overall <- vector("list", M)
  for (m in seq_len(M)) {
    fit <- geeglm(
      trt_nowpast7d ~ rdt_binary_factor, 
      family = binomial(link = "identity"),
      id = participant_id_all_verified_2, 
      corstr = "exchangeable",
      weights = trt_rdt_iptw_ipcw_weights_stab,
      data = boot_imps[[m]]
    )
    betas_overall[[m]] <- coef(fit)
    vars_overall[[m]]  <- vcov(fit)
  }
  pooled_overall <- MIcombine(betas_overall, vars_overall)
  
  # 3. Fit stratified model
  betas_strat <- vector("list", M)
  vars_strat <- vector("list", M)
  for (m in seq_len(M)) {
    fit <- geeglm(
      trt_nowpast7d ~ rdt_binary_factor * fever_nowpast7d_2_factor, 
      family = binomial(link = "identity"),
      id = participant_id_all_verified_2, 
      corstr = "exchangeable",
      weights = trt_rdt_iptw_ipcw_weights_stab,
      data = boot_imps[[m]]
    )
    betas_strat[[m]] <- coef(fit)
    vars_strat[[m]]  <- vcov(fit)
  }
  pooled_strat <- MIcombine(betas_strat, vars_strat)
  
  # Return coefficients
  c(
    overall_intercept  = coef(pooled_overall)[1],
    overall_rdt        = coef(pooled_overall)[2],
    strat_intercept    = coef(pooled_strat)[1],
    strat_rdt          = coef(pooled_strat)[2],
    strat_fever        = coef(pooled_strat)[3],
    strat_interaction  = coef(pooled_strat)[4]
  )
}

# Run in parallel
coef_boot <- future_lapply(1:n_boot, bootstrap_function)
coef_boot <- do.call(rbind, coef_boot)

# Summary: mean, SE, 95% CI
boot_summary <- apply(coef_boot, 2, function(x) {
  c(
    mean = mean(x, na.rm = TRUE),
    se   = sd(x, na.rm = TRUE),
    lci  = quantile(x, 0.025, na.rm = TRUE),
    uci  = quantile(x, 0.975, na.rm = TRUE),
    pval = 2 * min(mean(x <= 0), mean(x >= 0)) # bootstrap p-value
  )
})

print(round(boot_summary, 4))

# Stratified prevalence differences (marginal effects)
coef_boot_df <- as.data.frame(coef_boot)

boot_fever_no  <- coef_boot_df$strat_rdt
boot_fever_yes <- coef_boot_df$strat_rdt + coef_boot_df$strat_interaction

summary_fever_no <- c(
  mean = mean(boot_fever_no, na.rm = TRUE),
  se   = sd(boot_fever_no, na.rm = TRUE),
  lci  = quantile(boot_fever_no, 0.025, na.rm = TRUE),
  uci  = quantile(boot_fever_no, 0.975, na.rm = TRUE),
  pval = 2 * min(mean(boot_fever_no <= 0), mean(boot_fever_no >= 0))
)

summary_fever_yes <- c(
  mean = mean(boot_fever_yes, na.rm = TRUE),
  se   = sd(boot_fever_yes, na.rm = TRUE),
  lci  = quantile(boot_fever_yes, 0.025, na.rm = TRUE),
  uci  = quantile(boot_fever_yes, 0.975, na.rm = TRUE),
  pval = 2 * min(mean(boot_fever_yes <= 0), mean(boot_fever_yes >= 0))
)

print(round(summary_fever_no, 4))
print(round(summary_fever_yes, 4))






# Disclaimer -Some help from ChatGPT and GitHub Copilot