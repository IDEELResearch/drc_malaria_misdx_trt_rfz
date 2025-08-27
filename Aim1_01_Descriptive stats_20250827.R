# Description -------------------------------------------------------------
# Ruthly François-Zafka
# Last updated on August 27th, 2025
# Falciparum malaria misdiagnosis and inappropriate treatment in the DRC
  # Population stats 
  # Baseline characteristics (observed and imputed data)










# Libraries ---------------------------------------------------------------
library(tidyverse)
library(table1)
library(tableone)
library(crosstable)

library(gtsummary)
library(flextable)

library(mice)










# Current date ------------------------------------------------------------
current_date <- format(Sys.Date(), "%Y-%m-%d")










# Datasets ---------------------------------------------------------------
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










# Study stats ---------------------------------------------------------------------
# Only using the original dataset of attended visits
# Follow-up range
followup_range <- drc %>% 
  group_by(followup_all_2) %>% 
  arrange(date_visit_8) %>% 
  summarize(
    first_date = min(date_visit_8, na.rm = TRUE),
    last_date = max(date_visit_8, na.rm = TRUE)
  ) %>% 
  ungroup()
followup_range



# Number of participants overall
drc %>% 
  summarize(
    n_people = n_distinct(participant_id_all_verified_2)
  )



# Number of participants in each phase
studyphase_obs_people <- drc %>% 
  group_by(study_phase) %>% 
  summarize(
    n_observations = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()
studyphase_obs_people



# Number of participants in both phases
people_across_phase <- drc %>% 
  group_by(n_phase_2) %>% 
  summarize(
    n_observations = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()
people_across_phase



# Number of participants enrolled only in Phase 1, only Phase 2, or both
drc %>% 
  group_by(enrollment_phase_2, n_phase_2) %>% 
  summarize(
    n_samples = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()


drc %>% 
  group_by(enrollment_phase_2, n_phase_2, enrollment_period_5) %>% 
  summarize(
    n_samples = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()



# Number of participants who had at least 1 clinic visit
studyarm_obs_people <- drc %>% 
  group_by(study_arm) %>% 
  summarize(
    n_observations = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()
studyarm_obs_people



# Number of visits per participant
summary(drc$n_visits_2)



# Retention over the study period and by enrollment period 
retention <- drc %>% 
  group_by(followup_all_2, enrollment_period_5) %>% 
  summarize(
    n_people = n_distinct(participant_id_phase_verified_2)
  ) %>% 
  ungroup()

retention_2 <- drc %>% 
  group_by(followup_all_2, enrollment_phase_2) %>% 
  summarize(
    n_people = n_distinct(participant_id_phase_verified_2)
  ) %>% 
  ungroup()



# Number of household visits completed by participants
drc_active <- drc %>% 
  filter(followup_all_2 != "VNP")
drc_active_phase1 <- drc_active %>% 
  filter(study_phase == "Phase 1")
drc_active_phase2 <- drc_active %>% 
  filter(study_phase == "Phase 2")

drc_active_phase1 <- drc_active_phase1 %>% 
  group_by(participant_id_all_verified_2) %>% 
  mutate(
    n_visits_active = n()
  ) %>% 
  ungroup()
drc_active_phase1 %>% 
  count(n_visits_active)
ltfu_phase1 <- drc_active_phase1 %>% 
  group_by(n_visits_active) %>% 
  summarize(
    n_observations = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()
ltfu_phase1 

drc_active_phase2 <- drc_active_phase2 %>% 
  group_by(participant_id_all_verified_2) %>% 
  mutate(
    n_visits_active = n()
  ) %>% 
  ungroup()
drc_active_phase2 %>% 
  count(n_visits_active)
ltfu_phase2 <- drc_active_phase2 %>% 
  group_by(n_visits_active) %>% 
  summarize(
    n_observations = n(),
    n_people = n_distinct(participant_id_all_verified_2)
  ) %>% 
  ungroup()
ltfu_phase2 



# Showing that no one was seen in the urban area at FU8
table(drc$site, drc$followup_all_2, useNA = 'ifany')










# Baseline characteristics ---------------------------------------------------------------------
##### Original dataset (Table 1) #####
# Dataset for enrollment (1 row per person)
drc_enrollment <- drc %>% 
  filter(followup_all_2 == "FU0" | 
           (followup_all_2 == "FU4" & enrollment_period_5 == "FU4") |
           (followup_all_2 == "FU5" & enrollment_period_5 == "FU5") 
  )
  # 2,269 as expected



# Table 1
table1_baselinechar_by_healtharea <- table1(~ sex_ls_verified_3_factor + age_base_years_overall_2 + agegroup_base_2 +
                                              education_4_factor + agriculture_cat_factor + agriculture_binary_factor + ses_factor + ses_3levels_factor +
                                              
                                              fever_nowpast7d_2_factor + 
                                              malaria_past6m_times_factor + malaria_past6m_factor +
                                              trt_past6m_binary_2_factor +
                                              
                                              pf_pcr_original_valid_factor + pf_rdt_binary_factor + pf_rdt_cat_factor + pf_rdt_correct_cat_original_valid_factor
                                              
                                            | health_area_2,
                                            data = drc_enrollment)
table1_baselinechar_by_healtharea


baselinechar_allvar <- c("sex_ls_verified_3_factor", "age_base_years_overall_2", "agegroup_base_2", "education_4_factor", 
                         "agriculture_cat_factor", "agriculture_binary_factor", "ses_factor", "ses_3levels_factor", "fever_nowpast7d_2_factor", 
                         "malaria_past6m_times_factor", "trt_past6m_binary_2_factor")
baselinechar_factorvar <- c("sex_ls_verified_3_factor", "agegroup_base_2", "education_4_factor", 
                            "agriculture_cat_factor", "agriculture_binary_factor", "ses_factor", "ses_3levels_factor", "fever_nowpast7d_2_factor", 
                            "malaria_past6m_times_factor", "trt_past6m_binary_2_factor")

tableone_baselinechar_by_healtharea <- CreateTableOne(vars = baselinechar_allvar, 
                                                      strata = "health_area_2", 
                                                      data = drc_enrollment, 
                                                      factorVars = baselinechar_factorvar, 
                                                      test = TRUE)
tableone_baselinechar_by_healtharea





##### Imputed dataset #####
# This is to ensure that we preserved more or less the proportions from the raw data before imputation.
# Dataset for enrollment (50 rows per person -1 row per imputation)
drc_enrollment_imp <- drc_imp_long_nooriginal %>% 
  filter(followup_all_2 == "FU0" | 
           (followup_all_2 == "FU4" & enrollment_period_5 == "FU4") |
           (followup_all_2 == "FU5" & enrollment_period_5 == "FU5") 
  )



# Table 
table1_baselinechar_by_healtharea <- drc_enrollment_imp %>%
  tbl_summary(
    by = health_area_2,  
    include = c(
      sex_ls_verified_3_factor, age_base_years_overall_2, agegroup_base_2,
      age_years_overall, agegroup_2, education_4_factor, employment_factor, agriculture_cat_factor,
      ses_factor, ses_3levels_factor,
      fever_nowpast7d_2_factor, 
      malaria_past6m_times_factor, trt_past6m_binary_2_factor, 
      pf_pcr_original_valid_factor, pf_parasitemia_original_valid_200_factor,
      pf_rdt_binary_factor, pf_rdt_cat_factor, pf_rdt_correct_cat_original_valid_factor, 
    ),
    missing = "no"
  ) %>%
  add_p() %>% 
  as_flex_table() 

table1_baselinechar_by_healtharea

save_as_docx(table1_baselinechar_by_healtharea, path = paste0("../Output/new_aim1/Tables/baseline_table1_by_healtharea_mi_",current_date,".docx"))
  # Everything looks good, i.e., frequencies mirror more or less the original dataset.


