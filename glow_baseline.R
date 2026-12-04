# Baseline assembly ----
# Combines fixed covariates and queries other measures using first biologic
# starting date as baseline (initiation) date

# To Do ----
# Patients - done
# Initial biologic - done
# Lifestyle -
# Comorbidities - focus on T2 and OCS-related for now
# Exacerbations - done
# LTOCS -
# Asthma control - done
# Spirometry - done
# Biomarkers - done
# Allergens -
# Medications -
# Eosinophilic grade -

# Combine datasets for querying
library(sjlabelled)

## Index dates ----
# Use first biologic initiation date (bx_initiation_date)
query_dates <- eligible

## Patients ----
bl_patients <- eligible |>
  select(patient_id, outcome, bx_initiation_date) |>
  # Restrict to eligible patients
  left_join(
    bind_rows(
      uk$uk_patients,
      ita$ita_patients,
      prt$prt_patients,
      njh$njh_patients,
      isar_patients
    ) |>
      sjlabelled::copy_labels(df_origin = ita$ita_patients),
    by = join_by(patient_id),
    relationship = "one-to-one"
  ) |>
  mutate(
    bx_initiation_age = structure(
      if_else(
        is.na(date_of_birth),
        round(
          age_first_visit +
            interval(first_visit_date, bx_initiation_date) / years(1),
          0
        ),
        floor(interval(date_of_birth, bx_initiation_date) / years(1))
      ),
      label = "Age At Biologic Initiation (Years)"
    ),
    bx_initiation_age_cat = structure(
      case_when(
        bx_initiation_age < 50 ~ "<50",
        bx_initiation_age < 60 ~ "50 – <60",
        bx_initiation_age < 70 ~ "60 – <70",
        TRUE ~ "≥70"
      ) |>
        factor(
          levels = c("<50", "50 – <60", "60 – <70", "≥70")
        ),
      label = "Age At Biologic Initiation (Years)"
    ),
    # Asthma duration looks a bit messy along with onset
    asthma_duration = structure(
      if_else(
        bx_initiation_age - asthma_onset >= -1,
        bx_initiation_age - asthma_onset,
        NA
      ),
      label = "Asthma duration, Years"
    ),
    asthma_duration_cat = structure(
      case_when(
        asthma_duration < 10 ~ "<10",
        asthma_duration < 25 ~ "10 – <25",
        asthma_duration >= 25 ~ "≥25",
        .default = NA
      ) |>
        factor(levels = c("<10", "10 – <25", "≥25")),
      label = "Asthma duration, Years"
    )
  )

## Initial biologic therapy ----
bl_biologic <- eligible |>
  select(
    patient_id,
    bx_initiation_date,
    bx_name_short = bx_name_short_1,
    bx_type = bx_type_1
  ) |>
  # get_dupes(patient_id) |> #--> Some duplicated values by date or diff names
  mutate(bx_initiation_year = year(bx_initiation_date))

## Lifestyle ----

## Comorbidities ----
left_join(
  comorbidities_labelled |>
    mutate(
      crs = structure(crs, label = "CRS (+/-NP)"),
      crswnp = structure(nasal_polyps, label = "CRSwNP"),
      ad = structure(eczema, label = "Eczema/Atopic dermatitis"),
      anxdep = structure(
        case_when(
          anxiety == "Ever" | depression == "Ever" ~ "Yes",
          anxiety == "Never" & depression == "Never" ~ "No",
          .default = NA
        ) |>
          factor(levels = c("Yes", "No")),
        label = "History of anxiety and/or depression"
      )
    ) |>
    filter(str_detect(visit_id, "baseline")) |>
    select(
      patient_id,
      allergic_rhinitis,
      crs,
      crswnp,
      ad,
      osteoporosis,
      anxdep
    ),
  by = join_by(patient_id),
  relationship = "one-to-one"
)

## Exacerbations ----
# For the baseline measure, used same approach as SPOTLIGHT, excluding the use
# reported exacerbation dates. Where available, I contrasted the number of
# exacerbations using un-imputed dates and reported counts for the 12 month
# period pre-index and dates tended to underestimate reported counts. Following
# approach uses the query function to find the closest visit date to the index date
# (within 1 month before or after) and returns the reported exac_num with
# exacerbation count. Based on the visit_id from the selected record, the next
# steps add the date of the visit prior to the selected visit, then determine
# the length of this interval in months and use this to annualise the reported
# exacerbation count, using intervals <24 and >=11 months. Exacerbation counts
# greater than 24 are set to missing, and then a clean count is returned using
# either an assumed 12 month period for baseline and historic visits (and
# all UKSAR records) or the annualised measure for followup visits.

# Earlier checks and decisions:
# Do not use the count reported at "baseline" visits as these may not align
# correctly with biologic start dates.

visits <- bind_rows(
  uk$uk_visits,
  ita$ita_visits,
  prt$prt_visits,
  isar_visits
) |>
  select(patient_id, visit_id, visit_date)

exacerbations <- bind_rows(
  uk$uk_hcru,
  ita$ita_hcru,
  prt$prt_hcru
) |>
  mutate(across(contains("_num"), as.numeric)) |>
  bind_rows(
    isar_hcru |>
      distinct()
  ) |>
  mutate(
    exac_num = if_else(exac_num > 12, NA, exac_num),
    exac_timeperiod = case_when(
      exac_timeperiod %in%
        c(
          "In the past 12 months",
          "Since Last 12 Months"
        ) ~ "In past 12 months",
      exac_timeperiod %in%
        c("Since last visit", "Since the last visit") ~ "Since last visit"
    )
  ) |>
  select(patient_id, visit_id, visit_date, exac_num, exac_timeperiod) |>
  right_join(bl_patients |> select(patient_id, country))

exac_query <- query_closest(
  df = exacerbations,
  query_dates = eligible,
  search_measure = "exac",
  search_anchor_date_col = "bx_initiation_date",
  search_backward_mos = 1,
  search_forward_mos = 1
) |>
  left_join(
    exacerbations |>
      select(visit_id, exac_timeperiod),
    by = join_by(exac_visit_id == visit_id),
    relationship =
  ) |>
  left_join(
    visits |>
      arrange(patient_id, visit_date) |>
      mutate(
        prev_visit_date = dplyr::lag(visit_date),
        .by = patient_id
      ) |>
      select(visit_id, prev_visit_date),
    by = join_by(exac_visit_id == visit_id)
  ) |>
  relocate(prev_visit_date, .after = exac_date) |>
  mutate(
    exac_look_back = interval(prev_visit_date, exac_date) / months(1),
    ann_exac_num = if_else(
      !is.na(exac_look_back) & exac_look_back < 24 & exac_look_back >= 11,
      round(exac_num / exac_look_back * 12),
      NA
    ),
    exac_num_cln = case_when(
      exac_num > 24 ~ NA,
      exac_timeperiod == "In past 12 months" ~ exac_num,
      exac_timeperiod == "Since last visit" ~ ann_exac_num,
    )
  )

### NJH ----
# Query by date
njh_exac_num <- njh$njh_exacerbations |>
  left_join(
    njh$njh_patients |>
      select(patient_id, first_visit_date),
    by = join_by(patient_id),
    relationship = "many-to-one"
  ) |>
  # Add query date and select eligible patients
  inner_join(
    eligible |>
      select(patient_id, bx_initiation_date),
    by = join_by(patient_id)
  ) |>
  mutate(
    followup_to_date = interval(first_visit_date, bx_initiation_date),
    followup_to_date_mos = followup_to_date / months(1),
    # Only include exacerbations if followup window at least 11 months
    followup_ok = followup_to_date_mos >= 11,
    # Search looking back 12 months
    search_start = bx_initiation_date %m-% months(12),
    search_window = interval(search_start, bx_initiation_date),
    # Count exacerbations if enough followup and occurred within 12 months of index
    include_exac = followup_ok & exac_date %within% search_window
  ) |>
  # Only count among patients with sufficient followup
  filter(followup_ok) |>
  summarise(exac_num_cln = sum(include_exac), .by = patient_id) |>
  mutate(exac_timeperiod = "In the past 12 months")

bl_exac <- exac_query |>
  select(patient_id, exac_num_cln) |>
  bind_rows(
    njh_exac_num |>
      select(patient_id, exac_num_cln)
  )

## Asthma control ----
asthma_control <- bind_rows(
  uk$uk_asthma_control |>
    mutate(
      gina_lf_5 = as.numeric(gina_lf_5),
      airq_score = as.numeric(NA)
    ),
  ita$ita_asthma_control |>
    mutate(
      gina_lf_5 = as.numeric(gina_lf_5),
      airq_score = as.numeric(NA)
    ),
  prt$prt_asthma_control |>
    mutate(
      gina_lf_5 = as.numeric(gina_lf_5),
      airq_score = as.numeric(NA)
    ),
  isar$asthma_control_labelled |>
    left_join(
      isar$patient_labelled |>
        select(patient_id, country),
      by = join_by(patient_id)
    ) |>
    ISARanalysis::clean_asthma_control() |>
    mutate(
      gina_lf_5 = as.numeric(gina_lf_5),
      airq_score = as.numeric(NA)
    ),
  njh$njh_asthma_control |>
    mutate(
      ac_date = ymd(ac_date)
    )
) |>
  select(-contains("ita_"), -contains("prt_")) |>
  rename(visit_date = ac_date)

# Test-specific scores may contain range failures but overall asthma_control excludes these
bl_ac <- query_latest(
  df = asthma_control |>
    filter_out(is.na(asthma_control)),
  query_dates = eligible,
  search_measure = "ac",
  search_anchor_date_col = "bx_initiation_date",
  search_mos = 12
)

## Spirometry ----
spirometry <- bind_rows(
  uk$uk_spirometry,
  ita$ita_spirometry,
  prt$prt_spirometry,
  njh$njh_spirometry,
  isar_spirometry
) |>
  rename(spirometry_date = date) |>
  select(
    -contains("sp_")
  )

bl_spiro <- query_latest(
  df = spirometry,
  query_dates = eligible,
  search_measure = "spirometry",
  search_anchor_date_col = "bx_initiation_date",
  search_mos = 12
) |>
  rename(
    gender_lf = gender
  )

## Biomarkers ----
biomarkers <- bind_rows(
  uk$uk_biomarkers,
  ita$ita_biomarkers,
  prt$prt_biomarkers,
  njh$njh_biomarkers,
  isar_biomarkers
) |>
  mutate(
    unit = case_when(
      test == "beos" ~ "cells/μl",
      test == "feno" ~ "ppb",
      test == "ige" ~ "IU/mL"
    )
  )

# Highest BEOS; Latest IgE; Latest FeNO
bl_biomarkers <- expand_grid(
  x = c("beos", "feno", "ige"),
  y = c("latest", "highest")
) |>
  pmap(\(x, y) {
    query_biomarkers(
      df = biomarkers,
      query_dates = eligible,
      test_select = x,
      result_select = y,
      search_anchor_date_col = "bx_initiation_date",
      search_mos = 12,
      keep_df = TRUE
    )
  }) |>
  purrr::reduce(full_join, by = join_by(patient_id)) |>
  dplyr::rename_with(.cols = -c("patient_id"), ~ paste0(., "_bl")) |>
  mutate(
    beos_highest_bl = structure(
      beos_highest_bl,
      label = "Highest Blood Eosinophil Count (cells/µL) in past 12 months"
    ),
    beos_highest_bl_cat = structure(
      case_when(
        beos_highest_bl < 300 ~ "<300",
        beos_highest_bl < 600 ~ "300 – <600",
        beos_highest_bl < 1000 ~ "600 – <1000",
        beos_highest_bl >= 1000 ~ "≥1000"
      ) |>
        factor(
          levels = c(
            "<300",
            "300 – <600",
            "600 – <1000",
            "≥1000"
          )
        ),
      label = "Highest Blood Eosinophil Count (cells/µL) in past 12 months"
    ),
    feno_latest_bl = structure(
      feno_latest_bl,
      label = "Latest FeNO (ppb) in past 12 months"
    ),
    feno_latest_bl_cat = structure(
      case_when(
        feno_latest_bl < 20 ~ "<20",
        feno_latest_bl < 40 ~ "20 – <40",
        feno_latest_bl >= 40 ~ "≥40"
      ) |>
        factor(levels = c("<20", "20 – <40", "≥40")),
      label = "Latest FeNO (ppb) in past 12 months"
    ),
    ige_latest_bl = structure(
      ige_latest_bl,
      label = "Latest blood IgE count (IU/mL) in past 12 months"
    )
  )

## Allergies ----
# Allergy test results
bl_allergens <- allergens_labelled |>
  remove_empty_imputation_fields() |>
  select(
    patient_id,
    visit_id,
    contains("date"),
    matches("^(sat|spt)_.+_(yn)$")
  ) |>
  mutate(
    any_positive = if_any(matches("^(sat|spt)_.+_yn$"), ~ .x %in% "Yes"),
    any_tested = if_any(matches("^(sat|spt)_.+_yn$"), ~ !is.na(.x)),
    allergy = case_when(
      any_positive ~ "Yes",
      any_tested & !any_positive ~ "No",
      .default = NA
    )
  ) |>
  filter_out(is.na(allergy)) |>
  # Ghislaine previously used if any positive allergen results then the patient is positive
  summarise(
    allergy = if_else(any(allergy == "Yes"), "Yes", "No"),
    .by = patient_id
  ) |>
  mutate(
    allergy = structure(
      factor(allergy, levels = c("Yes", "No")),
      label = "Any Positive Allergen Test"
    )
  )

## Medications ----
# LTOCS use, LTOCS daily dose, LAMA, LTRA, Theophylline, Macrolide
meds <- bind_rows(
  uk$uk_medications |>
    # rename(
    #   class = therapy,
    # ) |>
    # mutate(
    #   ongoing = case_when(
    #     ongoing == 1 ~ "Yes"
    #   )
    # ) |>
    # select(
    #   -uidpatvis,
    #   -visit_id,
    #   -visit_date
    # ) |>
    rename_with(~ paste0("med_", .), -patient_id),
  ita$ita_medications |>
    rename(
      # class = therapy,
      # ldose = labeldose
    ),
  prt$prt_medications,
  # rename(
  #   class = therapy
  # ) |>
  # mutate(
  #   ongoing = case_when(
  #     ongoing == 1 ~ "Yes"
  #   )
  # ),
  njh$njh_medications |>
    rename(
      class = therapy,
      ldose = ld,
      ldose_unit = ld_unit,
      freq = fq
    ),
  isar_medications
) |>
  mutate(
    class = str_to_snake(class),
    class = case_when(
      class %in% c("ics_only", "icsonly") ~ "ics_only",
      class %in% c("icslaba", "ics_laba") ~ "ics_laba",
      class %in% c("icslabalama", "ics_laba_lama") ~ "ics_laba_lama",
      class %in% c("laba_only", "laba") ~ "laba_only",
      class %in% c("laba_lama") ~ "laba_lama",
      class %in% c("macrolide_antibiotics", "macrolides") ~ "macrolides",
      class %in%
        c("nasal_steroids", "rhinitis", "aerosol") ~ "nasal_steroids", #to confirm
      class %in% c("steroid_sparing_agents", "ssa") ~ "ssa",
      class %in% c("theo", "theophyllines", "theophylline") ~ "theophylline",
      .default = class
    )
  ) |>
  filter_out(class == "biologic") |>
  left_join(
    bl_patients |>
      select(patient_id, country),
    by = join_by(patient_id)
  ) |>
  relocate(country, .after = patient_id)

bl_meds <- c(
  "cromolyns",
  "ics_only",
  "ics_laba",
  "ics_laba_lama",
  "laba_only",
  "laba_lama",
  "lama",
  "ltocs",
  "ltra",
  "macrolides",
  "nasal_steroids",
  "saba",
  "ssa",
  "theophylline"
) |>
  map(
    \(x) {
      query_meds(
        query_dates = eligible,
        med_class_select = x,
        search_anchor_date_col = "bx_initiation_date",
        keep_df = TRUE
      )
    },
    .progress = TRUE
  ) |>
  purrr::reduce(full_join, by = join_by(country, patient_id)) |>
  dplyr::rename_with(.cols = -c("country", "patient_id"), ~ paste0(., "_bl"))


## Assemble baseline ----
glow_baseline <- list(
  bl_patients,
  bl_biologic,
  bl_exac,
  bl_ac,
  bl_spiro,
  bl_biomarkers
  # bl_meds,
  # bl_allergens
) |>
  purrr::reduce(
    full_join,
    by = join_by(patient_id),
    relationship = "one-to-one"
  ) |>
  # select(-country.y) |>
  # rename(country = country.x) |>
  dplyr::rename_with(.cols = everything(), ~ str_remove(., "_bl")) |>
  # calculate_eosinophilic_grade()
  group_by(country) |>
  mutate(
    country_short_list = case_when(
      n() < 150 ~ "Other",
      TRUE ~ country
    ),
    setting = case_when(
      country %in% c("USA", "Ireland") ~ setting,
      .default = country
    )
  ) |>
  ungroup() |>
  mutate(
    follow_up_mos = interval(bx_initiation_date.x, last_visit_date) / months(1)
  )

# Add labels and definitions to biomarkers and meds

## Document and save ----
saveRDS(glow_baseline, here("data_cleaning", "glow_baseline.rds"))
