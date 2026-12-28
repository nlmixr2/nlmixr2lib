Ding_2020_isoniazid_survival_auc <- function() {
  description <- "Parametric log-normal time-to-event model for 9-month all-cause mortality in Vietnamese adults with tuberculous meningitis (Ding 2020, alternative exposure-response model). The baseline hazard is log-normal in time (months) with location mu = 3.29 and scale sigma = 1.12; mu rises linearly with baseline Glasgow coma scale (9.39% per point above 14) and falls 33.5% with HIV coinfection. The hazard is multiplied by 1 - Emax*AUC^gamma/(AUC^gamma + IC50^gamma), AUC the individual steady-state (day 14) isoniazid AUC0-24 (equal in plasma and CSF because the partition coefficient is 1), with Emax fixed to 0.99, IC50 7.03 mg*h/L and gamma 1.74. The AUC_INH covariate is the empirical Bayes day-14 AUC0-24 from the companion PK model Ding_2020_isoniazid. The primary model Ding_2020_isoniazid_survival_cmax uses CSF Cmax instead."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values and hazard equation from Table 4 ('Using isoniazid",
    "AUC linked to hazard of death') and its footnote; structure follows",
    "Supplementary 'NONMEM code for final isoniazid population PD model'",
    "with the exposure driver changed from CSF Cmax to AUC.",
    sep = " "
  )
  vignette <- "Ding_2020_antituberculosis_tbm"
  units <- list(time = "month", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    SCORE_GCS = list(
      description = "Glasgow coma scale total score at baseline (3-15; lower = more severe impairment of consciousness)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on the log-normal location, mu = muTV*(1 + 0.0939*(SCORE_GCS - 14)) (Table 4 footnote). Reference 14 (cohort median, Table S1; range 3-15). Time-fixed baseline value.",
      source_name = "GCS"
    ),
    HIV_POS = list(
      description = "HIV coinfection (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Proportional effect on the log-normal location, mu = muTV*(1 - 0.335*HIV_POS) (Table 4 footnote). 42.9% of the 233 patients were HIV-positive (Table S1).",
      source_name = "HIV"
    ),
    AUC_INH = list(
      description = "Individual steady-state (day 14) isoniazid AUC0-24",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical Bayes post hoc day-14 AUC0-24 from the final isoniazid PK model (Methods 'PD modeling'; Ding_2020_isoniazid); the CSF and plasma AUC are equal because PC = 1 (Table 2 footnote). Time-fixed per patient. Enters the hazard as EFF = 1 - 0.99*AUC^1.74/(AUC^1.74 + 7.03^1.74). Median 11.6 mg*h/L, range 1.5-41.9 (Table 2); 8.9 in fast and 24.2 in slow eliminators. Carried in mg*h/L here, not the register's umol*h/L.",
      source_name = "AUC"
    )
  )

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Improved the base-model fit on mu (dOFV -12.553) but not retained because it correlated with HIV coinfection and AST (Results 'PD modeling')."
    ),
    AST = list(
      description = "Plasma aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Improved the base-model fit on mu (dOFV -17.973) but not retained, as for albumin (Results 'PD modeling')."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Did not improve the fit (dOFV -4.27, P > 0.01; Results 'PD modeling')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 233L,
    n_studies = 1L,
    n_events = "38 deaths within 9 months (16 standard arm, 22 intensified arm); 11 within 2 months",
    age_range = "18-86 years (median 34.5 standard arm, 33.0 intensified arm)",
    weight_range = "28-77 kg (median 50.0 standard arm, 48.5 intensified arm)",
    sex_female_pct = 31.3,
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis; 42.9% HIV-coinfected; baseline Glasgow coma scale median 14 (3-15); MRC grade 1/2/3 33.9%/45.5%/20.6%. All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Standard regimen (isoniazid 5 mg/kg, rifampicin 10 mg/kg, pyrazinamide 25 mg/kg, ethambutol 20 mg/kg daily) or intensified regimen (rifampicin 15 mg/kg plus levofloxacin 20 mg/kg for the first 8 weeks)",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "Demographics from Table S1 and Table S5. Primary outcome death by 9 months after randomisation. The CSF Cmax model fit slightly better (dOFV -0.88)."
  )

  ini({
    # Table 4 'Using isoniazid AUC linked to hazard of death', NONMEM
    # estimates. Time scale months, as for the CSF Cmax model.
    lt_median <- 3.29
    label("Location mu of the log-normal time-to-death distribution at GCS 14, HIV-negative, on the log-time scale (month)") # Table 4 mu = 3.29 (RSE 18.4%)
    sd_log_time <- 1.12
    label("Scale sigma of the log-normal time-to-death distribution; SD of log time (unitless)") # Table 4 sigma = 1.12 (RSE 16.2%)
    cov_score_gcs_tmed <- 0.0939
    label("Linear fractional change in mu per Glasgow coma scale point above 14 (unitless)") # Table 4 'Glasgow coma scale on mu (%)' = 9.39 (RSE 13.6%)
    cov_hiv_pos_tmed <- -0.335
    label("Fractional change in mu with HIV coinfection (unitless)") # Table 4 'HIV coinfection on mu (%)' = -33.5 (RSE 29.6%)
    emax <- fixed(0.99)
    label("Maximal fractional reduction of the hazard by isoniazid AUC0-24 (fraction)") # control stream (Cmax model) $THETA (0.99) FIX ; 5. Maximum effect; Table 4 does not list Emax for either model
    lic50 <- log(7.03)
    label("Isoniazid AUC0-24 giving half of the maximal hazard reduction (mg*h/L)") # Table 4 IC50 = 7.03 hour*mg/L (RSE 45.1%)
    hill <- 1.74
    label("Hill coefficient of the isoniazid exposure effect (unitless)") # Table 4 gamma = 1.74 (RSE 28.1%)
    # No random effects and no residual error: the likelihood is the
    # survival / event density.
  })

  model({
    # Table 4 footnote: mu = muTV*(1 + thGCS*(GCS - 14))*(1 + thHIV*HIV)
    mu_logt <- lt_median * (1 + cov_score_gcs_tmed * (SCORE_GCS - 14)) *
      (1 + cov_hiv_pos_tmed * HIV_POS)
    ic50 <- exp(lic50)
    eff <- 1 - emax * AUC_INH^hill / (AUC_INH^hill + ic50^hill)

    # h(t) = h0(t)*EFF with a log-normal h0; EFF is time-fixed, so the
    # cumulative hazard is EFF*(-log(1 - Phi(Z))), Z = (log(t) - mu)/sigma.
    z <- (log(t + 1e-16) - mu_logt) / sd_log_time
    hazard <- eff * exp(-0.5 * z^2) / sqrt(2 * pi) /
      (sd_log_time * (t + 1e-16) * (1 - pnorm(z)))
    cumhaz <- -eff * log(1 - pnorm(z))
    sur <- exp(-cumhaz)
  })
}
