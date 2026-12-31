Ding_2020_isoniazid_survival_cmax <- function() {
  description <- "Parametric log-normal time-to-event model for 9-month all-cause mortality in Vietnamese adults with tuberculous meningitis (Ding 2020, primary exposure-response model). The baseline hazard is log-normal in time (months) with location mu = 3.42 and scale sigma = 1.18; mu rises linearly with baseline Glasgow coma scale (9.07% per point above 14) and falls 27.7% with HIV coinfection. The hazard is multiplied by 1 - Emax*C^gamma/(C^gamma + IC50^gamma), C the individual steady-state (day 14) isoniazid CSF Cmax, with Emax fixed to 0.99, IC50 1.37 mg/L and gamma 2.79. The CMAX_INH_CSF covariate is the empirical Bayes day-14 CSF Cmax from the companion PK model Ding_2020_isoniazid. The sibling Ding_2020_isoniazid_survival_auc uses AUC0-24 instead."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values and hazard equation from Table 4 ('Using isoniazid",
    "Cmax linked to hazard of death') and its footnote; structure",
    "cross-checked against Supplementary 'NONMEM code for final isoniazid",
    "population PD model'.",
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
      notes = "Linear effect on the log-normal location, mu = muTV*(1 + 0.0907*(SCORE_GCS - 14)) (Table 4 footnote; control stream CGCS = 1 + THETA(3)*(GCS - 14)). Reference 14 (cohort median, Table S1; range 3-15). Time-fixed baseline value.",
      source_name = "GCS"
    ),
    HIV_POS = list(
      description = "HIV coinfection (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Proportional effect on the log-normal location, mu = muTV*(1 - 0.277*HIV_POS) (Table 4 footnote; control stream CHIV = 1 + THETA(4)*HIV). 42.9% of the 233 patients were HIV-positive (Table S1).",
      source_name = "HIV"
    ),
    CMAX_INH_CSF = list(
      description = "Individual steady-state (day 14) isoniazid CSF Cmax",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical Bayes post hoc day-14 CSF Cmax from the final isoniazid PK model (Methods 'PD modeling'; Ding_2020_isoniazid). Time-fixed per patient. Enters the hazard as EFF = 1 - 0.99*C^2.79/(C^2.79 + 1.37^2.79). Median 1.80 mg/L, range 0.15-4.64 (Table 2); 1.40 mg/L in fast and 2.51 mg/L in slow eliminators. Distinct from plasma Cmax (median 3.91 mg/L). The control stream $INPUT comment labels CMAXC in ug/L, but Table 4 and the simulation scenarios state IC50 and the exposure in mg/L.",
      source_name = "CMAXC"
    )
  )

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Improved the fit on mu (dOFV -12.553) but not retained because it correlated with HIV coinfection and AST; HIV coinfection was kept for its clinical importance (Results 'PD modeling')."
    ),
    AST = list(
      description = "Plasma aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Improved the fit on mu (dOFV -17.973) but not retained, as for albumin (Results 'PD modeling')."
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
    notes = "Demographics from Table S1 and Table S5. Primary outcome death by 9 months after randomisation."
  )

  ini({
    # Table 4 'Using isoniazid Cmax linked to hazard of death', NONMEM
    # estimates. Time scale months: with these values the typical survival
    # curves of Figure 3 are reproduced (see the vignette).
    lt_median <- 3.42
    label("Location mu of the log-normal time-to-death distribution at GCS 14, HIV-negative, on the log-time scale (month)") # Table 4 mu = 3.42 (RSE 18.1%)
    sd_log_time <- 1.18
    label("Scale sigma of the log-normal time-to-death distribution; SD of log time (unitless)") # Table 4 sigma = 1.18 (RSE 16.4%)
    cov_score_gcs_tmed <- 0.0907
    label("Linear fractional change in mu per Glasgow coma scale point above 14 (unitless)") # Table 4 'Glasgow coma scale on mu (%)' = 9.07 (RSE 14.9%)
    cov_hiv_pos_tmed <- -0.277
    label("Fractional change in mu with HIV coinfection (unitless)") # Table 4 'HIV coinfection on mu (%)' = -27.7 (RSE 35.3%)
    emax <- fixed(0.99)
    label("Maximal fractional reduction of the hazard by isoniazid CSF Cmax (fraction)") # control stream $THETA (0.99) FIX ; 5. Maximum effect of CSF Cmax
    lic50 <- log(1.37)
    label("Isoniazid CSF Cmax giving half of the maximal hazard reduction (mg/L)") # Table 4 IC50 = 1.37 mg/L (RSE 34.3%)
    hill <- 2.79
    label("Hill coefficient of the isoniazid exposure effect (unitless)") # Table 4 gamma = 2.79 (RSE 30.3%)
    # No random effects ($OMEGA 0 FIX on sigma and mu) and no residual
    # error: the likelihood is the survival / event density.
  })

  model({
    # Table 4 footnote: mu = muTV*(1 + thGCS*(GCS - 14))*(1 + thHIV*HIV)
    mu_logt <- lt_median * (1 + cov_score_gcs_tmed * (SCORE_GCS - 14)) *
      (1 + cov_hiv_pos_tmed * HIV_POS)
    ic50 <- exp(lic50)
    eff <- 1 - emax * CMAX_INH_CSF^hill / (CMAX_INH_CSF^hill + ic50^hill)

    # h(t) = h0(t)*EFF, h0(t) = phi(Z)/(sigma*t*(1 - Phi(Z))),
    # Z = (log(t) - mu)/sigma. EFF is time-fixed, so the cumulative hazard
    # integrated by the control stream $DES equals EFF*(-log(1 - Phi(Z))).
    # The 1e-16 offset is the control stream's DEL, keeping log(t) finite.
    z <- (log(t + 1e-16) - mu_logt) / sd_log_time
    hazard <- eff * exp(-0.5 * z^2) / sqrt(2 * pi) /
      (sd_log_time * (t + 1e-16) * (1 - pnorm(z)))
    cumhaz <- -eff * log(1 - pnorm(z))
    sur <- exp(-cumhaz)
  })
}
