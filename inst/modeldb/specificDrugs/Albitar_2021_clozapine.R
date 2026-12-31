Albitar_2021_clozapine <- function() {
  description <- "Repeated time-to-event (RTTE) model for improvement of positive symptoms after the start of clozapine treatment in Malaysian patients with schizophrenia spectrum disorders, from Albitar 2021. Weibull hazard with the clock reset at each event, h(t) = lam * gam * (lam * (t - T_PREVEVENT))^(gam - 1) * exp(covariates), where lam carries a log-normal individual random effect (IIV 101% CV). Log-linear covariate effects on the hazard: age (time-varying, centred at 40.8 years; aHR 0.96 per year), a concomitant second atypical antipsychotic (aHR 4.01), and the cumulative clozapine dose achieved after the first six months of treatment (centred at 34.15 g; aHR 1.02 per g). Time in weeks. The cumulative hazard is an ODE state and the survivor function is exposed."
  reference <- paste(
    "Albitar O, Harun SN, Ahmad SNA, Sheikh Ghadzi SM.",
    "A Repeated Time-to-Positive Symptoms Improvement among Malaysian Patients",
    "with Schizophrenia Spectrum Disorders Treated with Clozapine.",
    "Pharmaceutics. 2021;13(8):1121.",
    "doi:10.3390/pharmaceutics13081121.",
    "Open Access under CC BY 4.0.",
    "The NONMEM control stream (with the final estimates as $THETA / $OMEGA",
    "under MAXEVAL=0) and a simulated dataset are in the Supplementary",
    "Materials (pharmaceutics-1218556-supplementary.pdf); the final estimates",
    "are also in Table 5.",
    sep = " "
  )
  vignette <- "Albitar_2021_clozapine"
  units <- list(
    time = "week",
    dosing = "n/a (no dosing events; clozapine exposure enters as the six-month cumulative-dose covariate)",
    concentration = "probability (the output `sur` is a survival probability, not a drug concentration)"
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age at the record (years).",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "TIME-VARYING in the source dataset: each record carries the age at that follow-up, so age rises by 1 year per 52.18 weeks over the up-to-800-week follow-up (control stream $INPUT AGE; the supplement's simulated dataset shows the same). Enters the log-hazard as cov_age_haz * (AGE - 40.8). The control stream centres at 40.8 years; the paper's text and Table 4 round this to 'the median of 41 years'.",
      source_name = "AGE"
    ),
    CONMED_ATYPICAL_ANTIPSYCHOTIC = list(
      description = "Concomitant second atypical antipsychotic indicator: 1 = the patient receives another atypical (second-generation) antipsychotic in addition to clozapine, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no second atypical antipsychotic)",
      notes = "Control stream column ATA, Table 4/5 'AAP' / 'Concomitant AAP'. 21 of 116 patients (18.1%) received a concomitant atypical antipsychotic (Table 1). Time-fixed per subject in the supplement's simulated dataset. Enters the log-hazard as cov_conmed_atypical_antipsychotic_haz * CONMED_ATYPICAL_ANTIPSYCHOTIC (aHR 4.01).",
      source_name = "ATA"
    ),
    DOSE_CLOZAPINE_CUM6MO_G = list(
      description = "Cumulative clozapine dose achieved over the first six months of treatment (g).",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Control stream column CTDD ('cumulative dose at 6 months'); Table 4/5 'CTDD, clozapine cumulative dose achieved after six months'. Time-fixed per subject. Enters the log-hazard as cov_dose_clozapine_cum6mo_haz * (DOSE_CLOZAPINE_CUM6MO_G - 34.15). The control stream centres at 34.15 g; the paper's text and Table 4 round this to 'the median of 34 g'. Range in the supplement's simulated dataset 2.4-137 g (median 34.7 g).",
      source_name = "CTDD"
    ),
    T_PREVEVENT = list(
      description = "Time of the subject's most recent previous event (positive-symptoms improvement) on the model time axis, in weeks since the first clozapine dose; 0 before the first event.",
      units = "week",
      type = "continuous",
      reference_category = NULL,
      notes = "Carries the control stream's TP (`IF(FLAG.EQ.2) TP = TIME` in $ERROR, reset to 0 for each new subject), which resets the Weibull clock at each event: the hazard is a function of the time since the previous event, t - T_PREVEVENT. Piecewise constant: supply it on every record, stepping to the event time on the event record itself (rxode2's default last-observation-carried-forward interpolation then uses the new value from the event onward, as NONMEM's $DES does). Set to 0 throughout to obtain the time-to-first-event survival function.",
      source_name = "TP (derived in $ERROR)"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_STATIN = list(
      description = "Concomitant statin indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no statin)",
      notes = "Significant in the univariate screen (Table 3: HR 0.28, dOFV -5.31) but not retained: adding it in the forward step gave dOFV -3.52 (p = 0.0606; Table 4 step 5), so the final model has no statin term."
    ),
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in the univariate analysis (Table 3: HR 1.11, dOFV -0.12); not retained."
    ),
    SMOKE = list(
      description = "Current smoker indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Screened in the univariate analysis (Table 3: HR 1.23, dOFV -0.18); not retained."
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the univariate analysis (Table 3: HR 1.01, dOFV -0.07); not retained."
    )
  )

  paper_specific_parameters <- c("lgam_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of positive-symptoms improvement",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 1L,
    age_range = "9.2-78.4 years (mean 41.4, SD 12.2)",
    weight_range = "mean 65.5 kg (SD 15.7)",
    sex_female_pct = 56.0,
    race_ethnicity = c(Malay = 21.5, `Malaysian Chinese` = 63.8, `Malaysian Indian` = 14.7),
    disease_state = "Schizophrenia spectrum and other psychotic disorders (DSM-5) treated with clozapine at the Psychiatric Clinic, Penang General Hospital, Malaysia (retrospective medical-record review, 1999-2020).",
    dose_range = "Oral clozapine, mean total daily dose 254.2 mg (range 6.25-825 mg), alone or combined with a typical or atypical antipsychotic.",
    regions = "Malaysia",
    biomarkers = "Repeated time to improvement of positive symptoms (absence of hallucinations, delusions, abnormal motor behaviour or disorganised thinking after their presence), recorded by the psychiatrist at each follow-up. 3098 follow-up points; 62 patients (53.4%) improved at least once, 122 improvement events in total.",
    notes = "Follow-up mean 306 weeks (range 8-800); the end of follow-up is a censored observation. Concomitant atypical antipsychotic in 21 patients (18.1%), typical antipsychotic in 13 (11.2%), smokers 10 (8.6%) (Table 1). Fitted in NONMEM 7.3.0 with the Laplace method; RSEs from sampling importance resampling."
  )

  ini({
    # Final estimates: the supplement's control stream lists them as $THETA /
    # $OMEGA under $ESTIMATION MAXEVAL=0 (an evaluation run at the final
    # values), at more digits than Table 5, to which each one rounds.
    llam_haz <- log(0.002172); label("Scale of the Weibull hazard of positive-symptoms improvement, lambda (1/week)") # Supplement control stream $THETA(1) 0.002172; Table 5 theta1 = 0.0022 (RSE 19.8%)
    lgam_haz <- log(0.8526); label("Shape of the Weibull hazard of positive-symptoms improvement, gamma (unitless)") # Supplement control stream $THETA(2) 0.8526; Table 5 theta2 = 0.853 (RSE 8.3%)

    cov_age_haz <- -0.043833; label("Log-hazard change per year of age, centred at 40.8 years (1/year)") # Supplement control stream $THETA(3) -0.043833; Table 5 theta3 = -0.0438, aHR 0.96
    cov_conmed_atypical_antipsychotic_haz <- 1.3865; label("Log-hazard shift with a concomitant second atypical antipsychotic (unitless)") # Supplement control stream $THETA(4) 1.3865; Table 5 theta4 = 1.39, aHR 4.01
    cov_dose_clozapine_cum6mo_haz <- 0.018343; label("Log-hazard change per g of six-month cumulative clozapine dose, centred at 34.15 g (1/g)") # Supplement control stream $THETA(5) 0.018343; Table 5 theta5 = 0.0183, aHR 1.02

    # IIV on the Weibull scale: LAM = THETA(1)*EXP(ETA(1)).
    etallam_haz ~ 1.0236 # Supplement control stream $OMEGA 1.0236; Table 5 IIV 101% = sqrt(1.0236)

    # The source likelihood is the RTTE event density (Y = SUR or SUR*HAZNOW,
    # $ESTIMATION LIKE), so there is no observation-error model to translate.
    addSd <- 0.001; label("Placeholder additive residual error on the survivor-function output `sur`; not from the source (unitless)")
  })

  model({
    lam <- exp(llam_haz + etallam_haz)
    gam <- exp(lgam_haz)

    covhaz <- exp(
      cov_age_haz * (AGE - 40.8) +
        cov_conmed_atypical_antipsychotic_haz * CONMED_ATYPICAL_ANTIPSYCHOTIC +
        cov_dose_clozapine_cum6mo_haz * (DOSE_CLOZAPINE_CUM6MO_G - 34.15)
    )

    # Time since the previous event: the Weibull clock restarts at each event
    # (control stream $DES uses T - TP). del is the control stream's DEL, which
    # keeps (lam * tse)^(gam - 1) finite at tse = 0 because gam < 1.
    tse <- t - T_PREVEVENT
    del <- 1e-6
    hazard <- lam * gam * (lam * tse + del)^(gam - 1) * covhaz

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0

    # Probability of no event over [0, t] along the T_PREVEVENT schedule; with
    # T_PREVEVENT = 0 throughout it is the time-to-first-event survivor function.
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
