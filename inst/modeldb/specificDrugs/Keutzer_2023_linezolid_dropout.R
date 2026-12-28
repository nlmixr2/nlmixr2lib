Keutzer_2023_linezolid_dropout <- function() {
  description <- paste(
    "Log-normal time-to-event model for early discontinuation of linezolid",
    "(stopping treatment within 3 months, 'dropout') in adults with",
    "multidrug- or extensively drug-resistant tuberculosis (Keutzer 2023).",
    "The hazard is the log-normal hazard f(t) / S(t) in days since the start",
    "of linezolid, multiplied by exp(beta * CTROUGH), a linear",
    "exposure-response on the log-hazard scale in the time-varying",
    "model-predicted linezolid trough concentration. CTROUGH is supplied as a",
    "data column (the daily trough predicted from the Mockeliunas 2022",
    "population PK model, modellib('Mockeliunas_2022_linezolid')). No",
    "covariates and no inter-individual variability. Forward simulation",
    "exposes `hazard` (per day) and `sur` (probability of still being on",
    "linezolid)."
  )
  reference <- paste(
    "Keutzer L, Mockeliunas L, Sturkenboom MGG, Bolhuis MS, Akkerman OW,",
    "Simonsson USH (2023). Derivation and Clinical Utility of Safety Targets",
    "for Linezolid-Related Adverse Events in Drug-Resistant Tuberculosis",
    "Treatment. Pharmaceuticals (Basel) 16(11):1575.",
    "doi:10.3390/ph16111575.",
    "Exposure driver CTROUGH from the upstream popPK model",
    "modellib('Mockeliunas_2022_linezolid') (doi:10.3390/pharmaceutics14040753).",
    sep = " "
  )
  vignette <- "Keutzer_2023_linezolid"
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the exposure driver is the CTROUGH data column, in mg/L)",
    concentration = "probability (the output `sur` is the probability of not having stopped linezolid)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of stopping linezolid (dropout)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted total linezolid plasma trough concentration (Cmin) on the current treatment day.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required, time-varying input. Keutzer 2023 Section 4.2 predicted it",
        "for every treatment day from the empirical Bayes estimates of the",
        "Mockeliunas 2022 linezolid population PK model",
        "(modellib('Mockeliunas_2022_linezolid')), so it follows dose changes",
        "and the time-dependent auto-inhibition of clearance. TOTAL (bound +",
        "unbound) plasma concentration, the minimum over a dosing interval",
        "(the end-of-interval value after oral dosing). Observed individual",
        "troughs reached about 7 mg/L (Keutzer 2023 Figure S6b)."
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 75L,
    n_studies = 1L,
    age_range = "15-70 years (mean 32) (Table 1)",
    weight_range = "35.3-88.9 kg (mean 60.7) (Table 1)",
    sex_female_pct = 44,
    race_ethnicity = "WHO region of birth: European 37%, Eastern Mediterranean 23%, African 15%, Western Pacific 15%, South-East Asia 8%, Americas 3% (Table 1)",
    disease_state = "Multidrug- or extensively drug-resistant tuberculosis treated with linezolid in combination with other antituberculosis drugs",
    dose_range = "Linezolid 150-1200 mg daily (starting doses 600 or 1200 mg daily; 63% of patients had a dose reduction), median treatment 182 days (16-611)",
    regions = "Netherlands (TB Center Beatrixoord, University Medical Center Groningen), 2007-2021",
    notes = paste(
      "Retrospective therapeutic-drug-monitoring cohort. Dropout was defined",
      "as stopping linezolid within 3 months; 29 of 75 patients (39%)",
      "dropped out, 22 of them after an adverse event (Results 2.2.3). The",
      "model was used to carry missing-at-random dropout into the",
      "thrombocyte Monte Carlo simulations. Fitted with the Laplacian",
      "likelihood in NONMEM 7.4.3."
    )
  )

  ini({
    lt_median <- 5.22
    label("Mean mu of the log-normal dropout-time distribution, on the natural-log scale of time in days (unitless)")
    # Table 5 row 'mu Mean of the log-normal hazard model for dropout' = 5.22 (90% CI 4.83-5.60)

    sd_log_time <- 0.983
    label("SD sigma of the log-normal dropout-time distribution, on the natural-log scale of time in days (unitless)")
    # Table 5 row 'sigma SD of the log-normal hazard model for dropout' = 0.983 (0.786-1.180)

    cov_ctrough_haz <- 0.251
    label("Linear effect of the linezolid trough concentration on the log dropout hazard (L/mg)")
    # Table 5 row 'betaER (Cmin) [(mg/L)-1]' = 0.251 (0.119-0.383)
  })

  model({
    # Log-normal baseline hazard, Equation (4): h0(t) = f(t) / S(t) with
    # z = (log(t) - mu) / sigma, f(t) = phi(z) / (t * sigma) and
    # S(t) = 1 - Phi(z). The paper prints f(t) / F(t) and writes Phi for the
    # density; the hazard of a log-normal distribution is f / (1 - F), which
    # is used here. The 1e-6 day offset keeps log(t) finite at t = 0, where
    # the hazard is 0.
    zt <- (log(t + 1e-6) - lt_median) / sd_log_time
    dens_lnorm <- exp(-0.5 * zt^2) / sqrt(2 * pi) / ((t + 1e-6) * sd_log_time)
    surv_lnorm <- 1 - pnorm(zt)
    haz0 <- dens_lnorm / surv_lnorm

    # Equation (5) with the linear exposure-response function of Results
    # 2.2.3: h(t) = h0(t) * exp(beta * Cmin). Unlike the anemia and
    # neuropathy models the baseline hazard is not removed, so dropout
    # occurs also without linezolid exposure.
    hazard <- haz0 * exp(cov_ctrough_haz * CTROUGH)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
