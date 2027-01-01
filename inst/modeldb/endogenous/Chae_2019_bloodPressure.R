Chae_2019_bloodPressure <- function() {
  description <- paste(
    "Two-harmonic cosinor model of the baseline (drug-free) circadian rhythm",
    "of systolic and diastolic blood pressure in healthy adult Korean men",
    "(Chae 2019). BP(t) = Mesor * (1 + Amp24 * cos(2*pi/24 * (t - Phase24)) +",
    "Amp12 * cos(2*pi/12 * (t - Phase12))), fitted jointly to SBP and DBP with",
    "endpoint-specific mesors, amplitudes and phases. A two-class mixture",
    "separates 'dippers' (78.3%; morning rise and nocturnal dip) from",
    "'non-dippers' (21.7%; night-time elevation): the classes share the mesors",
    "and differ in all four amplitudes and all four phases (the MIX_NONDIPPER",
    "covariate selects the class). The SBP mesor rises exponentially with body",
    "weight centred on 70 kg. IIV on both mesors (correlated) in both classes",
    "and on the 24 h amplitudes in dippers only; combined additive +",
    "proportional residual error shared by SBP and DBP. No drug: time is",
    "clock time in hours after midnight."
  )
  reference <- paste(
    "Chae D, Kim Y, Park K. Characterization of circadian blood pressure",
    "patterns using non-linear mixed effects modeling.",
    "Transl Clin Pharmacol. 2019;27(1):24-32.",
    "doi:10.12793/tcp.2019.27.1.24"
  )
  vignette <- "Chae_2019_bloodPressure"
  units <- list(
    time = "hour (clock time; t = 0 is midnight, so t = 8 is 8 AM of day 1 and t = 32 is 8 AM of day 2)",
    dosing = "n/a (baseline blood-pressure model; no drug)",
    concentration = "mmHg (sbp, dbp)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on the SBP mesor only, centred on the 70 kg median:",
        "tvMesorSBP = MesorSBP * exp(theta * (WT - 70)) (Chae 2019 Equation 4 and",
        "Table 2 footnote). Cohort mean (SD) 67.4 (8.2) kg (Table 1). Weight was",
        "also screened on the other parameters, and age on all parameters, but",
        "neither was retained."
      ),
      source_name = "WT"
    ),
    MIX_NONDIPPER = list(
      description = paste(
        "Latent mixture-model class indicator for the circadian blood-pressure",
        "phenotype: 1 = non-dipper (night-time elevation of blood pressure),",
        "0 = dipper (typical morning rise and nocturnal dip)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dipper; majority class)",
      notes = paste(
        "Not a measured covariate: the class is the NONMEM mixture assignment",
        "(Chae 2019 Methods, 'Modeling circadian rhythm'). The estimated",
        "proportion of the dipper class is 78.3% (Table 2, 'Proportion of major",
        "subject group', RSE 11%), so for population simulation draw",
        "MIX_NONDIPPER ~ Bernoulli(0.217) per subject; for typical-value",
        "simulation of the majority phenotype set MIX_NONDIPPER = 0. The paper",
        "assigned 18 of 23 subjects to dippers and 5 to non-dippers (Figures 4",
        "and 5)."
      ),
      source_name = "mixture subpopulation"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = paste(
        "Plotted against the empirical Bayes estimates and carried into the",
        "stepwise covariate search (forward p < 0.01, backward p < 0.001) but",
        "not retained (Chae 2019 Methods and Results)."
      )
    )
  )

  paper_specific_parameters <- c(
    "le0_circ_famp2_dbp",
    "le0_circ_famp2_dbp_nondip",
    "le0_circ_famp2_sbp",
    "le0_circ_famp2_sbp_nondip",
    "le0_circ_famp1_dbp",
    "le0_circ_famp1_dbp_nondip",
    "le0_circ_famp1_sbp",
    "le0_circ_famp1_sbp_nondip",
    "phase12_dbp",
    "phase12_dbp_nondip",
    "phase12_sbp",
    "phase12_sbp_nondip",
    "phase24_dbp",
    "phase24_dbp_nondip",
    "phase24_sbp",
    "phase24_sbp_nondip"
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "22-45 years (median 24)",
    weight_range = "mean 67.4 (SD 8.2) kg; median 70 kg",
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Healthy normotensive volunteers (screening SBP 101-149 mmHg and DBP",
      "66-99 mmHg; mean 119.0 (SD 13.8) / 75.0 (SD 9.5) mmHg)."
    ),
    dose_range = "n/a (no drug given during the blood-pressure profiling)",
    regions = "South Korea (Severance Hospital, Seoul)",
    notes = paste(
      "Investigator-initiated trial (July-September 2013) recruiting 23 of 117",
      "men who had completed a telmisartan/rosuvastatin fixed-dose-combination",
      "bioequivalence study; no medication for 7 days before. SBP and DBP were",
      "measured hourly from 8 AM on day 1 to 8 AM on day 2 (sitting while awake,",
      "lying during sleep; bedtime 11 PM), with a follow-up reading at 8 AM on",
      "day 3. Height mean 171.9 (SD 6.6) cm. NONMEM 7.3; validated by a VPC of",
      "1,000 simulated datasets."
    )
  )

  ini({
    # Chae 2019 Equations 1-3 and Table 2 (final Model 3). Amplitudes are
    # printed in percent of the mesor and entered here as fractions, because
    # Equation 2 multiplies the mesor by (1 + CIRC(t)). Phases are clock times
    # (h after midnight) at which each harmonic peaks.

    # Mesors (shared by both mixture classes) and the weight effect
    le0_sbp <- log(119)
    label("24 h mean systolic blood pressure (mesor) at 70 kg (mmHg)")
    # Table 2, 'Mesor (mmHg) SBP' = 119 (RSE 1%)
    le0_dbp <- log(69.5)
    label("24 h mean diastolic blood pressure (mesor) (mmHg)")
    # Table 2, 'Mesor (mmHg) DBP' = 69.5 (RSE 2%)
    cov_wt_e0_sbp <- 0.0067
    label("Exponential effect of body weight on the SBP mesor, centred on 70 kg (1/kg)")
    # Table 2, 'theta' = 0.0067 (RSE 22%); Equation 4

    # Dippers (MIX_NONDIPPER = 0)
    le0_circ_famp1_sbp <- log(0.0294)
    label("Amplitude of the 24 h SBP harmonic as a fraction of the mesor, dippers (fraction)")
    # Table 2, 'Amp24 (%) SBP Dippers' = 2.94 (RSE 23%)
    le0_circ_famp1_dbp <- log(0.0214)
    label("Amplitude of the 24 h DBP harmonic as a fraction of the mesor, dippers (fraction)")
    # Table 2, 'Amp24 (%) DBP Dippers' = 2.14 (RSE 33%)
    phase24_sbp <- 14.6
    label("Peak clock time of the 24 h SBP harmonic in hours after midnight, dippers (h)")
    # Table 2, 'Phase24 (h) SBP Dippers' = 14.6 (RSE 4%)
    phase24_dbp <- 14.3
    label("Peak clock time of the 24 h DBP harmonic in hours after midnight, dippers (h)")
    # Table 2, 'Phase24 (h) DBP Dippers' = 14.3 (RSE 4%)
    le0_circ_famp2_sbp <- log(0.0298)
    label("Amplitude of the 12 h SBP harmonic as a fraction of the mesor, dippers (fraction)")
    # Table 2, 'Amp12 (%) SBP Dippers' = 2.98 (RSE 14%)
    le0_circ_famp2_dbp <- log(0.0593)
    label("Amplitude of the 12 h DBP harmonic as a fraction of the mesor, dippers (fraction)")
    # Table 2, 'Amp12 (%) DBP Dippers' = 5.93 (RSE 7%)
    phase12_sbp <- 9.81
    label("Peak clock time of the 12 h SBP harmonic in hours after midnight, dippers (h)")
    # Table 2, 'Phase12 (h) SBP Dippers' = 9.81 (RSE 3%)
    phase12_dbp <- 9.18
    label("Peak clock time of the 12 h DBP harmonic in hours after midnight, dippers (h)")
    # Table 2, 'Phase12 (h) DBP Dippers' = 9.18 (RSE 3%)

    # Non-dippers (MIX_NONDIPPER = 1)
    le0_circ_famp1_sbp_nondip <- log(0.0272)
    label("Amplitude of the 24 h SBP harmonic as a fraction of the mesor, non-dippers (fraction)")
    # Table 2, 'Amp24 (%) SBP Non-dippers' = 2.72 (RSE 29%)
    le0_circ_famp1_dbp_nondip <- log(0.0731)
    label("Amplitude of the 24 h DBP harmonic as a fraction of the mesor, non-dippers (fraction)")
    # Table 2, 'Amp24 (%) DBP Non-dippers' = 7.31 (RSE 20%)
    phase24_sbp_nondip <- 24.7
    label("Peak clock time of the 24 h SBP harmonic in hours after midnight, non-dippers (h)")
    # Table 2, 'Phase24 (h) SBP Non-dippers' = 24.7 (RSE 9%)
    phase24_dbp_nondip <- 27.3
    label("Peak clock time of the 24 h DBP harmonic in hours after midnight, non-dippers (h)")
    # Table 2, 'Phase24 (h) DBP Non-dippers' = 27.3 (RSE 1%)
    le0_circ_famp2_sbp_nondip <- log(0.0205)
    label("Amplitude of the 12 h SBP harmonic as a fraction of the mesor, non-dippers (fraction)")
    # Table 2, 'Amp12 (%) SBP Non-dippers' = 2.05 (RSE 31%)
    le0_circ_famp2_dbp_nondip <- log(0.0148)
    label("Amplitude of the 12 h DBP harmonic as a fraction of the mesor, non-dippers (fraction)")
    # Table 2, 'Amp12 (%) DBP Non-dippers' = 1.48 (RSE 46%)
    phase12_sbp_nondip <- 12.8
    label("Peak clock time of the 12 h SBP harmonic in hours after midnight, non-dippers (h)")
    # Table 2, 'Phase12 (h) SBP Non-dippers' = 12.8 (RSE 4%)
    phase12_dbp_nondip <- 12.0
    label("Peak clock time of the 12 h DBP harmonic in hours after midnight, non-dippers (h)")
    # Table 2, 'Phase12 (h) DBP Non-dippers' = 12.0 (RSE 10%)

    # IIV (Table 2 'Variance Parameters', printed as CV%; the paper does not
    # state its CV formula, so the lognormal log(1 + CV^2) is used).
    # Mesor IIV applies in both classes, with correlation 0.47.
    etale0_sbp + etale0_dbp ~ c(
      log(1 + 0.056^2),
      0.47 * sqrt(log(1 + 0.056^2) * log(1 + 0.096^2)),
      log(1 + 0.096^2)
    ) # Table 2, omega2 Mesor CV% SBP 5.6, DBP 9.6, correlation 0.47
    # 24 h amplitude IIV applies to dippers only; Table 2 prints '0 FIX' for
    # non-dippers, which the model reproduces by not applying the eta there.
    etale0_circ_famp1_sbp ~ log(1 + 0.703^2) # Table 2, omega2 AMP24 CV% SBP dippers 70.3
    etale0_circ_famp1_dbp ~ log(1 + 1.037^2) # Table 2, omega2 AMP24 CV% DBP dippers 103.7

    # Residual error. Table 2 prints one proportional and one additive term
    # shared by SBP and DBP: sigma2 Pro = 0.26 in percent (variance 0.0026)
    # and sigma2 Add = 14.1 mmHg^2. rxode2 cannot share one error parameter
    # between two endpoints, so each endpoint carries its own copy.
    propSd_sbp <- sqrt(0.0026)
    label("Proportional residual SD, SBP (fraction)")
    # Table 2, 'sigma2 Pro (CV%)' = 0.26 (RSE 14%), read as variance x 100
    propSd_dbp <- sqrt(0.0026)
    label("Proportional residual SD, DBP (fraction)")
    # Table 2, 'sigma2 Pro (CV%)' = 0.26 (RSE 14%), shared with SBP
    addSd_sbp <- sqrt(14.1)
    label("Additive residual SD, SBP (mmHg)")
    # Table 2, 'sigma2 Add (mmHg)' = 14.1 (RSE 24%), a variance
    addSd_dbp <- sqrt(14.1)
    label("Additive residual SD, DBP (mmHg)")
    # Table 2, 'sigma2 Add (mmHg)' = 14.1 (RSE 24%), shared with SBP
  })

  model({
    # Mesors (Equation 4 for the weight effect on SBP)
    e0_sbp <- exp(le0_sbp + cov_wt_e0_sbp * (WT - 70) + etale0_sbp)
    e0_dbp <- exp(le0_dbp + etale0_dbp)

    # Class-specific cosinor parameters; the amplitude etas act on dippers only
    dip <- 1 - MIX_NONDIPPER
    e0_circ_famp1_sbp <- dip * exp(le0_circ_famp1_sbp + etale0_circ_famp1_sbp) +
      MIX_NONDIPPER * exp(le0_circ_famp1_sbp_nondip)
    e0_circ_famp1_dbp <- dip * exp(le0_circ_famp1_dbp + etale0_circ_famp1_dbp) +
      MIX_NONDIPPER * exp(le0_circ_famp1_dbp_nondip)
    e0_circ_famp2_sbp <- dip * exp(le0_circ_famp2_sbp) + MIX_NONDIPPER * exp(le0_circ_famp2_sbp_nondip)
    e0_circ_famp2_dbp <- dip * exp(le0_circ_famp2_dbp) + MIX_NONDIPPER * exp(le0_circ_famp2_dbp_nondip)
    ph24_sbp <- dip * phase24_sbp + MIX_NONDIPPER * phase24_sbp_nondip
    ph24_dbp <- dip * phase24_dbp + MIX_NONDIPPER * phase24_dbp_nondip
    ph12_sbp <- dip * phase12_sbp + MIX_NONDIPPER * phase12_sbp_nondip
    ph12_dbp <- dip * phase12_dbp + MIX_NONDIPPER * phase12_dbp_nondip

    # Equation 1: circadian rhythm, t = 0 at midnight
    circ_sbp <- e0_circ_famp1_sbp * cos(2 * pi / 24 * (t - ph24_sbp)) +
      e0_circ_famp2_sbp * cos(2 * pi / 12 * (t - ph12_sbp))
    circ_dbp <- e0_circ_famp1_dbp * cos(2 * pi / 24 * (t - ph24_dbp)) +
      e0_circ_famp2_dbp * cos(2 * pi / 12 * (t - ph12_dbp))

    # Equation 2
    sbp <- e0_sbp * (1 + circ_sbp)
    dbp <- e0_dbp * (1 + circ_dbp)

    sbp ~ add(addSd_sbp) + prop(propSd_sbp)
    dbp ~ add(addSd_dbp) + prop(propSd_dbp)
  })
}
