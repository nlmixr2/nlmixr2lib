Vongjarudech_2025_bedaquiline_hr <- function() {
  description <- "Population pharmacodynamic model of heart rate (beats/min) in adults with drug-resistant tuberculosis treated with or without bedaquiline (TMC207-C208 and TMC207-C209 phase IIb trials). Heart rate falls asymptotically from a pre-treatment baseline to a recovered level with a 7.74-week half-life as the disease resolves, carries a two-harmonic (24 h and 12 h) circadian rhythm in clock time, and is reduced by an Emax effect of the bedaquiline N-desmethyl metabolite M2. Baseline MGIT time to positivity scales the baseline, age the recovered level, and time-varying body weight, baseline albumin and study scale the composite. Correlated log-normal IIV on baseline, recovered level and circadian amplitude (Box-Cox), log-normal IIV on EC50, and correlated log-normal IIV on the proportional and additive residual-error magnitudes. No PK: the M2 concentration is a time-varying covariate."
  reference <- paste(
    "Vongjarudech T, Dosne A-G, Remmerie B, Dooley KE, Brust JCM, Maartens G,",
    "Meintjes G, Karlsson MO, Svensson EM.",
    "Development and validation of a time-varying correction factor for QT",
    "interval assessment in drug-resistant tuberculosis patients.",
    "Int J Antimicrob Agents. 2025;65(4):107460.",
    "doi:10.1016/j.ijantimicag.2025.107460"
  )
  vignette <- "Vongjarudech_2025_bedaquiline_hr"
  paper_specific_etas <- c("eta_re_prop", "eta_re_add")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by time after the start of treatment, clock time and an M2 concentration covariate)",
    concentration = "(observation hr is in beats/min; the exposure covariate CP_BEDAQUILINE_M2_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_BEDAQUILINE_M2_NGML = list(
      description = "Plasma concentration of the bedaquiline N-desmethyl metabolite M2 at the time of the ECG",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Vongjarudech 2025 supplied the individual M2 concentration predicted at each ECG time by the Svensson 2016 bedaquiline / M2 population PK model (Data; reference 22), available here as modellib('Svensson_2016_bedaquiline') whose Cc_m2 output is in mg/L (multiply by 1000). Supplement S3 sets a missing value (-99) to 0, which is also the value for placebo-arm subjects.",
      source_name = "CONCM2"
    ),
    TCLOCK = list(
      description = "Clock time of day at the ECG",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      reference_category = NULL,
      notes = "Time-varying, 0-24 h. Drives the 24-h and 12-h cosines of Supplement S2 Eq. B (Supplement S3 'CTIME'). In C208 and C209 the ECGs were taken at about 08:00 before the dose and 5 h after it (Supplement S1 footnote a).",
      source_name = "CTIME"
    ),
    TTP_MGIT_BASE = list(
      description = "Baseline time to positivity in the mycobacterial growth indicator tube",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. The source column MTTP is in hours with reference 230.5 h (Supplement S3 'COVMGIT = (MGIT/230.5)**THETA(10)'; Table 1 median 230.5 h); the register carries days, so model() multiplies by 24 before dividing by 230.5. Supplement S3 sets a missing value to the 230.5-h median.",
      source_name = "MTTP"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Power effect on the recovered heart rate with reference 33 years (Supplement S2 Eq. G; Supplement S3 'COVAGE = (AGE/33)**THETA(11)').",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Power effect on the composite heart rate with reference 56 kg (Supplement S2 Eq. E; Supplement S3 'COVWT = (DBDWT/56)**THETA(12)', 'Median time-varying WT'). Supplement S3 sets a missing value to 56 kg.",
      source_name = "TWT"
    ),
    ALB = list(
      description = "Serum albumin at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value, held constant within a subject. Power effect on the composite heart rate with reference 35 g/L (Supplement S2 Eq. E 'BALB'; Supplement S3 'COVALB = (ALBB/35)**THETA(13)'). Table 1 heads the albumin rows 'mg/dl' but the values (median 35, range 15-49) and the Figure 1 labels ('15 g/L', '49 g/L') are g/L. Supplement S3 sets a missing value to 35 g/L.",
      source_name = "ALB"
    ),
    STUDY_C209 = list(
      description = "Trial indicator, 1 = TMC207-C209, 0 = TMC207-C208",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "C208 is the reference. Supplement S3 'COVSTUDY = 0 ; STUDY 208' and 'IF(STUDYNM.EQ.209) COVSTUDY = THETA(15)', applied as (1 + COVSTUDY) on the composite heart rate. Set 0 for a population outside the two trials so the typical C208 value applies.",
      source_name = "STUDYNM"
    )
  )

  paper_specific_parameters <- c("lrmin_hr", "lk_recovery_hr")

  population <- list(
    species = "human",
    n_subjects = 440L,
    n_studies = 2L,
    n_observations = 18657L,
    age_range = "18-68 years",
    age_median = "33 years",
    weight_range = "30-113 kg",
    weight_median = "55 kg",
    sex_female_pct = 35.0,
    race_ethnicity = c(White = 18.4, Black = 35.7, `Hispanic or Latino` = 6.4, Asian = 23.9, Other = 15.7),
    disease_state = "Drug-resistant pulmonary tuberculosis: MDR-TB 50.7%, pre-XDR 17.3%, XDR 10.2%, drug-sensitive 2.3%, not available 19.5%; HIV-positive 9.3%; lung cavitation 69.3%",
    dose_range = "Bedaquiline (C208 bedaquiline arm, n = 102; C209, n = 233) or placebo (C208, n = 105), each added to a background MDR-TB regimen",
    regions = "Multinational (C208 and C209 trial sites)",
    notes = "Vongjarudech 2025 Table 1 (development dataset, C208 + C209). Male 286 of 440 (65%). Median baseline albumin 35 g/L (15-49), median baseline MGIT time to positivity 230.5 h (56-1008). 18,657 heart-rate observations from single and triplicate ECGs (not averaged); ECGs before day -1 and after the end of treatment were excluded (Results, Patients and data). External validation in A5343 DELIBERATE (n = 84) and PROBeX (n = 170) re-estimated baseline, recovered HR, Tprog and residual error only (Supplement S5) and is not part of this model."
  )

  ini({
    # Typical values: Vongjarudech 2025 Table 2 (final HR model). The $THETA
    # values printed in Supplement S3 are initial estimates (for example
    # TVBASEHR 81.9 against Table 2 78.2), so Table 2 is used throughout.
    lrbase <- log(78.2)
    label("Typical pre-treatment baseline heart rate at MGIT TTP 230.5 h, C208, 56 kg, albumin 35 g/L (beats/min)") # Table 2 'Baseline HR (bpm)' = 78.2 (RSE 1.2%) [76.3, 80.1]
    lrmin_hr <- log(73.1)
    label("Typical recovered heart rate at age 33 years, C208, 56 kg, albumin 35 g/L (beats/min)") # Table 2 'Recovered HR (bpm)' = 73.1 (RSE 1.4%) [71.1, 75.2]
    lk_recovery_hr <- log(log(2) / (7.74 * 168))
    label("First-order rate of heart-rate recovery, log(2) / Tprog with Tprog = 7.74 weeks (1/h)") # Table 2 'Tprog (weeks)' = 7.74 (RSE 16.8%) [5.17, 10.27]; 168 h per week

    # Circadian rhythm, Supplement S2 Eq. B (24-h and 12-h harmonics).
    lamp1 <- log(6.2)
    label("Amplitude of the 24-h cosine (beats/min)") # Table 2 'Amplitude 24 h (bpm)' = 6.2 (RSE 13.6%) [4.5, 7.9]
    tacro1 <- 15.7
    label("Peak clock time of the 24-h cosine (h)") # Table 2 'Peak time 24 h (clock time)' = 15.7 (RSE 1.3%) [15.3, 16.2]
    lamp2 <- log(1.65)
    label("Amplitude of the 12-h cosine (beats/min)") # Table 2 'Amplitude 12 h (bpm)' = 1.65 (RSE 19.7%) [1, 2.3]
    tacro2 <- 10.1
    label("Peak clock time of the 12-h cosine (h)") # Table 2 'Peak time 12 h (clock time)' = 10.1 (RSE 4.8%) [9.2, 11.1]
    boxcox_lamp1 <- -0.77
    label("Box-Cox shape of the eta shared by both circadian amplitudes (unitless)") # Table 2 'Box-Cox shape for IIV amplitudes' = -0.77 (RSE 20.9%) [-1.09, -0.46]

    # M2 effect, Eq. 5 and Supplement S2 Eq. C.
    lemax <- log(0.179)
    label("Maximal fractional heart-rate decrease by M2 (fraction)") # Table 2 'Emax (fraction)' = 0.179 (RSE 11.1%) [0.14, 0.218]
    lec50 <- log(2600)
    label("M2 concentration giving half the maximal decrease (ng/mL)") # Table 2 'E50 (ng/mL)' = 2600 (RSE 13%) [1936, 3260]

    # Covariate effects, power form (Supplement S2 Eqs. E-G; Supplement S3).
    cov_ttp_rbase <- -0.05
    label("Power exponent of baseline MGIT TTP / 230.5 h on baseline heart rate (unitless)") # Table 2 'Effect of baseline TTP MGIT on baseline HR' = -0.05 (RSE 22.9%) [-0.07, -0.03]
    cov_age_rmin_hr <- 0.08
    label("Power exponent of age / 33 years on recovered heart rate (unitless)") # Table 2 'Effect of age on recovered HR' = 0.08 (RSE 30.1%) [0.03, 0.13]
    cov_wt_hr <- -0.2
    label("Power exponent of time-varying body weight / 56 kg on composite heart rate (unitless)") # Table 2 'Effect of time varying body weight on HR' = -0.2 (RSE 15.2%) [-0.26, -0.14]
    cov_alb_hr <- -0.22
    label("Power exponent of baseline albumin / 35 g/L on composite heart rate (unitless)") # Table 2 'Effect of baseline serum albumin on HR' = -0.22 (RSE 17.6%) [-0.3, -0.14]
    cov_study_c209_hr <- 0.047
    label("Fractional change in composite heart rate in C209 relative to C208 (fraction)") # Table 2 'Effect of study on HR (Study C209 vs C208)' = 0.047 (RSE 31.3%) [0.018, 0.076]

    # IIV. Table 2 prints %CV = sqrt(exp(omega^2) - 1) (footnote; Supplement S4
    # footnote gives the square root), so omega^2 = log(1 + CV^2). Correlations
    # from the Table 2 footnote: baseline:recovered 0.41, baseline:amplitude
    # -0.26, recovered:amplitude -0.421; covariance = r * sqrt(omega_i^2 * omega_j^2).
    # Variances: log(1 + 0.15^2) = 0.0222506, log(1 + 0.154^2) = 0.0234391,
    # log(1 + 0.953^2) = 0.646165.
    etalrbase + etalrmin_hr + etalamp1 ~ c(0.0222506, 0.00936323, 0.0234391, -0.0311757, -0.0518113, 0.646165) # Table 2 IIV 15%, 15.4% and 95.3% (one Box-Cox eta for both amplitudes)
    etalec50 ~ 4.36995 # Table 2 'E50' IIV 883.4% CV; log(1 + 8.834^2)

    # Residual error, Supplement S3 $ERROR:
    #   Y = IPRED * (1 + EPS(1) * EXP(ETA(5))) + EPS(rep) * EXP(ETA(6)).
    # IIV on each residual magnitude: Table 2 23.6% and 38.5% CV, correlation
    # 0.38 (Table 2 footnote); log(1 + 0.236^2) = 0.0542003,
    # log(1 + 0.385^2) = 0.138217.
    eta_re_prop + eta_re_add ~ c(0.0542003, 0.0328901, 0.138217) # Table 2 residual-error IIV 23.6% and 38.5% CV, r = 0.38
    propSd <- 0.084
    label("Proportional residual error, typical subject (fraction)") # Table 2 'Proportional RUV (%)' = 8.4 (RSE 2%); Supplement S3 $SIGMA 0.00711 -> sqrt = 0.0843
    addSd <- 2.7
    label("Additive replicate-specific residual error, typical subject (beats/min)") # Table 2 'Additive replicated-specific RUV (bpm)' = 2.7 (RSE 1.9%); Supplement S3 $SIGMA 7.46 -> sqrt = 2.73
  })

  model({
    # Covariate reference values: Supplement S3 medians (MGIT TTP 230.5 h,
    # age 33 years, time-varying weight 56 kg, albumin 35 g/L).
    mult_ttp_rbase <- (TTP_MGIT_BASE * 24 / 230.5)^cov_ttp_rbase
    cov_age_rmin <- (AGE / 33)^cov_age_rmin_hr
    mult_wt_hr <- (WT / 56)^cov_wt_hr
    mult_alb_hr <- (ALB / 35)^cov_alb_hr
    cov_study_hr <- 1 + cov_study_c209_hr * STUDY_C209

    rbase <- exp(lrbase + etalrbase) * mult_ttp_rbase
    rmin_hr <- exp(lrmin_hr + etalrmin_hr) * cov_age_rmin
    k_recovery_hr <- exp(lk_recovery_hr)

    # Time-on-treatment effect (Eq. 2; Supplement S2 Eq. A). Supplement S3
    # integrates DADT(1) = KPROG*SSHR - KPROG*A(1) from A_0(1) = BASEHR; this is
    # its closed form, with t the time after the start of treatment (h).
    hr_disease <- rmin_hr + (rbase - rmin_hr) * exp(-k_recovery_hr * t)

    # Circadian rhythm (Supplement S2 Eq. B). One eta, Box-Cox transformed as
    # in Supplement S3 'ETAB3 = (EXP(ETA(3))**THETA(14) - 1) / THETA(14)',
    # multiplies both amplitudes. Supplement S3 uses PI = 22/7.
    eta_amp_bc <- (exp(etalamp1)^boxcox_lamp1 - 1) / boxcox_lamp1
    amp1 <- exp(lamp1 + eta_amp_bc)
    amp2 <- exp(lamp2 + eta_amp_bc)
    pi_code <- 22 / 7
    circ <- amp1 * cos((TCLOCK - tacro1) * 2 * pi_code / 24) +
      amp2 * cos((TCLOCK - tacro2) * 2 * pi_code / 12)

    # M2 effect (Eq. 5).
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    m2_effect <- emax * CP_BEDAQUILINE_M2_NGML / (ec50 + CP_BEDAQUILINE_M2_NGML)

    # Composite heart rate (Supplement S2 Eq. D-E; Supplement S3
    # 'HR = (A(1) + DIUR) * (1-M2EF) * (COVWT) * (COVALB) * (1+COVSTUDY)').
    hr <- (hr_disease + circ) * (1 - m2_effect) * mult_wt_hr * mult_alb_hr * cov_study_hr

    # Each residual magnitude carries its own log-normal eta; the two epsilons
    # are independent, so the variance is the sum of squares (combined2).
    propSd_i <- propSd * exp(eta_re_prop)
    addSd_i <- addSd * exp(eta_re_add)
    hr ~ add(addSd_i) + prop(propSd_i) + combined2()
  })
}
