Morse_2025_lysergide_hr <- function() {
  description <- paste(
    "Effect-compartment sigmoid-Emax and placebo population PK-PD model of",
    "heart rate (beats/min) after sublingual microdosed lysergide (LSD, 10 ug)",
    "or placebo in healthy adult male volunteers (Morse 2025). The PK backbone",
    "is the one-compartment allometric model of Morse_2025_lysergide (Table 1).",
    "In the active LSD arm (PLACEBO = 0), heart rate is E0_active +",
    "Emax * Ce^Hill / (C50^Hill + Ce^Hill) driven by an effect compartment",
    "(T1/2 eq = 7.9 h; Eqs. 2-3). In the inactive placebo arm (PLACEBO = 1),",
    "heart rate follows the decoupled exponential placebo model E0_placebo +",
    "PMAX * (1 + exp(-KPL * t)) with KPL = log(2) / TPL (Eq. 4, Table S3).",
    "Combined additive and proportional residual error with arm-specific",
    "magnitudes and between-subject variability on residual error (Eqs. 6-7)."
  )
  reference <- paste(
    "Morse JD, Jeong SH, Murphy RJ, Muthukumaraswamy SD, Sumner RL (2025).",
    "Pharmacokinetics and pharmacodynamics of sublingual microdosed lysergic",
    "acid diethylamide in healthy adult volunteers.",
    "J Psychopharmacol 39(9):976-989.",
    "doi:10.1177/02698811251330747"
  )
  vignette <- "Morse_2025_lysergide"
  paper_specific_etas <- c("etaltabs", "etaRUV", "etaRUV_hr", "etaRUV_hr_placebo")
  paper_specific_residual_sds <- c("propSd_hr_placebo", "addSd_hr_placebo")
  units <- list(time = "h", dosing = "ug", concentration = "ug/L", hr = "beats/min")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used for theory-based allometric scaling of PK standardised to 70 kg (Eq. 1): (WT / 70)^0.75 on CL/F and (WT / 70)^1 on V1/F.",
      source_name = "WT"
    ),
    PLACEBO = list(
      description = "Placebo-arm membership indicator: 1 = placebo (inactive treatment) arm, 0 = active LSD (10 ug) arm.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (active LSD arm)",
      notes = paste(
        "Time-fixed per subject. Selects between the active effect-compartment",
        "sigmoid-Emax model with E0 Active and active residual error (PLACEBO = 0)",
        "and the decoupled exponential placebo model with E0 Placebo, PMAX, TPL",
        "and placebo residual error (PLACEBO = 1), matching Figure 5(a) vs 5(b)",
        "and Table S3."
      ),
      source_name = "Group (LSD vs placebo)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lysergide", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lysergide", units = "ug", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "lysergide", units = "ug/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "25-56 years",
    age_median = "36.3 years (SD 7.2, placebo); 37.4 years (SD 9.2, LSD)",
    weight_range = "55-129 kg",
    weight_median = "83.3 kg (SD 13.7, placebo); 85.1 kg (SD 14.9, LSD)",
    bmi_range = "19-39 kg/m^2",
    bmi_median = "25.9 kg/m^2 (placebo); 26.4 kg/m^2 (LSD)",
    sex_female_pct = 0,
    disease_state = "healthy adult male volunteers",
    dose_range = "Single 10 ug sublingual dose of LSD (n = 40; 39 with PK samples) or matched placebo (n = 40).",
    regions = "New Zealand (University of Auckland Clinical Research Centre)",
    notes = paste(
      "Phase 1 double-blind placebo-controlled parallel-groups trial (MDLSD,",
      "ANZCTR 381476; Table S1 demographics). Heart rate was recorded at",
      "baseline (0 h) and at 0.5, 1, 2, 4 and 6 h post-dose."
    )
  )

  ini({
    # PK layer (Table 1; identical to Morse_2025_lysergide)
    lcl <- log(7.78); label("Apparent elimination clearance CL/F for a 70 kg adult (L/h)") # Table 1: CL = 7.78 L/h/70 kg (95% CI 6.75, 8.77)
    lvc <- log(32.9); label("Apparent central volume of distribution V1/F for a 70 kg adult (L)") # Table 1: V1 = 32.9 L/70 kg (95% CI 30.1, 36.0)
    lthalf_abs <- log(0.47); label("First-order absorption half-life T1/2 ABS (h)") # Table 1: T_ABS = 0.47 h (95% CI 0.36, 0.57)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F (unitless)") # Methods Eq. 1: fixed at 3/4
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1/F (unitless)") # Methods Eq. 1: fixed at 1

    # Heart-rate PD layer (Supplementary Table S3, 'Pharmacodynamics - Heart Rate')
    le0 <- log(63.1); label("Baseline heart rate E0, active LSD arm (beats/min)") # Table S3 HR: E0 Active = 63.1 bpm (95% CI 60.1, 66.2)
    le0_placebo <- log(62.1); label("Baseline heart rate E0, placebo arm (beats/min)") # Table S3 HR: E0 Placebo = 62.1 bpm (95% CI 58.4, 64.7)
    lec50 <- log(0.27); label("Effect-site LSD concentration at 50% of Emax, C50 (ug/L)") # Table S3 HR: C50 = 0.27 ug/L (95% CI 0.04, 0.45)
    lemax <- log(99.6); label("Maximal LSD effect on heart rate, Emax (beats/min)") # Table S3 HR: EMAX = 99.6 bpm (95% CI 3.04, 120)
    hill <- 2.6; label("Hill steepness exponent of the heart-rate sigmoid-Emax curve (unitless)") # Table S3 HR: Hill = 2.6 (95% CI 2.3, 14.9)
    lke0 <- log(log(2) / 7.9); label("Effect-compartment equilibration rate constant keq = ln(2)/T1/2eq (1/h)") # Table S3 HR: T1/2 eq = 7.9 h (95% CI 1.5, 8); Eq. 2
    lpmax <- log(1.3); label("Maximal placebo effect on heart rate, PMAX (beats/min)") # Table S3 HR: PMAX = 1.3 bpm (95% CI 0.01, 3.1)
    lthalf_onset <- log(0.02); label("Onset half-time for heart-rate placebo effect, TPL (h)") # Table S3 HR: TPL = 0.02 h (bootstrap median 0.02 h; 95% CI not reported)

    # PK population parameter variability (Table 1; omega^2 = PPV^2)
    etalcl ~ 0.1369 # Table 1: CL PPV = 0.37 -> 0.37^2
    etalvc ~ 0.1089 # Table 1: V1 PPV = 0.33 -> 0.33^2
    etalthalf_abs ~ 0.1521 # Table 1: T_ABS PPV = 0.39 -> 0.39^2
    etaRUV ~ 0.0256 # Table 1: PK RUV PPV = 0.16 -> 0.16^2

    # Heart-rate PD population parameter variability (Table S3 HR; omega^2 = PPV^2)
    etale0 ~ 0.0169 # Table S3 HR: E0 Active PPV = 0.13 -> 0.13^2
    etale0_placebo ~ 0.0289 # Table S3 HR: E0 Placebo PPV = 0.17 -> 0.17^2
    etalec50 ~ 0.000016 # Table S3 HR: C50 PPV = 0.004 -> 0.004^2
    etalemax ~ 0.000016 # Table S3 HR: EMAX PPV = 0.004 -> 0.004^2
    etaRUV_hr ~ 0.16 # Table S3 HR: active RUV PPV = 0.4 -> 0.4^2 (Eq. 6)
    etaRUV_hr_placebo ~ 0.0225 # Table S3 HR: placebo RUV PPV = 0.15 -> 0.15^2 (Eq. 6)

    # Residual errors (Table 1 for PK; Table S3 HR for active and placebo HR)
    propSd <- 0.146; label("Proportional residual error SD, plasma LSD (fraction)") # Table 1: 14.6%
    addSd <- 0.001; label("Additive residual error SD, plasma LSD (ug/L)") # Table 1: 0.001 ug/L
    propSd_hr <- 0.073; label("Proportional residual error SD, active heart rate (fraction)") # Table S3 HR: 7.3%
    addSd_hr <- 0.005; label("Additive residual error SD, active heart rate (beats/min)") # Table S3 HR: 0.005 bpm
    propSd_hr_placebo <- 0.078; label("Proportional residual error SD, placebo heart rate (fraction)") # Table S3 HR: 7.8%
    addSd_hr_placebo <- 0.006; label("Additive residual error SD, placebo heart rate (beats/min)") # Table S3 HR: 0.006 bpm
  })

  model({
    # 1. PK allometric scaling and individual parameters (Eqs. 1, 5)
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_vc <- (WT / 70)^cov_wt_vc

    cl <- exp(lcl + etalcl) * fsize_cl
    vc <- exp(lvc + etalvc) * fsize_vc
    tabs <- exp(lthalf_abs + etalthalf_abs)
    ka <- log(2) / tabs
    kel <- cl / vc

    # 2. Effect-compartment equilibration rate (Eq. 2)
    ke0 <- exp(lke0)

    # 3. PK and effect-compartment ODEs
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc
    d/dt(effect) <- ke0 * (Cc - effect)

    # 4. Individual PD parameters (Eqs. 3-5)
    e0_active <- exp(le0 + etale0)
    e0_placebo <- exp(le0_placebo + etale0_placebo)
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax + etalemax)
    pmax <- exp(lpmax)
    kpl <- log(2) / exp(lthalf_onset)

    # Guard against tiny negative ODE noise before non-integer Hill power
    effect_pos <- max(effect, 0)
    hr_active <- e0_active + emax * effect_pos^hill / (ec50^hill + effect_pos^hill)
    hr_placebo <- e0_placebo + pmax * (1 + exp(-kpl * t))
    hr <- (1 - PLACEBO) * hr_active + PLACEBO * hr_placebo

    # 5. Residual errors with BSV on RUV (Eqs. 6-7)
    ruv_scale <- exp(etaRUV)
    propSd_i <- propSd * ruv_scale
    addSd_i <- addSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)

    ruv_scale_hr_active <- exp(etaRUV_hr)
    ruv_scale_hr_placebo <- exp(etaRUV_hr_placebo)
    ruv_scale_hr <- (1 - PLACEBO) * ruv_scale_hr_active + PLACEBO * ruv_scale_hr_placebo
    propSd_hr_i <- ((1 - PLACEBO) * propSd_hr + PLACEBO * propSd_hr_placebo) * ruv_scale_hr
    addSd_hr_i <- ((1 - PLACEBO) * addSd_hr + PLACEBO * addSd_hr_placebo) * ruv_scale_hr
    hr ~ add(addSd_hr_i) + prop(propSd_hr_i)
  })
}
