Morse_2025_lysergide_anydrugeffect <- function() {
  description <- paste(
    "Effect-compartment sigmoid-Emax and placebo population PK-PD model of",
    "subjective 'feel effect' visual analogue scale (VAS, 0-100: 'Do you feel",
    "a drug effect right now?') after sublingual microdosed lysergide (LSD,",
    "10 ug) or placebo in healthy adult male volunteers (Morse 2025). The PK",
    "backbone is the one-compartment allometric model of Morse_2025_lysergide",
    "(Table 1). In the active LSD arm (PLACEBO = 0), VAS rating is E0_active +",
    "Emax * Ce^Hill / (C50^Hill + Ce^Hill) driven by an effect compartment",
    "(T1/2 eq = 0.001 h; Eqs. 2-3). In the inactive placebo arm (PLACEBO = 1),",
    "VAS rating follows the decoupled exponential placebo model E0_placebo +",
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
  paper_specific_etas <- c(
    "etaltabs",
    "etaRUV",
    "etaRUV_anydrugeffectvas",
    "etaRUV_anydrugeffectvas_placebo"
  )
  paper_specific_residual_sds <- c(
    "propSd_anydrugeffectvas_placebo",
    "addSd_anydrugeffectvas_placebo"
  )
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L",
    anydrugeffectvas = "VAS units (0-100, 'not at all' to 'extremely')"
  )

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
        "and placebo residual error (PLACEBO = 1), matching Figure 6(a) vs 6(b)",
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
      "ANZCTR 381476; Table S1 demographics). VAS 'feel effect' ratings (0-100)",
      "were collected at 0, 0.5, 1, 2, 4 and 6 h post-dose; observations",
      "greater than zero were retained for PD parameter estimation (Methods)."
    )
  )

  ini({
    # PK layer (Table 1; identical to Morse_2025_lysergide)
    lcl <- log(7.78); label("Apparent elimination clearance CL/F for a 70 kg adult (L/h)") # Table 1: CL = 7.78 L/h/70 kg (95% CI 6.75, 8.77)
    lvc <- log(32.9); label("Apparent central volume of distribution V1/F for a 70 kg adult (L)") # Table 1: V1 = 32.9 L/70 kg (95% CI 30.1, 36.0)
    lthalf_abs <- log(0.47); label("First-order absorption half-life T1/2 ABS (h)") # Table 1: T_ABS = 0.47 h (95% CI 0.36, 0.57)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F (unitless)") # Methods Eq. 1: fixed at 3/4
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1/F (unitless)") # Methods Eq. 1: fixed at 1

    # VAS 'Feel Effect' PD layer (Supplementary Table S3, 'Pharmacodynamics - VAS Feel Effect')
    le0 <- log(8.8); label("Baseline VAS 'feel effect' E0, active LSD arm; 0-100 VAS units (unitless)") # Table S3 VAS: E0 Active = 8.8 (95% CI 4.7, 10.6)
    le0_placebo <- log(4.8); label("Baseline VAS 'feel effect' E0, placebo arm; 0-100 VAS units (unitless)") # Table S3 VAS: E0 Placebo = 4.8 (95% CI 0.9, 8.7)
    lec50 <- log(0.1); label("Effect-site LSD concentration at 50% of Emax, C50 (ug/L)") # Table S3 VAS: C50 = 0.1 ug/L (95% CI 0.08, 0.13)
    lemax <- log(8.2); label("Maximal LSD effect on VAS 'feel effect', Emax; 0-100 VAS units (unitless)") # Table S3 VAS: EMAX = 8.2 (95% CI 4.4, 17.2)
    hill <- 11; label("Hill steepness exponent of the VAS 'feel effect' sigmoid-Emax curve (unitless)") # Table S3 VAS: Hill = 11 (95% CI 3.3, 15)
    lke0 <- log(log(2) / 0.001); label("Effect-compartment equilibration rate constant keq = ln(2)/T1/2eq (1/h)") # Table S3 VAS: T1/2 eq = 0.001 h (95% CI 0.001, 0.00104); Eq. 2
    lpmax <- log(4.7); label("Maximal placebo effect on VAS 'feel effect', PMAX; 0-100 VAS units (unitless)") # Table S3 VAS: PMAX = 4.7 (95% CI 2.2, 9.4)
    lthalf_onset <- log(1.1); label("Onset half-time for VAS 'feel effect' placebo effect, TPL (h)") # Table S3 VAS: TPL = 1.1 h (95% CI 0.3, 4.4)

    # PK population parameter variability (Table 1; omega^2 = PPV^2)
    etalcl ~ 0.1369 # Table 1: CL PPV = 0.37 -> 0.37^2
    etalvc ~ 0.1089 # Table 1: V1 PPV = 0.33 -> 0.33^2
    etalthalf_abs ~ 0.1521 # Table 1: T_ABS PPV = 0.39 -> 0.39^2
    etaRUV ~ 0.0256 # Table 1: PK RUV PPV = 0.16 -> 0.16^2

    # VAS 'Feel Effect' PD population parameter variability (Table S3 VAS; omega^2 = PPV^2)
    etale0 ~ 0.0001 # Table S3 VAS: E0 Active PPV = 0.01 -> 0.01^2
    etale0_placebo ~ 1.44 # Table S3 VAS: E0 Placebo PPV = 1.2 -> 1.2^2
    etalec50 ~ 0.000009 # Table S3 VAS: C50 PPV = 0.003 -> 0.003^2
    etalemax ~ 1.2769 # Table S3 VAS: EMAX PPV = 1.13 -> 1.13^2
    etaRUV_anydrugeffectvas ~ 0.000016 # Table S3 VAS: active RUV PPV = 0.004 -> 0.004^2 (Eq. 6)
    etaRUV_anydrugeffectvas_placebo ~ 0.000025 # Table S3 VAS: placebo RUV PPV = 0.005 -> 0.005^2 (Eq. 6)

    # Residual errors (Table 1 for PK; Table S3 VAS for active and placebo VAS)
    propSd <- 0.146; label("Proportional residual error SD, plasma LSD (fraction)") # Table 1: 14.6%
    addSd <- 0.001; label("Additive residual error SD, plasma LSD (ug/L)") # Table 1: 0.001 ug/L
    propSd_anydrugeffectvas <- 0.483; label("Proportional residual error SD, active VAS 'feel effect' (fraction)") # Table S3 VAS: 48.3%
    addSd_anydrugeffectvas <- 0.11; label("Additive residual error SD, active VAS 'feel effect'; 0-100 VAS units (unitless)") # Table S3 VAS: 0.11 VAS units
    propSd_anydrugeffectvas_placebo <- 0.43; label("Proportional residual error SD, placebo VAS 'feel effect' (fraction)") # Table S3 VAS: 43%
    addSd_anydrugeffectvas_placebo <- 2.3; label("Additive residual error SD, placebo VAS 'feel effect'; 0-100 VAS units (unitless)") # Table S3 VAS: 2.3 VAS units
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

    # Guard against tiny negative ODE noise before Hill power
    effect_pos <- max(effect, 0)
    vas_active <- e0_active + emax * effect_pos^hill / (ec50^hill + effect_pos^hill)
    vas_placebo <- e0_placebo + pmax * (1 + exp(-kpl * t))
    anydrugeffectvas <- (1 - PLACEBO) * vas_active + PLACEBO * vas_placebo

    # 5. Residual errors with BSV on RUV (Eqs. 6-7)
    ruv_scale <- exp(etaRUV)
    propSd_i <- propSd * ruv_scale
    addSd_i <- addSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)

    ruv_scale_vas_active <- exp(etaRUV_anydrugeffectvas)
    ruv_scale_vas_placebo <- exp(etaRUV_anydrugeffectvas_placebo)
    ruv_scale_vas <- (1 - PLACEBO) * ruv_scale_vas_active + PLACEBO * ruv_scale_vas_placebo
    propSd_vas_i <- ((1 - PLACEBO) * propSd_anydrugeffectvas +
      PLACEBO * propSd_anydrugeffectvas_placebo) * ruv_scale_vas
    addSd_vas_i <- ((1 - PLACEBO) * addSd_anydrugeffectvas +
      PLACEBO * addSd_anydrugeffectvas_placebo) * ruv_scale_vas
    anydrugeffectvas ~ add(addSd_vas_i) + prop(propSd_vas_i)
  })
}
