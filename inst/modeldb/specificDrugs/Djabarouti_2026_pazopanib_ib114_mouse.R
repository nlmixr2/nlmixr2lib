Djabarouti_2026_pazopanib_ib114_mouse <- function() {
  description <- "Preclinical (mouse, IB114 myxofibrosarcoma cell-line-derived xenograft). Population Gompertz tumour growth model with covariates (Djabarouti 2026), V(t) = V0 * exp((alpha / beta) * (1 - exp(-beta * t))), fitted jointly to two vehicle-control cohorts and to pazopanib 40 or 80 mg/kg orally twice daily in female Rag-gamma2C-null mice. The treatment group (control cohort 1 reference; control cohort 2, pazopanib 40 mg/kg BID, pazopanib 80 mg/kg BID) shifts log(alpha), and the per-animal steady-state tumour-to-blood pazopanib concentration ratio (0 for vehicle controls) acts log-linearly on beta. The observed tumour volume at treatment initiation (TUM_VOL) is the initial condition; time is days since treatment initiation."
  reference <- paste(
    "Djabarouti S, Laroche A, Perret R, Andrieu M, Verbeke S, Guyon J, Mora P,",
    "Giese A, Titier K, Ducint D, Bouchet S, Molimard M, Collin A, Italiano A.",
    "Quantification of pazopanib in sarcoma models: comparative",
    "exposure-response analysis and tumor growth modeling in two soft-tissue",
    "sarcoma subtypes. Cancer Chemother Pharmacol. 2026;96(1):140.",
    "doi:10.1007/s00280-026-04996-5."
  )
  vignette <- "Djabarouti_2026_pazopanib_mouse"
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; pazopanib enters through the DOSE_PAZOPANIB_MGKG group covariate and the TUMOR_TO_BLOOD_RATIO covariate)",
    concentration = "mm^3 (caliper tumour volume, (a^2 * b) / 2; not a drug concentration)"
  )

  covariateData <- list(
    TUM_VOL = list(
      description = "Observed tumour volume at treatment initiation; initial condition of the tumor_size state.",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Djabarouti 2026 Methods 'Tumor growth modeling': the volume at treatment initiation was 'included as a regressor in all tested models', V0_hat_j = V0_j + e0 with e0 a zero-mean normal deviation whose estimated SD is not reported (Table S5 gives no value), so the packaged model uses the observed V0 directly.",
      source_name = "V0"
    ),
    DOSE_PAZOPANIB_MGKG = list(
      description = "Pazopanib dose per administration of the animal's treatment group (mg/kg, given orally twice daily); 0 for vehicle controls. Selects the categorical treatment-group effect on log(alpha).",
      units = "mg/kg",
      type = "continuous",
      notes = paste(
        "Djabarouti 2026 Table S5 'theta alpha, group' levels: pazopanib 40 mg/kg BID (-0.14) and pazopanib 80 mg/kg BID (-0.029). Only the levels 0, 40 and 80 are defined; any other value takes no group shift.",
        "Reference as the source reports it: 0 mg/kg (vehicle) in control cohort 1."
      ),
      source_name = "group"
    ),
    STUDY_DJABAROUTI2026EXP2 = list(
      description = "1 = animal belongs to the second IB114 experiment (the one testing pazopanib 80 mg/kg BID); 0 = first experiment (pazopanib 40 mg/kg BID). Combined with DOSE_PAZOPANIB_MGKG = 0 it selects the 'control 2' group.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (experiment 1; its vehicle group 'control 1' is the alpha reference)",
      notes = "Djabarouti 2026 Table S5 footnote: 'control 2 is the control arm of the pazopanib group treated with 80 mg/kg BID'; theta alpha for control 2 = -0.012. The indicator has no effect on pazopanib-treated animals, whose shift is the dose-level effect.",
      source_name = "control 2"
    ),
    TUMOR_TO_BLOOD_RATIO = list(
      description = "Per-animal ratio of the whole-tumour pazopanib concentration to the concurrent blood pazopanib concentration, both at steady state 3 h after the morning dose (approximately blood Cmax); 0 for vehicle controls.",
      units = "(unitless)",
      type = "continuous",
      notes = paste(
        "Djabarouti 2026 Methods 'PK study': Ctumor (ug/g, tissue density 1 g/mL assumed) / blood Cmax (ug/mL), measured once per animal at the study endpoint. Table 1: median [Q1; Q3] 0.0624 [0.0461; 0.207] at 40 mg/kg BID and 0.32 [0.27; 0.57] at 80 mg/kg BID (mean 0.14 and 0.44). Enters as log(beta) = log(beta_pop) + 1.06 * ratio (Table S5 footnote b).",
        "Reference as the source reports it: 0 (vehicle controls; no drug)."
      ),
      source_name = "tumor-to-blood ratio"
    )
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "IB114 xenograft tumour volume",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female Rag-gamma2C-null, subcutaneous IB114 MFS cell-line-derived xenograft)",
    n_subjects = 35L,
    n_studies = 2L,
    age_range = "4-5 weeks at the start of the in vivo experiments",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = NA,
    disease_state = "Myxofibrosarcoma (MFS), human cell-line-derived xenograft IB114 injected subcutaneously in the right flank; randomised at a tumour volume of approximately 100 mm^3",
    dose_range = "Vehicle (0.9% NaCl orally), pazopanib 40 mg/kg orally twice daily (experiment 1) or pazopanib 80 mg/kg orally twice daily (experiment 2)",
    regions = "France (Bordeaux; study approved by the Institut Bergonie review board)",
    notes = "Djabarouti 2026 Table 2: 16 pooled controls (control 1 + control 2), 11 mice at 40 mg/kg BID and 8 at 80 mg/kg BID. Two experiments, each with its own vehicle group. Tumours were measured every 2-3 days by caliper until the 2000 mm^3 endpoint. Blood pazopanib AUCtau at steady state: 166 +/- 55.6 mg/L*h (40 mg/kg BID) and 308.57 +/- 120.9 mg/L*h (80 mg/kg BID) (Table 1)."
  )

  ini({
    # Gompertz fixed effects and covariate effects (Djabarouti 2026 Table S5,
    # IB114 block, and its footnotes a and b; Monolix SAEM, MonolixSuite 2020R1).
    lkgrow_gompertz <- log(0.28)
    label("Gompertz initial tumour growth rate alpha, control cohort 1 (1/day)") # Table S5 IB114 'alpha (day-1)' fixed effect = 0.28 (RSE 5.95%)
    cov_study_exp2_kgrow_gompertz <- -0.012
    label("Log-scale shift in alpha for control cohort 2 (unitless)") # Table S5 IB114 'theta alpha, group' alpha-group control 2 = -0.012 (RSE 57.9%)
    cov_dose40_kgrow_gompertz <- -0.14
    label("Log-scale shift in alpha for pazopanib 40 mg/kg BID (unitless)") # Table S5 IB114 'theta alpha, group' pazopanib 40 mg/kg BID = -0.14 (RSE 40%)
    cov_dose80_kgrow_gompertz <- -0.029
    label("Log-scale shift in alpha for pazopanib 80 mg/kg BID (unitless)") # Table S5 IB114 'theta alpha, group' pazopanib 80 mg/kg BID = -0.029 (RSE 59.9%)
    lkdecay_growth <- log(0.024)
    label("Gompertz decay rate of the growth rate beta at a tumour-to-blood ratio of 0 (1/day)") # Table S5 IB114 'beta (day -1)' fixed effect = 0.024 (RSE 16.8%)
    cov_tbr_kdecay_growth <- 1.06
    label("Log-linear effect of the tumour-to-blood concentration ratio on beta, per unit of ratio (unitless)") # Table S5 IB114 'theta beta, tumor-to-blood ratio' = 1.06 (RSE 36.7%)

    # IIV: Table S5 omega = SD of the log-normal random effect; variance = omega^2.
    etalkgrow_gompertz ~ 0.009409 # Table S5 IB114 omega alpha = 0.097 (SD)
    etalkdecay_growth ~ 0.0625 # Table S5 IB114 omega beta = 0.25 (SD)

    # Residual error: Vj = V_hat_j * (1 + e), proportional (Methods).
    propSd <- 0.26
    label("Proportional residual error on tumour volume (fraction)") # Table S5 IB114 error-model parameter b = 0.26 (RSE 4.94%)
  })

  model({
    # Treatment-group indicators (Table S5 footnote a): control 1 is the
    # reference; control 2 is the vehicle group of the 80 mg/kg experiment.
    grp_ctrl2 <- 0
    if (DOSE_PAZOPANIB_MGKG == 0 & STUDY_DJABAROUTI2026EXP2 == 1) grp_ctrl2 <- 1
    grp_dose40 <- 0
    if (DOSE_PAZOPANIB_MGKG == 40) grp_dose40 <- 1
    grp_dose80 <- 0
    if (DOSE_PAZOPANIB_MGKG == 80) grp_dose80 <- 1

    kgrow_gompertz <- exp(lkgrow_gompertz + cov_study_exp2_kgrow_gompertz * grp_ctrl2 + cov_dose40_kgrow_gompertz * grp_dose40 + cov_dose80_kgrow_gompertz * grp_dose80 + etalkgrow_gompertz)
    kdecay_growth <- exp(lkdecay_growth + cov_tbr_kdecay_growth * TUMOR_TO_BLOOD_RATIO + etalkdecay_growth)

    # Gompertz growth; the ODE form of V(t) = V0 * exp((alpha / beta) *
    # (1 - exp(-beta * t))) with t = time since treatment initiation.
    tumor_size(0) <- TUM_VOL
    d/dt(tumor_size) <- kgrow_gompertz * exp(-kdecay_growth * t) * tumor_size

    tumor_size ~ prop(propSd)
  })
}
