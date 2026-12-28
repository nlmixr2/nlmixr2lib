Chawana_2025_VRC07523LS <- function() {
  description <- "Two-compartment population PK model with first-order subcutaneous absorption for the broadly neutralizing HIV-1 monoclonal antibody VRC07-523LS given intravenously or subcutaneously, alone or with other HIV monoclonal antibodies, in adults without HIV (Chawana 2025, primary base model without covariates). Combination vs. single administration was compared on the individual estimates outside the model."
  reference <- paste(
    "Chawana TD, Walsh SR, Stranix-Chibanda L, Chirenje ZM, Yu C, Zhang L, et al.",
    "Pharmacokinetic interaction assessment of an HIV broadly neutralizing",
    "monoclonal antibody VRC07-523LS: a cross-protocol analysis of three",
    "phase 1 trials in people without HIV.",
    "BMC Immunol. 2025;26:8.",
    "doi:10.1186/s12865-025-00687-7.",
    sep = " "
  )
  vignette <- "Chawana_2025_VRC07523LS"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "VRC07523LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "VRC07523LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC07523LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Not in the base model (Chawana 2025 Methods, popPK modeling: 'In the base popPK model, no covariates were considered'). Used only to adjust the TMLE comparison of individual parameters (Approach 1) and retained on CL, Q and Vp in the paper's supportive covariate-adjusted model (Supplementary Table S2), which is not packaged; see the vignette.",
      source_name = "baseline body weight (kg)"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance (Cockcroft-Gault, x0.85 for female sex at birth)",
      units = "mL/min",
      type = "continuous",
      notes = "TMLE adjustment covariate only (Approach 1); screened by COSSAC in Approach 2 and not retained.",
      source_name = "creatinine clearance (mL/min)"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "TMLE adjustment covariate only (Approach 1); screened by COSSAC in Approach 2 and not retained.",
      source_name = "age (years)"
    ),
    SEXF = list(
      description = "Sex assigned at birth, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "TMLE adjustment covariate only (Approach 1); screened by COSSAC in Approach 2 and not retained.",
      source_name = "sex assigned at birth (female vs. male)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 3L,
    age_range = "18-50 years (median 28 in both groups)",
    weight_range = "46-114 kg (median 71 kg combination, 76 kg single)",
    sex_female_pct = 58.2,
    disease_state = "Adults without HIV enrolled in HIV-prevention phase 1 trials",
    dose_range = "VRC07-523LS 2.5, 5 or 20 mg/kg IV, or 2.5 or 5 mg/kg SC, every 16 weeks for up to 5 doses (alone, HVTN 127/HPTN 087); 20 mg/kg IV once or twice after PGT121, PGDM1400 and/or 10-1074 (HVTN 130/HPTN 089); 20 mg/kg IV or 5 mg/kg SC up to 3 doses after PGT121.414.LS (HVTN 136/HPTN 092).",
    regions = "United States (138) and Switzerland (8)",
    n_iv = 95L,
    n_sc = 51L,
    n_single = 100L,
    n_combination = 46L,
    crcl_range = "66-220 mL/min (median 120 combination, 122 single)",
    notes = "Chawana 2025 Table 1 and Figure 1. Pooled HVTN 127/HPTN 087 (n = 100, VRC07-523LS alone), HVTN 130/HPTN 089 (n = 26) and HVTN 136/HPTN 092 (n = 20) (both combination). Female sex percentage = (24 + 61) / 146. Intramuscular-route participants of HVTN 127/HPTN 087 were excluded."
  )

  ini({
    # Chawana 2025 Table 2 (base popPK model, no covariates; Monolix 2021R2 SAEM).
    lka <- log(0.34); label("First-order SC absorption rate constant ka (1/day)") # Table 2: Ka = 0.34 /day
    lcl <- log(0.12); label("Clearance CL (L/day)") # Table 2: CL = 0.12 L/day
    lvc <- log(3.88); label("Central volume of distribution Vc (L)") # Table 2: Vc = 3.88 L
    lq <- log(0.30); label("Intercompartmental clearance Q (L/day)") # Table 2: Q = 0.30 L/day
    lvp <- log(3.60); label("Peripheral volume of distribution Vp (L)") # Table 2: Vp = 3.60 L
    lfdepot <- log(0.47); label("SC bioavailability F relative to IV (fraction)") # Table 2: F = 0.47

    # Table 2 prints omega as the SD of the log-normal random effect; variance = omega^2.
    # No random effects on ka or F (Methods, popPK modeling). No correlations reported.
    etalcl ~ 0.0841 # Table 2: omega_CL = 0.29 (SD) -> 0.29^2
    etalvc ~ 0.16 # Table 2: omega_Vc = 0.40 (SD) -> 0.40^2
    etalq ~ 0.3249 # Table 2: omega_Q = 0.57 (SD) -> 0.57^2
    etalvp ~ 0.0576 # Table 2: omega_Vp = 0.24 (SD) -> 0.24^2

    # Residual error: sum of additive and proportional variances (Monolix combined2).
    addSd <- 0.13; label("Additive residual error (ug/mL)") # Table 2: sigma1 additive = 0.13
    propSd <- 0.14; label("Proportional residual error (fraction)") # Table 2: sigma2 proportional = 0.14
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)

    # dose mg / volume L = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
