Karlsson_2023_gadoxetate_human <- function() {
  description <- paste(
    "Human translational projection of the extended Patlak dynamic",
    "contrast-enhanced MRI model of hepatic gadoxetate disposition inhibited",
    "by a hepatotoxic chemokine antagonist (CKA; Equations 2-3, Table 1B,",
    "Figure 6). An individual patient's drug-free baseline hepatic uptake",
    "rate (ki,human) and biliary excretion rate (kef,human) set max_x,human,",
    "while min_x,human preserves the rat min/max fractional reduction ratio",
    "and IC50 and Hill parameters are carried unchanged from the 30-rat NLME",
    "fit (Table 1A; the authors note this is an illustrative proof-of-concept",
    "assuming species-invariant drug dose-response). Measured total spleen",
    "gadoxetate concentration (CONC_GADOXETATE_SPLEEN_MM) is converted to",
    "extracellular concentration via Ves = 0.30 (ratConv.m) and drives",
    "hepatocyte accumulation (int_liver). Default baseline parameters match",
    "illustrative chronic-liver-disease Patient P1 (Pat15 of Figure 6B and",
    "Table 1B). Deterministic typical-value model.",
    sep = " "
  )
  reference <- paste(
    "Karlsson M, Simonsson C, Dahlstrom N, Cedersund G, Lundberg P.",
    "Mathematical models for biomarker calculation of drug-induced liver",
    "injury in humans and experimental models based on gadoxetate enhanced",
    "magnetic resonance imaging. PLoS One. 2023;18(1):e0279168.",
    "doi:10.1371/journal.pone.0279168. PMID: 36608050. PMCID: PMC9821424.",
    "Published MATLAB code and individual patient fits: Zenodo archive",
    "doi:10.5281/zenodo.6671138 (CODE/Ulloa/sim and cost/ratConv.m,",
    "CODE/PLOT/Figure 6/runDrugPrediction.m, makeFigure6DR.m,",
    "Results/NILB/Rat Spleen Gd 4/Pat15/param_cost.mat).",
    "Human DCE-MRI cohort from Forsgren MF et al. PLoS One. 2014;9(4):e95700,",
    "doi:10.1371/journal.pone.0095700.",
    sep = " "
  )
  vignette <- "Karlsson_2023_gadoxetate"

  paper_specific_parameters <- c("f_extracellular_liver", "f_extracellular_spleen")

  units <- list(
    time = "s",
    dosing = "n/a (no dosing event; total spleen gadoxetate concentration is a forcing function and hypothetical CKA perpetrator dose is the covariate DOSE_CKA_MGKG in mg/kg)",
    concentration = "mmol/L"
  )

  covariateData <- list(
    DOSE_CKA_MGKG = list(
      description = paste(
        "Hypothetical human translational dose of the hepatotoxic chemokine",
        "antagonist (CKA) evaluated for personalized DILI risk prediction",
        sep = " "
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Simulated from 0 to 100 mg/kg in Figure 6B (Patient P1) and up to",
        "2000 mg/kg in Figure 6C and 6E (Patients P1-P3) to determine the",
        "maximal allowed dose before hepatic uptake rate ki falls below the",
        "normal lower limit (1.2e-3 1/s).",
        sep = " "
      ),
      source_name = "dose"
    ),
    CONC_GADOXETATE_SPLEEN_MM = list(
      description = "Measured total spleen gadoxetate concentration (human 1.5 T DCE-MRI input forcing function)",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2",
        "interpolates linearly between breath-hold MRI acquisitions, matching",
        "expConvolution.m. Divided inside model() by f_extracellular_spleen",
        "(Ves = 0.30, ratConv.m) to obtain spleen extracellular concentration Ces.",
        sep = " "
      ),
      source_name = "Cs (ratConv.m)"
    )
  )

  compartmentData <- list(
    int_liver = list(
      analyte = "gadoxetate",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    disease_state = "suspected chronic liver disease undergoing liver biopsy",
    dose_range = "clinical bolus gadoxetate injection (25 umol/kg) for 1.5 T DCE-MRI; hypothetical CKA doses 0-100 mg/kg (Fig. 6B) and 0-2000 mg/kg (Fig. 6C)",
    regions = "Sweden (Linkoping University Hospital; Dnr M72-07, NILB cohort)",
    notes = paste(
      "35 patients from a prospective chronic liver disease cohort (Forsgren",
      "et al. [ref 11]) imaged at 1.5 T up to 30 min post-injection (relaxivity",
      "6.9 s^-1 mM^-1 in blood and spleen, 10.7 s^-1 mM^-1 in liver). Baseline",
      "demographics (age, weight, sex) are not tabulated in Karlsson 2023.",
      "Default baseline parameters correspond to illustrative Patient P1",
      "(Pat15 in Zenodo); Patients P2 (2.5e-3 1/s) and P3 (1.4e-3 1/s) are",
      "reproduced by overriding lkin_liver_base (and lkbile_base). Rat",
      "dose-response parameters from Table 1A are carried over unchanged.",
      sep = " "
    )
  )

  ini({
    # Patient-specific drug-free baseline Patlak rate constants for illustrative
    # Patient P1 (Table 1B and Zenodo runDrugPrediction.m / Pat15).
    lkin_liver_base <- log(4.1e-3)
    label("Patient baseline drug-free hepatic gadoxetate uptake rate constant ki_human, Patient P1 (1/s)") # Table 1B, row P1, Current Uptake Rate = 4.1 ms^-1 = 4.1e-3 s^-1 (Zenodo Pat15 = 4.045e-3 s^-1)
    lkbile_base <- log(3.266e-4)
    label("Patient baseline drug-free hepatocyte-to-bile gadoxetate excretion rate constant kef_human, Patient P1 (1/s)") # Zenodo 10.5281/zenodo.6671138 Results/NILB/Rat Spleen Gd 4/Pat15/param_cost.mat (Patient P1 of Fig 6B / runDrugPrediction.m; not printed in main text)

    # Rat CKA dose-response parameters held unchanged from Table 1A to scale
    # min_x,human = max_x,human * (min_x,rat / max_x,rat) (Equations 2-3).
    lkin_liver_max <- fixed(log(3.2e-2))
    label("Rat reference maximum hepatic gadoxetate uptake rate constant max_i,rat from Table 1A (1/s)") # Table 1A, row ki, Max = 3.2x10^-2 s^-1
    lkin_liver_min <- fixed(log(1.4e-3))
    label("Rat reference minimum hepatic gadoxetate uptake rate constant min_i,rat from Table 1A (1/s)") # Table 1A, row ki, Min = 1.4x10^-3 s^-1
    lic50_uptake <- fixed(log(33.7))
    label("CKA dose producing half-maximal inhibition of hepatic uptake rate IC50_i from Table 1A (mg/kg)") # Table 1A, row ki, IC50 = 33.7 mg/kg
    hill_uptake <- fixed(-3.9)
    label("Hill coefficient of CKA dose-response on hepatic uptake rate Hill_i from Table 1A (unitless)") # Table 1A, row ki, Hill-Coefficient = -3.9

    lkbile_max <- fixed(log(3.5e-3))
    label("Rat reference maximum biliary gadoxetate excretion rate constant max_ef,rat from Table 1A (1/s)") # Table 1A, row kef, Max = 3.5x10^-3 s^-1
    lkbile_min <- fixed(log(6.1e-5))
    label("Rat reference minimum biliary gadoxetate excretion rate constant min_ef,rat from Table 1A (1/s)") # Table 1A, row kef, Min = 6.1x10^-5 s^-1
    lic50_bile <- fixed(log(32.4))
    label("CKA dose producing half-maximal inhibition of biliary excretion rate IC50_ef from Table 1A (mg/kg)") # Table 1A, row kef, IC50 = 32.4 mg/kg
    hill_bile <- fixed(-3.9)
    label("Hill coefficient of CKA dose-response on biliary excretion rate Hill_ef from Table 1A (unitless)") # Table 1A, row kef, Hill-Coefficient = -3.9

    # Literature physiological volume fractions from ratConv.m.
    f_extracellular_liver <- fixed(0.23)
    label("Extracellular volume fraction of the liver Vel from literature (fraction)") # Zenodo 10.5281/zenodo.6671138 CODE/Ulloa/sim and cost/ratConv.m: Vel = 0.23
    f_extracellular_spleen <- fixed(0.30)
    label("Extracellular volume fraction of the spleen Ves from literature (fraction)") # Zenodo 10.5281/zenodo.6671138 CODE/Ulloa/sim and cost/ratConv.m: Ves = 0.30
  })

  model({
    # Total spleen gadoxetate concentration, linearly interpolated to match
    # expConvolution.m.
    linear(CONC_GADOXETATE_SPLEEN_MM)

    # Equations 2-3: translate the rat CKA dose-response curve to an individual
    # human patient by anchoring max_x,human = k_x,human and preserving the rat
    # min/max fractional reduction ratio, IC50, and Hill coefficient.
    kin_liver_max_human <- exp(lkin_liver_base)
    kin_liver_min_human <- kin_liver_max_human * (exp(lkin_liver_min) / exp(lkin_liver_max))
    ic50_uptake <- exp(lic50_uptake)
    kin_liver <- kin_liver_min_human +
      (kin_liver_max_human - kin_liver_min_human) /
        (1 + (DOSE_CKA_MGKG / ic50_uptake)^(-hill_uptake))

    kbile_max_human <- exp(lkbile_base)
    kbile_min_human <- kbile_max_human * (exp(lkbile_min) / exp(lkbile_max))
    ic50_bile <- exp(lic50_bile)
    kbile <- kbile_min_human +
      (kbile_max_human - kbile_min_human) /
        (1 + (DOSE_CKA_MGKG / ic50_bile)^(-hill_bile))

    # Human Patlak ODE (ratConv.m): convert total spleen concentration Cs to
    # extracellular concentration Ces = Cs / Ves before driving hepatocyte uptake.
    c_es <- CONC_GADOXETATE_SPLEEN_MM / f_extracellular_spleen
    d/dt(int_liver) <- kin_liver * c_es - kbile * int_liver

    # Total liver gadoxetate concentration (mmol/L), ratConv.m 'Liver' output.
    C_liver <- f_extracellular_liver * c_es + (1 - f_extracellular_liver) * int_liver
  })
}
