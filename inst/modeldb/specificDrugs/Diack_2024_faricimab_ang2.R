Diack_2024_faricimab_ang2 <- function() {
  description <- paste(
    "Indirect-response population PK/PD model for free angiopoietin-2 (Ang-2)",
    "in the aqueous humor of adults with neovascular age-related macular",
    "degeneration (nAMD) or diabetic macular edema (DME) treated with",
    "intravitreal faricimab (Diack 2024, PK-Ang-2 model). Faricimab",
    "concentration in the vitreous humor inhibits Ang-2 production through a",
    "sigmoid function with maximal inhibition fixed at 1 (EC50 0.0835 ug/mL,",
    "Hill 0.653); Ang-2 is eliminated first-order (kout 0.708 1/day). The",
    "typical baseline is 12.1 ng/L and is replaced by the patient's observed",
    "baseline when one was measured. Additive residual error differs between",
    "phase 2 (2.24 ng/L) and phase 3 (3.9 ng/L) assays. PD-only: the vitreous",
    "faricimab concentration Cvitreous (ug/mL) is an input, normally supplied",
    "by the packaged PK model Diack_2024_faricimab (combine the two with",
    "rxode2::rxAppendModel()).",
    sep = " "
  )
  reference <- paste(
    "Diack C, Avery RL, Cheung CMG, Csaky KG, Gibiansky L, Jaminion F,",
    "Gibiansky E, Sickert D, Stoilov I, Cosson V, Bogman K. Ocular",
    "Pharmacodynamics of Intravitreal Faricimab in Patients With Neovascular",
    "Age-Related Macular Degeneration or Diabetic Macular Edema. Transl Vis Sci",
    "Technol. 2024;13(11):13. doi:10.1167/tvst.13.11.13. PMID: 39535745.",
    "PMCID: PMC11562974. PK structure from Diack et al. (2024) Transl Vis Sci",
    "Technol 13(11):14, doi:10.1167/tvst.13.11.14; see",
    "modellib('Diack_2024_faricimab').",
    sep = " "
  )
  vignette <- "Diack_2024_faricimab_pd"
  units <- list(
    time = "day",
    dosing = "none (PD-only; vitreous faricimab concentration Cvitreous is an input)",
    concentration = "ng/L (free Ang-2 in aqueous humor); input Cvitreous in ug/mL"
  )
  dosing <- character(0)

  # Cvitreous (faricimab concentration in the vitreous humor, ug/mL) is
  # supplied by the upstream PK model Diack_2024_faricimab or by the data.
  depends <- "Cvitreous"
  paper_specific_compartments <- c("ang2")

  compartmentData <- list(
    ang2 = list(
      analyte = "free angiopoietin-2 (Ang-2)",
      units = "ng/L",
      specimen = "aqueous humour",
      verified = TRUE
    )
  )

  covariateData <- list(
    ANG2_AQUEOUS_HUMOUR_BL = list(
      description = "Observed baseline (pre-dose) free angiopoietin-2 concentration in aqueous humor",
      units = "ng/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Results ('observed baseline values of VEGF-A and Ang-2 in AH were used to predict the respective baseline parameters'): used as the individual baseline when measured. Table 3 reports no random effect on the observed baseline, so it enters without one. Ignored when ANG2_AQUEOUS_HUMOUR_BL_MISSING = 1. Mean 11.4 ng/L (SD 9.95) in the Ang-2 data set; DME 13.4, nAMD 8.11 (Supplementary Table S3). NONMEM data item BASE5.",
      source_name = "BASE5"
    ),
    ANG2_AQUEOUS_HUMOUR_BL_MISSING = list(
      description = "Missing observed baseline aqueous-humor Ang-2 indicator (1 = not measured, 0 = measured)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline measured)",
      notes = "Results ('The predicted baseline values ... were estimated for patients who had missing baseline values'): when 1, the individual baseline is the typical value 12.1 ng/L (Table 3 theta17); Table 3 reports no IIV on it. Set to 1 for a virtual patient without a measured baseline.",
      source_name = "BASE5 missing"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 study indicator (1 = phase 3 trial, 0 = phase 2 trial)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 2)",
      notes = "Selects the additive residual SD (Table 3 theta20 phase 3 = 3.9 ng/L, theta21 phase 2 = 2.24 ng/L): phase 2 used a non-validated chip immunoassay (LLOQ 2.24 pg/mL) and phase 3 a validated SIMOA assay (LLOQ 4.04 pg/mL). Touches no structural parameter.",
      source_name = "phase"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 225L,
    n_observations = "1025 aqueous-humor free Ang-2 concentrations (356 phase 2, 669 phase 3); 639 (62.3%) BLQ, handled by the M3 method (Results, Supplementary Table S1)",
    n_studies = 7L,
    age_range = "mean 67.1 years (SD 12.4); DME 60.5 (10.2), nAMD 77.5 (7.37) (Supplementary Table S3)",
    weight_range = "mean 87.5 kg (SD 20.9) (Supplementary Table S3)",
    sex_female_pct = 45.3,
    disease_state = "Diabetic macular edema (DME, n = 138, 61.3%) and neovascular age-related macular degeneration (nAMD, n = 87, 38.7%) (Supplementary Table S5).",
    dose_range = "Intravitreal faricimab 1.5 mg (n = 22, phase 2) or 6 mg (n = 203) Q4W, Q8W, Q12W or Q16W.",
    regions = "Global multinational phase 2 (AVENUE, BOULEVARD, STAIRWAY) and phase 3 (TENAYA, LUCERNE, YOSEMITE, RHINE) trials.",
    ada_positive_pct = 8,
    notes = "Phase 2 contributed 68 patients and phase 3 157 patients (Supplementary Table S3). Free Ang-2 was measured after immunodepletion of faricimab-bound Ang-2 by a chip immunoassay in phase 2 (LLOQ 2.24 pg/mL) and a validated SIMOA assay in phase 3 (LLOQ 4.04 pg/mL). Vitreous faricimab concentrations were the individual predictions of the companion population PK model (sequential approach)."
  )

  ini({
    # Structural PD parameters (Table 3, final PK-Ang-2 model; the theta
    # numbering continues from the companion PK model's theta1-theta14).
    lkout <- log(0.708); label("First-order elimination rate constant of free Ang-2 from aqueous humor kout (1/day)") # Table 3 theta16: kout = 0.708 1/day (RSE 7.84%)
    lrbase_ang2 <- log(12.1); label("Typical baseline free Ang-2 in aqueous humor, missing observed baseline (ng/L)") # Table 3 theta17: BASE = 12.1 ng/L (RSE 12.1%)
    lec50 <- log(0.0835); label("Vitreous faricimab concentration giving half-maximal inhibition of Ang-2 production EC50 (ug/mL)") # Table 3 theta18: EC50 = 0.0835 ug/mL (RSE 3.4%)
    hill <- 0.653; label("Hill coefficient of the sigmoid inhibition (unitless)") # Table 3 theta19: Hill = 0.653 (RSE 3.79%)
    limax <- fixed(log(1)); label("Maximal fractional inhibition of Ang-2 production Imax (fraction)") # Table 4 footnote: 'EMAX = 1'; not estimated (absent from Table 3)

    # Inter-individual variability (Table 3; CV = 100 * sqrt(omega2)).
    etalkout ~ 0.807 # Table 3 Omega(1,1) omega2 kout = 0.807 (RSE 8.12%, CV 89.8%, shrinkage 66.7%)
    etalec50 ~ 5.76 # Table 3 Omega(2,2) omega2 EC50 = 5.76 (RSE 8.11%, CV 240.1%, shrinkage 45.6%)
    etahill ~ 0.0845 # Table 3 Omega(3,3) omega2 Hill = 0.0845 (RSE 18.4%, CV 29.1%, shrinkage 77.7%)

    # Residual error: additive, assay/phase specific (Table 3 theta20-theta21).
    addSd_ang2_phase3 <- 3.9; label("Additive residual SD of free Ang-2, phase 3 SIMOA assay (ng/L)") # Table 3 theta20: sigma Ang-2 add,Phase 3 = 3.9 (RSE 0.977%)
    addSd_ang2_phase2 <- 2.24; label("Additive residual SD of free Ang-2, phase 2 chip assay (ng/L)") # Table 3 theta21: sigma Ang-2 add,Phase 2 = 2.24 (RSE 2.21%)
  })

  model({
    # 1. Individual baseline (Results 'PKPD Models'): the observed baseline
    #    when measured, otherwise the typical value.
    rbase <- exp(lrbase_ang2) * ANG2_AQUEOUS_HUMOUR_BL_MISSING +
      ANG2_AQUEOUS_HUMOUR_BL * (1 - ANG2_AQUEOUS_HUMOUR_BL_MISSING)

    # 2. Individual PD parameters (Table 3).
    kout <- exp(lkout + etalkout)
    kin <- rbase * kout
    ec50 <- exp(lec50 + etalec50)
    imax <- exp(limax)
    hill_i <- hill * exp(etahill)

    # 3. Sigmoid inhibition of production by the vitreous faricimab
    #    concentration (Equation 2).
    eff <- imax * Cvitreous^hill_i / (ec50^hill_i + Cvitreous^hill_i)

    # 4. Indirect-response turnover of free Ang-2 in aqueous humor (Equation 1).
    ang2(0) <- rbase
    d/dt(ang2) <- kin * (1 - eff) - kout * ang2

    addSd_ang2 <- addSd_ang2_phase2 * (1 - STUDY_PHASE3) + addSd_ang2_phase3 * STUDY_PHASE3
    ang2 ~ add(addSd_ang2)
  })
}
