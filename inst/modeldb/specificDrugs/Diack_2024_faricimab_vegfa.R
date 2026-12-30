Diack_2024_faricimab_vegfa <- function() {
  description <- paste(
    "Indirect-response population PK/PD model for free vascular endothelial",
    "growth factor-A (VEGF-A) in the aqueous humor of adults with neovascular",
    "age-related macular degeneration (nAMD) or diabetic macular edema (DME)",
    "treated with intravitreal faricimab (Diack 2024, PK-VEGF-A model).",
    "Faricimab concentration in the vitreous humor inhibits VEGF-A production",
    "through a sigmoid Imax function (Imax 0.987, EC50 2.59 ug/mL); VEGF-A is",
    "eliminated first-order (kout 4.15 1/day). The typical baseline differs by",
    "disease (DME 114, nAMD 52.8 ng/L) and is replaced by the patient's observed",
    "baseline when one was measured. The Hill coefficient differs between",
    "phase 2 (1.11) and phase 3 (0.655) studies and rises with baseline VEGF-A",
    "(power 0.235, centred at 100 ng/L). PD-only: the vitreous faricimab",
    "concentration Cvitreous (ug/mL) is an input, normally supplied by the",
    "packaged PK model Diack_2024_faricimab (combine the two with",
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
    concentration = "ng/L (free VEGF-A in aqueous humor); input Cvitreous in ug/mL"
  )
  dosing <- character(0)

  # Cvitreous (faricimab concentration in the vitreous humor, ug/mL) is
  # supplied by the upstream PK model Diack_2024_faricimab or by the data.
  depends <- "Cvitreous"
  paper_specific_etas <- c("etalrbase_vegf_missing", "etarbase_vegf_obs")

  compartmentData <- list(
    vegf = list(
      analyte = "free VEGF-A",
      units = "ng/L",
      specimen = "aqueous humour",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_DME = list(
      description = "Diabetic macular edema indicator (1 = DME, 0 = neovascular age-related macular degeneration)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (nAMD)",
      notes = "Selects the disease-specific typical baseline VEGF-A (Table 1 theta17 BASE_DME = 114 ng/L; theta18 BASE_nAMD = 52.8 ng/L). Used only for patients without an observed baseline (VEGFA_AQUEOUS_HUMOUR_BASE_MISSING = 1). NONMEM data item DIS (1 = DME, 2 = nAMD; Supplementary Table S2), so DIS_DME = 2 - DIS.",
      source_name = "DIS"
    ),
    VEGFA_AQUEOUS_HUMOUR_BASE = list(
      description = "Observed baseline (pre-dose) free VEGF-A concentration in aqueous humor",
      units = "ng/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Results ('observed baseline values of VEGF-A and Ang-2 in AH were used to predict the respective baseline parameters'): the individual baseline is VEGFA_AQUEOUS_HUMOUR_BASE * exp(propSd_vegf * etarbase_vegf_obs), with the observed-baseline IIV SD tied to the residual SD (Table 1 'sigma VEGF-A = omega BASE,observed', theta23 = 0.401). Ignored when VEGFA_AQUEOUS_HUMOUR_BASE_MISSING = 1. Mean 104 ng/L (SD 110) in the VEGF-A data set; DME 135, nAMD 58 (Supplementary Table S3). NONMEM data item BASE4.",
      source_name = "BASE4"
    ),
    VEGFA_AQUEOUS_HUMOUR_BASE_MISSING = list(
      description = "Missing observed baseline aqueous-humor VEGF-A indicator (1 = not measured, 0 = measured)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline measured)",
      notes = "Results ('The predicted baseline values of VEGF-A and Ang-2 were estimated for patients who had missing baseline values'): when 1, the individual baseline is the disease-specific typical value with IIV Omega(6,6) = 0.411 (Table 1 'omega2 BASE,missing'). Set to 1 for a virtual patient whose baseline is to be drawn from the population.",
      source_name = "BASE4 missing"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 study indicator (1 = phase 3 trial, 0 = phase 2 trial)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 2)",
      notes = "Selects the Hill coefficient (Table 1 theta20 Hill Phase 2 = 1.11; theta21 Hill Phase 3 = 0.655). The PD data came only from phase 2 (AVENUE, BOULEVARD, STAIRWAY) and phase 3 (TENAYA, LUCERNE, YOSEMITE, RHINE) trials. Set to 1 for phase 3 / commercial-use simulations (the setting of Table 2).",
      source_name = "phase"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 302L,
    n_observations = "1345 aqueous-humor free VEGF-A concentrations (413 phase 2, 932 phase 3); 82 (6.1%) BLQ, handled by the M3 method (Results, Supplementary Table S1)",
    n_studies = 7L,
    age_range = "mean 66.8 years (SD 12.6); DME 60.0 (10.4), nAMD 76.9 (7.76) (Supplementary Table S3)",
    weight_range = "mean 87.2 kg (SD 21.9) (Supplementary Table S3)",
    sex_female_pct = 47.4,
    disease_state = "Diabetic macular edema (DME, n = 180, 59.6%) and neovascular age-related macular degeneration (nAMD, n = 122, 40.4%) (Supplementary Table S4).",
    dose_range = "Intravitreal faricimab 1.5 mg (n = 26, phase 2) or 6 mg (n = 276) Q4W, Q8W, Q12W or Q16W.",
    regions = "Global multinational phase 2 (AVENUE, BOULEVARD, STAIRWAY) and phase 3 (TENAYA, LUCERNE, YOSEMITE, RHINE) trials.",
    ada_positive_pct = 7.9,
    notes = "Phase 2 contributed 90 patients and phase 3 212 patients (Supplementary Table S3). Free VEGF-A was measured by a validated SIMOA immunoassay (LLOQ 1.46 pg/mL). Vitreous faricimab concentrations were the individual predictions of the companion population PK model (sequential approach)."
  )

  ini({
    # Structural PD parameters (Table 1, final PK-VEGF-A model; the theta
    # numbering continues from the companion PK model's theta1-theta14).
    lkout <- log(4.15); label("First-order elimination rate constant of free VEGF-A from aqueous humor kout (1/day)") # Table 1 theta16: kout = 4.15 1/day (RSE 8.42%)
    lrbase_vegf_dme <- log(114); label("Typical baseline free VEGF-A in aqueous humor, DME, missing observed baseline (ng/L)") # Table 1 theta17: BASE_DME = 114 ng/L (RSE 12.8%)
    lrbase_vegf_namd <- log(52.8); label("Typical baseline free VEGF-A in aqueous humor, nAMD, missing observed baseline (ng/L)") # Table 1 theta18: BASE_nAMD = 52.8 ng/L (RSE 7.47%)
    lec50 <- log(2.59); label("Vitreous faricimab concentration giving half-maximal inhibition of VEGF-A production EC50 (ug/mL)") # Table 1 theta19: EC50 = 2.59 ug/mL (RSE 3.36%)
    hill_phase2 <- 1.11; label("Hill coefficient of the sigmoid inhibition, phase 2 studies, at baseline VEGF-A 100 ng/L (unitless)") # Table 1 theta20: Hill Phase 2 = 1.11 (RSE 1.33%)
    hill_phase3 <- 0.655; label("Hill coefficient of the sigmoid inhibition, phase 3 studies, at baseline VEGF-A 100 ng/L (unitless)") # Table 1 theta21: Hill Phase 3 = 0.655 (RSE 1.07%)
    limax <- log(0.987); label("Maximal fractional inhibition of VEGF-A production Imax (fraction)") # Table 1 theta22: EMAX = 0.987 (RSE 0.0117%)
    cov_rbase_hill <- 0.235; label("Power exponent of individual baseline VEGF-A / 100 ng/L on the Hill coefficient (unitless)") # Table 1 theta24: HillBASE = 0.235 (RSE 2.08%); equation and 100 ng/L centre not printed, see vignette

    # Inter-individual variability (Table 1; CV = 100 * sqrt(omega2)).
    etalrbase_vegf_missing ~ 0.411 # Table 1 Omega(6,6) omega2 BASE,missing = 0.411 (RSE 19%, CV 64.1%, shrinkage 18.8%)
    etalec50 ~ 1.1 # Table 1 Omega(8,8) omega2 EC50 = 1.1 (RSE 4.15%, CV 105.1%, shrinkage 11.4%)
    etarbase_vegf_obs ~ fixed(1) # Table 1 Omega(7,7) omega2 BASE,observed printed without an estimate (variance 1); scaled by theta23 in model()

    # Residual error (Table 1 theta23; Sigma(3,3) printed without an estimate,
    # i.e. fixed to 1 with the SD carried by theta23). theta23 is also the SD of
    # the observed-baseline random effect ('sigma VEGF-A = omega BASE,observed').
    propSd_vegf <- 0.401; label("Proportional residual SD of free VEGF-A, also the SD of the observed-baseline random effect (fraction)") # Table 1 theta23: sigma VEGF-A = omega BASE,observed = 0.401 (RSE 1.19%)
  })

  model({
    # 1. Individual baseline (Results 'PKPD Models'): observed baseline with a
    #    random effect whose SD equals the residual SD, or, when no baseline was
    #    measured, the disease-specific typical value with its own IIV.
    rbase_typ <- exp(lrbase_vegf_dme) * DIS_DME + exp(lrbase_vegf_namd) * (1 - DIS_DME)
    rbase_obs <- VEGFA_AQUEOUS_HUMOUR_BASE * exp(propSd_vegf * etarbase_vegf_obs)
    rbase_miss <- rbase_typ * exp(etalrbase_vegf_missing)
    rbase <- rbase_miss * VEGFA_AQUEOUS_HUMOUR_BASE_MISSING + rbase_obs * (1 - VEGFA_AQUEOUS_HUMOUR_BASE_MISSING)

    # 2. Individual PD parameters (Table 1). The Hill coefficient is
    #    study-phase specific and scales with the individual baseline.
    kout <- exp(lkout)
    kin <- rbase * kout
    ec50 <- exp(lec50 + etalec50)
    imax <- exp(limax)
    hill <- (hill_phase2 * (1 - STUDY_PHASE3) + hill_phase3 * STUDY_PHASE3) * (rbase / 100)^cov_rbase_hill

    # 3. Sigmoid inhibition of production by the vitreous faricimab
    #    concentration (Equation 2).
    eff <- imax * Cvitreous^hill / (ec50^hill + Cvitreous^hill)

    # 4. Indirect-response turnover of free VEGF-A in aqueous humor (Equation 1).
    vegf(0) <- rbase
    d/dt(vegf) <- kin * (1 - eff) - kout * vegf

    vegf ~ prop(propSd_vegf)
  })
}
