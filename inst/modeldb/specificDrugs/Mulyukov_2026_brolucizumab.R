Mulyukov_2026_brolucizumab <- function() {
  description <- "Joint population PK/PD model of intravitreal anti-VEGF treatment (brolucizumab, aflibercept or ranibizumab) on central subfield thickness (CSFT, um) and best-corrected visual acuity (BCVA, ETDRS letters) in treatment-naive adults with neovascular age-related macular degeneration (Mulyukov 2026). Vitreous PK is one compartment (4 mL) with drug-specific first-order elimination; the vitreous concentration is converted to nM with each drug's molecular weight. CSFT = Rnorm + Rfluid * r(t), where the relative disease-related thickness r(t) follows a generalized logistic growth model (beta = 2) whose carrying capacity is lowered by a drug-specific Emax * C / (EC50 + C) effect with a common EC50. BCVA is driven by the CSFT reduction 1 - r(t) through an effect compartment E(t): BCVA = 100 * expit(logit(baseline BCVA / 100) + Vmax * E^gamma). Baseline CSFT is a covariate on Rfluid; baseline BCVA and age are covariates on Vmax; the BCVA residual SD carries its own IIV and a baseline-BCVA covariate. The treated drug is selected by the TRT_BROLUCIZUMAB / TRT_AFLIBERCEPT / TRT_RANIBIZUMAB indicators."
  reference <- "Mulyukov Z, et al. Alternative posology for brolucizumab: a 6-week loading regimen is as effective as a 4-week regimen for the treatment of nAMD. BMJ Open Ophthalmol. 2026;11(2):e002660. doi:10.1136/bmjophth-2025-002660. PMID: 42276734. PMCID: PMC13264847."
  vignette <- "Mulyukov_2026_brolucizumab"

  paper_specific_compartments <- c("r_fluid")
  paper_specific_parameters <- c("lrfluid", "lrnorm", "pow_r_fluid_growth", "pow_effect_bcva")

  # Emax is drug specific (three typical values) but carries one common IIV.
  paper_specific_etas <- c("etalemax", "etaruv_bcva")

  units <- list(
    time = "day",
    dosing = "mg (intravitreal injection into the vitreous compartment)",
    concentration = "Cc in mg/L (vitreous); Cc_nM in nM drives the drug effect",
    csft = "um",
    bcva = "ETDRS letters (0-100)"
  )
  dosing <- "vitreous"

  compartmentData <- list(
    vitreous = list(
      analyte = "anti-VEGF drug (brolucizumab, aflibercept or ranibizumab)",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    ),
    r_fluid = list(
      analyte = "relative disease-related retinal thickness r(t)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect = list(
      analyte = "delayed CSFT reduction E(t) driving BCVA",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CENTRAL_SUBFIELD_THICKNESS_BL = list(
      description = "Baseline central subfield (foveal) thickness measured by optical coherence tomography",
      units = "um",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Power covariate on the baseline disease-related thickness Rfluid, as (max(CENTRAL_SUBFIELD_THICKNESS_BL - 240, 1) / 200)^0.92 (supplement page 3, with the misprinted parenthesis corrected; see the vignette Errata).",
      source_name = "BLFT"
    ),
    SCORE_BCVA = list(
      description = "Baseline best-corrected visual acuity",
      units = "ETDRS letters",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject (must lie strictly between 0 and 100). Sets the logit-scale baseline of the BCVA output, is a linear covariate on Vmax as (SCORE_BCVA - 60) / 60, and an exponential covariate on the individual BCVA residual SD as exp(-0.63 * (SCORE_BCVA - 60) / 60).",
      source_name = "BLVA"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Linear covariate on Vmax as (AGE - 77) / 77.",
      source_name = "AGE"
    ),
    TRT_BROLUCIZUMAB = list(
      description = "Subject treated with intravitreal brolucizumab",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = brolucizumab. Selects the brolucizumab vitreous half-life (4.3 days, fixed), molecular weight (26281 g/mol) and Emax (1.28). At most one TRT_* indicator may be 1; all 0 = untreated (no drug in the vitreous).",
      source_name = "drug (brolucizumab arm)"
    ),
    TRT_AFLIBERCEPT = list(
      description = "Subject treated with intravitreal aflibercept",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = aflibercept. Selects the aflibercept vitreous half-life (5.9 days), molecular weight (115 kDa) and Emax (1.16).",
      source_name = "drug (aflibercept arm)"
    ),
    TRT_RANIBIZUMAB = list(
      description = "Subject treated with intravitreal ranibizumab",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = ranibizumab. Selects the ranibizumab vitreous half-life (8.6 days, fixed), molecular weight (48.35 kDa) and Emax (0.88).",
      source_name = "drug (ranibizumab arm)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2100L,
    n_studies = 4L,
    age_range = "not reported; covariate centred at 77 years",
    weight_range = NULL,
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = "Treatment-naive neovascular (wet) age-related macular degeneration.",
    dose_range = "Single or repeated intravitreal injections: brolucizumab 0.5, 3, 4.5 or 6 mg; aflibercept 2 mg q8w after 3 monthly loading doses; ranibizumab 0.5 mg single dose (supplement eTable 1).",
    regions = "Multinational.",
    notes = "Pooled from the phase I/II SEE (N = 194), phase II OSPREY (N = 89) and phase III HAWK (N = 1078) and HARRIER (N = 739) trials (Methods 'Clinical data'; supplement eTable 1). Demographics are not tabulated in the paper; the covariate centring values are baseline CSFT 240/200 um, baseline BCVA 60 letters and age 77 years."
  )

  ini({
    # Vitreous PK (supplement page 4, 'Model parameter estimates')
    lv_vitreous <- fixed(log(0.004)); label("Vitreous volume (L)") # supplement p4 'Vitreous volume, mL' 4 (0, fixed)
    lthalf_brolucizumab <- fixed(log(4.3)); label("Vitreous elimination half-life of brolucizumab (day)") # supplement p4 'T1/2 brolucizumab' 4.3 (0, fixed)
    lthalf_aflibercept <- log(5.9); label("Vitreous elimination half-life of aflibercept (day)") # supplement p4 'T1/2 aflibercept' 5.9 (2.0)
    lthalf_ranibizumab <- fixed(log(8.6)); label("Vitreous elimination half-life of ranibizumab (day)") # supplement p4 'T1/2 ranibizumab' 8.6 (0, fixed)

    # Drug effect on CSFT
    lemax_brolucizumab <- log(1.28); label("Maximal drug effect on the r(t) carrying capacity, brolucizumab (unitless)") # supplement p4 'Emax brolucizumab' 1.28 (3.1)
    lemax_aflibercept <- log(1.16); label("Maximal drug effect on the r(t) carrying capacity, aflibercept (unitless)") # supplement p4 'Emax aflibercept' 1.16 (3.8)
    lemax_ranibizumab <- log(0.88); label("Maximal drug effect on the r(t) carrying capacity, ranibizumab (unitless)") # supplement p4 'Emax ranibizumab' 0.88 (11)
    lec50 <- log(60); label("Vitreous concentration at half-maximal effect, common to all drugs (nM)") # supplement p4 'EC50, nM' 60 (7.0)

    # CSFT model
    lrnorm <- log(222); label("Normal retinal thickness Rnorm (um)") # supplement p4 'Rnorm, um' 222 (0.4)
    lrfluid <- log(221); label("Baseline disease-related thickness Rfluid at baseline CSFT 440 um (um)") # supplement p4 'Rfluid, um' 221 (0.5)
    lkgrow_r_fluid <- log(0.13); label("CSFT growth rate k (1/day)") # supplement p4 'CSFT growth rate k, day-1' 0.13 (4.8)
    pow_r_fluid_growth <- fixed(2); label("Generalized logistic growth exponent beta (unitless)") # supplement p4 'beta' 2.0 (0 fixed)
    cov_csft_bl_rfluid <- 0.92; label("Power exponent of baseline CSFT on Rfluid (unitless)") # supplement p4 'Baseline CSFT effect theta1 on Rfluid' 0.92 (0.60)

    # BCVA model
    lke0 <- log(0.030); label("Effect-compartment rate keff (1/day)") # supplement p4 'Effect compartment rate keff, day-1' 0.030 (10)
    vmax_bcva <- 0.53; label("Maximal BCVA improvement on the logit scale Vmax (unitless)") # supplement p4 'BCVA improvement Vmax' 0.53 (3.8)
    pow_effect_bcva <- 0.65; label("Exponent of E(t) in the BCVA model (unitless)") # supplement p4 'gamma' 0.65 (2.3)
    cov_score_bcva_vmax <- -0.57; label("Linear effect of (baseline BCVA - 60)/60 on Vmax (unitless)") # supplement p4 'Baseline BCVA effect theta2 on Vmax' -0.57 (12)
    cov_age_vmax <- -1.14; label("Linear effect of (AGE - 77)/77 on Vmax (unitless)") # supplement p4 'Age effect theta3 on Vmax' -1.14 (13)

    # IIV. Log-normal etas: omega^2 = log(1 + CV^2) from the printed '% CV'.
    etalrnorm ~ 0.009174 # supplement p4 IIV 9.6 %CV: log(1 + 0.096^2)
    etalrfluid ~ 0.0001 # supplement p4 IIV 1.0 %CV: log(1 + 0.010^2)
    etalkgrow_r_fluid ~ 1.5446 # supplement p4 IIV 192 %CV: log(1 + 1.92^2)
    etalemax ~ 0.5636 # supplement p4 IIV 87 %CV (common to the three drug-specific Emax): log(1 + 0.87^2)
    etavmax_bcva ~ 0.4113 # supplement p4 IIV 121 %CV on an additive-normal eta: SD = 1.21 * 0.53 = 0.6413
    etalke0 ~ 4.7417 # supplement p4 IIV 1066 %CV: log(1 + 10.66^2)
    etaruv_bcva ~ 0.3894 # supplement p4 IIV 69 %CV on the BCVA residual SD: log(1 + 0.69^2)

    # Residual error
    propSd_csft <- 0.072; label("Proportional residual SD on CSFT (fraction)") # supplement p4 'SD of proportional residual error for CSFT sigma1, %' 7.2 (0.2)
    addSd_bcva <- 2.6; label("Additive residual SD on BCVA at baseline BCVA 60 letters; ETDRS letters (unitless)") # supplement p4 'SD of additive residual error on BCVA sigma2, letters' 2.6 (1.8)
    cov_score_bcva_addSd_bcva <- -0.63; label("Exponential effect of (baseline BCVA - 60)/60 on the BCVA residual SD (unitless)") # supplement p4 'Baseline BCVA effect theta4 on BCVA residuals' -0.63 (12)
  })

  model({
    # Drug selection; the TRT_* indicators are mutually exclusive
    trt <- TRT_BROLUCIZUMAB + TRT_AFLIBERCEPT + TRT_RANIBIZUMAB
    kel <- log(2) * (TRT_BROLUCIZUMAB / exp(lthalf_brolucizumab) +
      TRT_AFLIBERCEPT / exp(lthalf_aflibercept) +
      TRT_RANIBIZUMAB / exp(lthalf_ranibizumab))
    # Molecular weights (g/mol) convert mg/L to nM. Brolucizumab 26281 g/mol is
    # printed in the authors' SimBiology code (supplement 2, Drug_MW); the
    # aflibercept (115 kDa) and ranibizumab (48.35 kDa) values are not printed
    # in Mulyukov 2026 and follow Luu_2022_antiVegf_mbma.R and
    # HuttonSmith_2018_ranibizumab.R. The (1 - trt) term keeps the untreated
    # denominator nonzero; no drug is present there.
    mw <- TRT_BROLUCIZUMAB * 26281 + TRT_AFLIBERCEPT * 115000 +
      TRT_RANIBIZUMAB * 48350 + (1 - trt)

    emax <- exp(TRT_BROLUCIZUMAB * lemax_brolucizumab +
      TRT_AFLIBERCEPT * lemax_aflibercept +
      TRT_RANIBIZUMAB * lemax_ranibizumab + etalemax)
    ec50 <- exp(lec50)

    # Individual CSFT parameters (supplement p3). The printed Rfluid covariate
    # term max((BLFT - 240)/200, 1)^theta1 is a misprinted parenthesis; the
    # encoded form keeps the floor inside the difference (vignette Errata).
    r_norm_i <- exp(lrnorm + etalrnorm)
    r_fluid_bl_i <- exp(lrfluid + etalrfluid) *
      (max(CENTRAL_SUBFIELD_THICKNESS_BL - 240, 1) / 200)^cov_csft_bl_rfluid
    kgrow_r_fluid <- exp(lkgrow_r_fluid + etalkgrow_r_fluid)

    # Individual BCVA parameters (supplement p3); Vmax has an additive eta
    ke0 <- exp(lke0 + etalke0)
    vmax_i <- vmax_bcva + cov_score_bcva_vmax * (SCORE_BCVA - 60) / 60 +
      cov_age_vmax * (AGE - 77) / 77 + etavmax_bcva

    # Vitreous PK, Eq 1 (printed without the minus sign of elimination)
    v_vitreous <- exp(lv_vitreous)
    d/dt(vitreous) <- -kel * vitreous
    Cc <- vitreous / v_vitreous
    Cc_nM <- Cc * 1e6 / mw

    # Relative disease-related thickness, Eq 2
    r_fluid(0) <- 1
    d/dt(r_fluid) <- kgrow_r_fluid * r_fluid^pow_r_fluid_growth * (1 - emax * Cc_nM / (ec50 + Cc_nM) - r_fluid)
    csft <- r_norm_i + r_fluid_bl_i * r_fluid

    # Delayed CSFT reduction driving BCVA, Eq 3. r(t) cannot exceed 1, so E(t)
    # is non-negative; the floor only stops round-off from giving E^gamma = NaN.
    d/dt(effect) <- ke0 * (1 - r_fluid - effect)
    effect_pos <- effect
    if (effect < 0) {
      effect_pos <- 0
    }
    v_bcva <- log(SCORE_BCVA / (100 - SCORE_BCVA)) + vmax_i * effect_pos^pow_effect_bcva
    bcva <- 100 * exp(v_bcva) / (exp(v_bcva) + 1)
    bcva_change <- bcva - SCORE_BCVA

    # Residual error (supplement p3). The CSFT error printed as
    # (Rnorm + Rfluid * r)(1 + sigma1)epsilon is read as proportional. The BCVA
    # error is additive on the change from baseline, so it is the same additive
    # error on the absolute score.
    sd_bcva <- addSd_bcva * exp(cov_score_bcva_addSd_bcva * (SCORE_BCVA - 60) / 60 + etaruv_bcva)
    csft ~ prop(propSd_csft)
    bcva ~ add(sd_bcva)
  })
}
