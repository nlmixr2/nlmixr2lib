Rao_2013_mecasermin <- function() {
  description <- paste(
    "One-compartment subcutaneous population PK turnover model for recombinant",
    "human insulin-like growth factor-1 (rhIGF-1; mecasermin, Increlex)",
    "accounting for both endogenous IGF-1 synthesis and exogenous subcutaneous",
    "dosing in children with Crohn's disease-induced growth failure (Rao 2013).",
    "Apparent clearance (CL = 1.61 L/h at 70 kg) scales with (WT/70)^0.75,",
    "apparent distribution volume (VD = 2.42 L at 70 kg) scales linearly with",
    "WT/70, and zero-order endogenous synthesis (Ksyn = 433 ug/h at 70 kg and",
    "PCDAI = 0) declines linearly with the Pediatric Crohn's Disease Activity",
    "Index (-6.57 ug/h per PCDAI point at 70 kg) and scales linearly with",
    "WT/70. Subcutaneous absorption is first-order (Ka = 0.10 1/h), yielding",
    "flip-flop kinetics (Ka < Kout = CL/VD). Log-normal IIV is included on CL",
    "(10.38% CV) and Ksyn (24.61% CV), with combined proportional (9.81%) and",
    "additive (28.32 ug/L) residual error.",
    sep = " "
  )
  reference <- paste(
    "Rao A, Standing JF, Naik S, Savage MO, Sanderson IR.",
    "Mathematical modelling to restore circulating IGF-1 concentrations in",
    "children with Crohn's disease-induced growth failure: a pharmacokinetic",
    "study. BMJ Open. 2013;3(5):e002737.",
    "doi:10.1136/bmjopen-2013-002737. PMID:23793696. PMCID:PMC3664353.",
    sep = " "
  )
  vignette <- "Rao_2013_mecasermin"
  units <- list(
    time          = "h",
    dosing        = "ug",
    concentration = "ug/L"
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "A priori allometric weight scaling referenced to 70 kg (Rao 2013",
        "Methods and Table 2): (WT/70)^0.75 on CL, (WT/70)^1 on VD, and",
        "(WT/70)^1 on Ksyn. Individual patient weights were not tabulated in",
        "Table 1; the 384-patient dosing-optimisation cohort covered children",
        "aged 8-14 years with Crohn's disease.",
        sep = " "
      ),
      source_name        = "WT"
    ),
    SCORE_PEDIATRIC_CDAI = list(
      description        = "Pediatric Crohn's Disease Activity Index (PCDAI; Hyams et al. 1991, range 0-100, higher = more active disease)",
      units              = "(score)",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-varying / per-occasion disease activity score (re-measured at",
        "each admission; adding PCDAI to Ksyn eliminated inter-occasion",
        "variability without worsening log-likelihood; Rao 2013 Results).",
        "Enters linearly inside weight-scaled Ksyn: max(0, 433 - 6.57 *",
        "SCORE_PEDIATRIC_CDAI) * (WT/70), anchored at SCORE_PEDIATRIC_CDAI = 0.",
        "Observed study range 10-47.5 (Table 1); dosing-optimisation",
        "simulation drew PCDAI from Uniform(0, 48). Non-negativity floor",
        "max(0, ...) is inactive across 0-65.9 and guards extreme PCDAI > 66.",
        sep = " "
      ),
      source_name        = "PCDAI"
    )
  )

  covariatesDataExcluded <- list(
    CRP = list(
      description = "C-reactive protein",
      units       = "mg/L",
      type        = "continuous",
      notes       = "Screened as a covariate in NONMEM (Methods; Peer Review Response 1) and not retained (not statistically significant)."
    ),
    ERYTHROCYTE_SEDIMENTATION_RATE = list(
      description = "Erythrocyte sedimentation rate (ESR)",
      units       = "mm/h",
      type        = "continuous",
      notes       = "Screened as a covariate in NONMEM (Methods; Peer Review Response 1) and not retained (not statistically significant)."
    ),
    AGE = list(
      description = "Chronological age",
      units       = "years",
      type        = "continuous",
      notes       = "Screened as a covariate in NONMEM (Methods) and not retained in the structural PK model; age enters only downstream when converting IGF-1 concentration to age-specific SDS in the dosing utility function."
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "mecasermin", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mecasermin", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 8L,
    n_studies      = 1L,
    age_range      = "10.67-14.82 years",
    age_median     = "12.97 years",
    weight_range   = "not tabulated in Table 1 (pediatric Crohn's disease with growth failure, age 10.67-14.82 years)",
    sex_female_pct = 50,
    race_ethnicity = c(Asian = 62.5, White = 25.0, Black = 12.5),
    disease_state  = paste(
      "Active pediatric Crohn's disease (CRP > 10 mg/L or ESR > 25 mm/h) with",
      "severe growth failure (height velocity < -2 SDS; median -3.35 SDS at",
      "recruitment; Table 1). PCDAI at recruitment ranged 10-47.5 (median 13.75).",
      "No corticosteroids within 3 months; open epiphyses.",
      sep = " "
    ),
    dose_range     = paste(
      "120 ug/kg SC rhIGF-1 (Increlex, Ipsen UK): single dose on Admission 1",
      "(24 h sampling) and 6 repeated doses on Admission 2 at 0, 12, 72, 84,",
      "96, and 108 h (120 h sampling) after >= 3 months washout.",
      sep = " "
    ),
    regions        = "UK (Barts and The London Hospital for Children, London)",
    notes          = paste(
      "Demographics from Rao 2013 Table 1 (n = 8: 4 M, 4 F; 5 South Asian",
      "British, 2 White British, 1 African British; Tanner stages P1-P3).",
      "Total plasma IGF-1 measured by competitive-binding RIA (Esoterix Inc;",
      "sensitivity 15 ng/mL, intra-assay CV 14.1%; 1 ng/mL = 1 ug/L).",
      "IGFBP-3 was tested on VD and faecal alpha-1-antitrypsin (protein-losing",
      "enteropathy marker) was tested graphically; neither was associated with",
      "IGF-1 kinetics. Dosing-optimisation simulations used clinical-database",
      "demographics of 384 Crohn's patients aged 8-14 years with random PCDAI",
      "Uniform(0, 48).",
      sep = " "
    )
  )

  ini({
    # Structural PK and endogenous-turnover parameters (Rao 2013 Table 2,
    # NONMEM v7.1 FOCEI final estimates with 714-run bootstrap 95% CIs).
    lcl   <- log(1.61) ; label("Apparent clearance at the 70 kg reference (L/h)")                    # Table 2: CL = 1.61 L/h/70 kg (95% CI 1.36-1.82)
    lvc   <- log(2.42) ; label("Apparent distribution volume at the 70 kg reference (L)")            # Table 2: VD = 2.42 L/70 kg (95% CI 1.78-3.10)
    lksyn <- log(433)  ; label("Endogenous IGF-1 synthesis rate at 70 kg and PCDAI = 0 (ug/h)")      # Table 2: KSYN = 433 ug/h (95% CI 352-490)
    lka   <- log(0.10) ; label("First-order subcutaneous absorption rate constant (1/h)")            # Table 2: Ka = 0.10 /h (95% CI 0.083-0.12)

    # A priori allometric weight-scaling exponents (Rao 2013 Methods).
    cov_wt_cl   <- fixed(0.75) ; label("Allometric exponent of body weight on clearance (unitless)")          # Methods: weight raised to the power 0.75 for CL
    cov_wt_vc   <- fixed(1)    ; label("Allometric exponent of body weight on distribution volume (unitless)") # Methods: linear scaling for VD
    cov_wt_ksyn <- fixed(1)    ; label("Allometric exponent of body weight on synthesis rate (unitless)")     # Methods: Ksyn was further scaled with linear weight

    # Covariate effect of PCDAI on Ksyn (Rao 2013 Table 2).
    cov_pediatric_cdai_ksyn <- -6.57 ; label("Linear slope of PCDAI on endogenous IGF-1 synthesis at 70 kg; per PCDAI point (ug/h)") # Table 2: Coefficient of PCDAI on KSYN = -6.57 (95% CI -8.19 to -4.89)

    # Inter-individual variability (Rao 2013 Table 2; CV% converted to
    # log-normal variance via omega^2 = log(CV^2 + 1)).
    etalcl   ~ log(0.1038^2 + 1)  # Table 2: 'IIV on CL (%CV)' = 10.38 (95% CI 3.49-15.1); omega^2 = 0.010717
    etalksyn ~ log(0.2461^2 + 1)  # Table 2: 'IIV on KSYN (%CV)' = 24.61 (95% CI 9.98-33.58); omega^2 = 0.058802

    # Combined proportional and additive residual error (Rao 2013 Table 2;
    # Methods: 'heteroscedastic model').
    propSd <- 0.0981 ; label("Proportional residual error SD (fraction)") # Table 2: Residual error proportional (%CV) = 9.81 (95% CI 7.85-11.04)
    addSd  <- 28.32  ; label("Additive residual error SD (ug/L)")         # Table 2: Residual error, additive (ug/L) = 28.32 (95% CI 13.29-42.78)
  })

  model({
    # 1. Allometric size scaling referenced to 70 kg (Methods; Table 2).
    ws <- WT / 70

    # 2. Individual PK and endogenous-turnover parameters.
    # Linear PCDAI reduction acts on the 70 kg Ksyn prior to weight scaling
    # and IIV; max(0, ...) is inactive across the study/simulation PCDAI range
    # (0-48; zero crossing at 65.9) and guards extreme scores.
    ka      <- exp(lka)
    cl      <- exp(lcl + etalcl) * ws ^ cov_wt_cl
    vc      <- exp(lvc)          * ws ^ cov_wt_vc
    ksyn_tv <- max(0, exp(lksyn) + cov_pediatric_cdai_ksyn * SCORE_PEDIATRIC_CDAI)
    ksyn    <- ksyn_tv * ws ^ cov_wt_ksyn * exp(etalksyn)

    # 3. First-order elimination rate constant Kout = CL / VD (Methods).
    kel <- cl / vc

    # 4. Turnover ODE system (Methods, Equations 1 and 2).
    # Pre-dose endogenous steady state: Ac(0) = Ksyn / Kout (ug), yielding
    # baseline plasma IGF-1 concentration Cc(0) = Ac(0) / VD = Ksyn / CL (ug/L).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ksyn - kel * central + ka * depot
    central(0)    <-  ksyn / kel

    # 5. Plasma IGF-1 concentration (ug/L = ng/mL) and combined residual error.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
