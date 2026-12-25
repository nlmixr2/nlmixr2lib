Reeves_2016_amisulpride_healthy <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption for",
    "amisulpride (racemate) in healthy older adults (Reeves 2016 Group 1",
    "model, n = 20, aged 65-79 years, 280 intensive plasma samples over 72 h",
    "following a single 50 mg oral tablet; original study Hamon-Vilcot et al.",
    "1998). Parameterised on the apparent (oral) scale (CL/F, V1/F, Q/F,",
    "V2/F, ka). Fixed allometric body-weight scaling referenced to 70 kg on",
    "all disposition parameters (exponent 0.75 on CL/F and Q/F, 1 on V1/F and",
    "V2/F) and an estimated female sex effect reducing V1/F by 40% (beta =",
    "-0.52; 668 L in men vs 399 L in women at 70 kg). Exponential IIV on all",
    "five PK parameters with a full 4x4 correlated random-effects block on",
    "CL/F, V1/F, Q/F and V2/F and independent IIV on ka. Proportional",
    "residual error (13%). Companion to the pooled healthy + Alzheimer's",
    "disease model (Reeves_2016_amisulpride)."
  )
  reference <- paste(
    "Reeves S, Bertrand J, D'Antonio F, McLachlan E, Nair A, Brownings S,",
    "Greaves S, Smith A, Taylor D, Howard R. A population approach to",
    "characterise amisulpride pharmacokinetics in older people and Alzheimer's",
    "disease. Psychopharmacology (Berl). 2016;233(18):3371-3381.",
    "doi:10.1007/s00213-016-4379-6."
  )
  vignette <- "Reeves_2016_amisulpride"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot       = list(analyte = "amisulpride", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "amisulpride", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amisulpride", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed baseline body weight entered with fixed allometric",
        "exponents referenced to 70 kg: 0.75 on CL/F and Q/F and 1.0 on V1/F",
        "and V2/F (Reeves 2016 Methods 'Covariate model' and Table 3 Group 1",
        "rows 'beta-Cl,weight', 'beta-V1,weight', 'beta-Q,weight',",
        "'beta-V2,weight'). Group 1 mean +/- SD: 66.6 +/- 9.1 kg overall",
        "(73.7 +/- 5.3 kg in men, 59.5 +/- 6.1 kg in women; Table 1)."
      ),
      source_name        = "weight"
    ),
    SEXF = list(
      description        = "Female sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male; V1/F = 668 L at 70 kg)",
      notes              = paste(
        "Retained as the only non-weight covariate in the Group 1 single-dose",
        "model (Reeves 2016 Results 'Group 1' and Table 3 row",
        "'beta-V1,Gender'): beta = -0.52 (RSE 25%, p = 6.6e-5) applied",
        "exponentially to V1/F so that women (SEXF = 1) have V1/F = 668 *",
        "exp(-0.52) = 397.1 L (Table 3 prints 399 L, 40% lower than men's",
        "668 L, reflecting 2-decimal rounding of log(399/668) = -0.5153).",
        "No sign flip relative to canonical SEXF (men are the reference",
        "category)."
      ),
      source_name        = "Gender"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units       = "years",
      type        = "continuous",
      notes       = paste(
        "Screened in Group 1 (mean 68.7 +/- 4.1 years, range 65-79; Table 1)",
        "and not retained over this narrow age range. Retained on CL/F once",
        "Group 2 AD patients (69-92 years) were added (see",
        "Reeves_2016_amisulpride)."
      )
    ),
    HT = list(
      description = "Body height",
      units       = "m",
      type        = "continuous",
      notes       = paste(
        "Screened against gender in Group 1 (Reeves 2016 Methods 'Covariate",
        "model' and Discussion) and not retained. Mean +/- SD: 1.7 +/- 0.1 m",
        "(Table 1)."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units       = "umol/L",
      type        = "continuous",
      notes       = paste(
        "Screened in Group 1 (Reeves 2016 Methods 'Covariate model') and not",
        "retained. Mean +/- SD: 56 +/- 10.2 umol/L (Table 1)."
      )
    ),
    CRCL = list(
      description = "Estimated creatinine clearance (Cockcroft-Gault)",
      units       = "mL/min",
      type        = "continuous",
      notes       = paste(
        "Estimated by Cockcroft-Gault and converted to L/h for screening in",
        "Group 1 (Reeves 2016 Methods 'Covariate model', Table 1); not",
        "retained. Mean +/- SD: 80.5 +/- 17.5 mL/min."
      )
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 20L,
    n_studies      = 1L,
    age_range      = "65-79 years (mean 68.7 +/- 4.1; men 70.4 +/- 5.1, women 67.0 +/- 1.3; Table 1)",
    weight_range   = "mean 66.6 +/- 9.1 kg (men 73.7 +/- 5.3 kg, women 59.5 +/- 6.1 kg; Table 1; min/max not reported)",
    sex_female_pct = 50.0,
    disease_state  = "Healthy older adults with no haematological or biochemical abnormalities and no concomitant medication (two-centre open phase 1 study, Pitie-Salpetriere Hospital, Paris; Hamon-Vilcot et al. 1998).",
    dose_range     = "Single 50 mg oral amisulpride tablet administered in the morning.",
    regions        = "France (Paris)",
    n_observations = "280 plasma amisulpride racemate concentrations (14 samples per subject at pre-dose and 1, 2, 3, 4, 5, 6, 8, 10, 12, 24, 32, 48 and 72 h post-dose; validated HPLC with fluorescence detection, linear 0.5-640 ng/mL, LOQ 0.5 ng/mL = 5e-4 mg/L).",
    renal_function = "Estimated Cockcroft-Gault CrCL 80.5 +/- 17.5 mL/min (men 86.3 +/- 18.2, women 74.4 +/- 15.3); serum creatinine 56 +/- 10.2 umol/L (Table 1).",
    co_medication  = "None (exclusion criterion).",
    notes          = paste(
      "Fitted in Monolix 4.33 using SAEM with BLQ handling via truncated",
      "Gaussian simulation in SAEM-MCMC. Baseline demographics and observed",
      "Cmax/Tmax are in Reeves 2016 Table 1; final parameter estimates are in",
      "Table 3 (Group 1 column); VPC is in Figure 2a. Observed Cmax: 64.0 +/-",
      "29.9 ng/mL overall (50.5 +/- 25.4 in men, 77.5 +/- 28.8 in women);",
      "observed Tmax: 2.1 +/- 0.8 h (2.4 +/- 0.7 in men, 1.8 +/- 0.8 in",
      "women); model-derived terminal t1/2 at 70 kg: 15.2 h in men (15.3 h in",
      "Discussion) and 13.6 h in women."
    )
  )

  ini({
    # ====================================================================
    # Structural PK parameters (Reeves 2016 Table 3, 'Group 1 (n = 20)').
    # Apparent (oral) parameters referenced to a 70 kg male (SEXF = 0).
    # Concentrations were modelled in mg/L (dose mg / volume L = mg/L).
    # ====================================================================
    lka <- log(0.87); label("First-order absorption rate constant ka (1/h)")  # Reeves 2016 Table 3 Group 1: ka = 0.87 /h (RSE 14%)
    lcl <- log(84);   label("Apparent clearance CL/F at 70 kg (L/h)")  # Reeves 2016 Table 3 Group 1: Cl = 84 L/h (RSE 7%)
    lvc <- log(668);  label("Apparent central volume of distribution V1/F in men at 70 kg (L)")  # Reeves 2016 Table 3 Group 1: V1 = 668 L Men (RSE 15%), 399 L Women (RSE 13%)
    lq  <- log(117);  label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)")  # Reeves 2016 Table 3 Group 1: Q = 117 L/h (RSE 15%)
    lvp <- log(808);  label("Apparent peripheral volume of distribution V2/F at 70 kg (L)")  # Reeves 2016 Table 3 Group 1: V2 = 808 L (RSE 12%)

    # ====================================================================
    # Covariate effects (Reeves 2016 Table 3, 'Group 1 (n = 20)').
    # Fixed allometric weight exponents: 0.75 on CL/F and Q/F, 1 on V1/F
    # and V2/F (all RSE 'ne'). Estimated log-linear female effect on V1/F.
    # ====================================================================
    e_wt_cl_q  <- fixed(0.75); label("Allometric body-weight exponent on CL/F and Q/F referenced to 70 kg (unitless)")  # Reeves 2016 Table 3 Group 1: beta-Cl,weight = 0.75, beta-Q,weight = 0.75 (RSE ne)
    e_wt_vc_vp <- fixed(1);    label("Allometric body-weight exponent on V1/F and V2/F referenced to 70 kg (unitless)")  # Reeves 2016 Table 3 Group 1: beta-V1,weight = 1, beta-V2,weight = 1 (RSE ne)
    e_sexf_vc  <- -0.52;       label("Log-scale female sex effect on V1/F (unitless)")  # Reeves 2016 Table 3 Group 1: beta-V1,Gender = -0.52 (RSE 25%, p = 6.6e-5)

    # ====================================================================
    # Inter-individual variability (Reeves 2016 Table 3, 'Group 1 (n = 20)').
    # Monolix 4.33 reports log-scale SDs (omega_p, printed as %) and
    # pairwise correlations (corr_p_q, printed as %). Converted to variance-
    # covariance entries: var_p = omega_p^2, cov_pq = r_pq * omega_p * omega_q.
    #
    # Diagonal SDs: omega_ka = 0.37 (RSE 21%), omega_Cl = 0.31 (RSE 16%),
    # omega_V1 = 0.42 (RSE 21%), omega_Q = 0.61 (RSE 19%), omega_V2 = 0.50
    # (RSE 17%).
    # Correlations: r(Cl,V1) = 0.73 (RSE 19%), r(Cl,Q) = 0.68 (RSE 21%),
    # r(V1,Q) = 0.51 (RSE 48%), r(Cl,V2) = 0.60 (RSE 25%), r(V1,V2) = 0.97
    # (RSE 9%), r(Q,V2) = 0.54 (RSE 33%).
    # Positive definite (minimum eigenvalue of 4x4 covariance matrix = 0.000678).
    # ====================================================================
    etalka ~ 0.1369  # Reeves 2016 Table 3 Group 1: omega_ka = 37% (RSE 21%), var = 0.37^2 = 0.1369
    etalcl + etalvc + etalq + etalvp ~ c(
      0.096100,
      0.095046, 0.176400,
      0.128588, 0.130662, 0.372100,
      0.093000, 0.203700, 0.164700, 0.250000
    )  # Reeves 2016 Table 3 Group 1: 4x4 correlated IIV block on Cl, V1, Q, V2

    # ====================================================================
    # Residual unexplained variability (Reeves 2016 Table 3, 'Group 1').
    # ====================================================================
    propSd <- 0.13; label("Proportional residual error, healthy elderly single-dose group 1 (fraction)")  # Reeves 2016 Table 3 Group 1: sigma (group 1) = 13% (RSE 5%)
  })

  model({
    # 1. Individual PK parameters (Reeves 2016 Methods 'Covariate model' & Table 3)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl_q
    vc <- exp(lvc + e_sexf_vc * SEXF + etalvc) * (WT / 70)^e_wt_vc_vp
    q  <- exp(lq  + etalq)  * (WT / 70)^e_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^e_wt_vc_vp

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. Two-compartment oral ODE system (amounts in mg, time in h)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation (mg/L) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
