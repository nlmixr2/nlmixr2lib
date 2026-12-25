Reeves_2016_amisulpride <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption for",
    "amisulpride (racemate) in older people, pooling a richly sampled single",
    "50 mg dose study in healthy older adults (Group 1, n = 20, aged 65-79",
    "years) and a sparse steady-state clinical dataset in older patients with",
    "Alzheimer's disease receiving off-label low-dose amisulpride 25-75 mg",
    "daily for psychotic symptoms (Group 2, n = 25, aged 69-92 years; Reeves",
    "2016 Combined model, n = 45). Parameterised on the apparent (oral) scale",
    "(CL/F, V1/F, Q/F, V2/F, ka). Apparent clearance includes fixed allometric",
    "body-weight scaling (exponent 0.75 referenced to 70 kg) and an estimated",
    "power effect of age (exponent -2.9 referenced to the combined-cohort mean",
    "age of 75.98 years). Exponential IIV on all five PK parameters with a full",
    "4x4 correlated random-effects block on CL/F, V1/F, Q/F and V2/F and",
    "independent IIV on ka. Separate proportional residual error SDs for",
    "Group 1 (13%) and Group 2 (53%)."
  )
  reference <- paste(
    "Reeves S, Bertrand J, D'Antonio F, McLachlan E, Nair A, Brownings S,",
    "Greaves S, Smith A, Taylor D, Howard R. A population approach to",
    "characterise amisulpride pharmacokinetics in older people and Alzheimer's",
    "disease. Psychopharmacology (Berl). 2016;233(18):3371-3381.",
    "doi:10.1007/s00213-016-4379-6."
  )
  vignette <- "Reeves_2016_amisulpride"
  paper_specific_residual_sds <- c("propSd_Cc_hv", "propSd_Cc_ad")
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
        "Time-fixed baseline body weight entered on apparent clearance CL/F",
        "with a fixed allometric exponent of 0.75 referenced to 70 kg",
        "(Reeves 2016 Methods 'Covariate model', 'Model predictions' equation,",
        "and Table 3 row 'beta-Cl,weight'). In the combined dataset, the",
        "absence of early post-dose samples in Group 2 meant allometric weight",
        "scaling was restricted to CL/F only (unlike Group 1 alone; see",
        "Reeves_2016_amisulpride_healthy). Observed mean +/- SD: 66.6 +/- 9.1",
        "kg in Group 1 (Table 1) and 68.0 +/- 15.2 kg in Group 2 (Table 2)."
      ),
      source_name        = "weight"
    ),
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed baseline age entered on apparent clearance CL/F as a power",
        "function centred on the combined-cohort mean age: (AGE / 75.98)^-2.9",
        "(Reeves 2016 Methods 'Model predictions' equation and Table 3 row",
        "'beta-Cl,Age'). The paper prints 'mean age' symbolically rather than",
        "numerically; the exact subject-weighted arithmetic mean of Table 1",
        "(Group 1: n = 20, mean 68.7 +/- 4.1 years, range 65-79) and Table 2",
        "(Group 2: n = 25, mean 81.8 +/- 6.6 years, range 69-92) is",
        "(20*68.7 + 25*81.8)/45 = 75.98 years. With this centring, the",
        "log-normal population mean CL*exp(0.5*omega_CL^2) reproduces the",
        "paper's stated CL at 65 years (91.1 L/h) and 85 years (41.8 L/h) to",
        "three significant digits (91.1 and 41.8 L/h), while typical-value",
        "(median) CL is 85.4 and 39.2 L/h (see vignette Assumptions and",
        "deviations)."
      ),
      source_name        = "age"
    ),
    DIS_AD = list(
      description        = "Alzheimer's disease patient group indicator (1 = Group 2 AD clinical cohort, 0 = Group 1 healthy older adult cohort)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (Group 1 healthy older adults, single 50 mg dose, rich sampling)",
      notes              = paste(
        "Selects the group-specific proportional residual error SD reported",
        "in Reeves 2016 Table 3: 13% for Group 1 (DIS_AD = 0; healthy older",
        "adults sampled intensively in a phase 1 single-dose study, HPLC",
        "assay LOQ 0.5 ng/mL = 5e-4 mg/L) and 53% for Group 2 (DIS_AD = 1;",
        "older AD patients sampled sparsely at steady state in an",
        "observational clinical study, LC-MS/MS assay LOQ 9 ng/mL = 9e-3",
        "mg/L). DIS_AD does not modify structural PK parameters."
      ),
      source_name        = "group"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = paste(
        "Screened on CL/F in the combined dataset and not retained (Reeves",
        "2016 Results 'Combined dataset' and Discussion: no gender effect on",
        "CL/F or dose-corrected steady-state concentrations). Gender was",
        "retained on V1/F in the Group 1 single-dose model only (see",
        "Reeves_2016_amisulpride_healthy). Combined cohort: 26/45 (57.8%)",
        "female per Tables 1 and 2 (10/20 Group 1, 16/25 Group 2; Results",
        "prose states 8/25 male in Group 2, a 1-subject discrepancy with Table",
        "2)."
      )
    ),
    HT = list(
      description = "Body height",
      units       = "m",
      type        = "continuous",
      notes       = paste(
        "Screened during covariate analysis (Reeves 2016 Methods 'Covariate",
        "model') and not retained. Mean +/- SD: 1.7 +/- 0.1 m in Group 1",
        "(Table 1) and 1.6 +/- 0.1 m in Group 2 (Table 2)."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units       = "umol/L",
      type        = "continuous",
      notes       = paste(
        "Screened separately from Cockcroft-Gault CrCL because of collinearity",
        "(Reeves 2016 Methods 'Covariate model') and not retained. Mean +/-",
        "SD: 56 +/- 10.2 umol/L in Group 1 (Table 1) and 83.1 +/- 25.7 umol/L",
        "in Group 2 (Table 2)."
      )
    ),
    CRCL = list(
      description = "Estimated creatinine clearance (Cockcroft-Gault)",
      units       = "mL/min",
      type        = "continuous",
      notes       = paste(
        "Estimated by Cockcroft-Gault and converted to L/h for covariate",
        "screening (Reeves 2016 Methods 'Covariate model', Tables 1 and 2);",
        "not retained in the final model once age and weight were included.",
        "Mean +/- SD: 80.5 +/- 17.5 mL/min in Group 1 and 67.7 +/- 17.3",
        "mL/min in Group 2 (8 AD patients had moderate renal impairment, GFR",
        "30-60 mL/min)."
      )
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 45L,
    n_studies      = 2L,
    age_range      = "65-92 years (Group 1: 65-79 years, mean 68.7 +/- 4.1; Group 2: 69-92 years, mean 81.8 +/- 6.6; pooled mean 75.98 years)",
    weight_range   = "Group 1 mean 66.6 +/- 9.1 kg; Group 2 mean 68.0 +/- 15.2 kg (pooled mean 67.4 kg; min/max not reported)",
    sex_female_pct = 57.8,
    disease_state  = "Pooled older adults: 20 healthy elderly volunteers (Group 1, Pitie-Salpetriere two-centre Phase 1 study; Hamon-Vilcot et al. 1998) and 25 older patients with probable Alzheimer's disease (mean MMSE 18.4 +/- 5.4) receiving off-label low-dose amisulpride for psychotic symptoms (Group 2, SLaM NHS Trust, London).",
    dose_range     = "Group 1: single 50 mg oral tablet (morning); Group 2: 25-75 mg oral daily (mean 49.4 +/- 11.2 mg, single evening dose, sampled at steady state after 56.9 +/- 58 days).",
    regions        = "France (Paris, Group 1) and United Kingdom (London, Group 2)",
    n_observations = "321 total amisulpride racemate concentrations: 280 rich samples from Group 1 (14 per subject over 0-72 h; HPLC, LOQ 0.5 ng/mL = 5e-4 mg/L) and 41 sparse steady-state samples from Group 2 (mean 2 +/- 0.78 per subject at 16.2 +/- 3.1 h post-dose; LC-MS/MS, LOQ 9 ng/mL = 9e-3 mg/L).",
    renal_function = "Group 1 CrCL 80.5 +/- 17.5 mL/min, serum creatinine 56 +/- 10.2 umol/L (Table 1); Group 2 CrCL 67.7 +/- 17.3 mL/min, serum creatinine 83.1 +/- 25.7 umol/L, including 8 AD patients with moderate renal impairment (GFR 30-60 mL/min) (Table 2 and Discussion).",
    co_medication  = "Group 1: no concomitant medication. Group 2: patients taking antipsychotics or other oral drugs interfering with brain dopamine function, or known amisulpride-interacting OCT substrates (lithium, clozapine), were excluded.",
    notes          = paste(
      "Fitted in Monolix 4.33 using SAEM with BLQ handling via truncated",
      "Gaussian simulation in SAEM-MCMC. Baseline demographics are in Reeves",
      "2016 Table 1 (Group 1) and Table 2 (Group 2); final parameter estimates",
      "are in Table 3 (Combined column). Note a minor 1-subject count",
      "discrepancy in Group 2 sex: Results prose reports 8/25 (32%) male",
      "(68% female -> 60.0% combined female) whereas Table 2 tabulates 9 men",
      "and 16 women (64% female -> 57.8% combined female)."
    )
  )

  ini({
    # ====================================================================
    # Structural PK parameters (Reeves 2016 Table 3, 'Combined (n = 45)').
    # Apparent (oral) parameters: oral dosing only, bioavailability F is
    # absorbed into CL/F, V1/F, Q/F and V2/F (nominal dose enters depot).
    # Concentrations were modelled in mg/L (dose mg / volume L = mg/L).
    # ====================================================================
    lka <- log(0.85); label("First-order absorption rate constant ka (1/h)")  # Reeves 2016 Table 3 Combined: ka = 0.85 /h (RSE 16%)
    lcl <- log(54.3); label("Apparent clearance CL/F at 70 kg and mean age 75.98 years (L/h)")  # Reeves 2016 Table 3 Combined: Cl = 54.3 L/h (RSE 8%)
    lvc <- log(455);  label("Apparent central volume of distribution V1/F (L)")  # Reeves 2016 Table 3 Combined: V1 = 455 L (RSE 13%)
    lq  <- log(111);  label("Apparent intercompartmental clearance Q/F (L/h)")  # Reeves 2016 Table 3 Combined: Q = 111 L/h (RSE 16%)
    lvp <- log(736);  label("Apparent peripheral volume of distribution V2/F (L)")  # Reeves 2016 Table 3 Combined: V2 = 736 L (RSE 11%)

    # ====================================================================
    # Covariate effects (Reeves 2016 Table 3, 'Combined (n = 45)').
    # Allometric weight scaling exponent on CL/F fixed at 0.75 (RSE 'ne').
    # Age power exponent on CL/F estimated at -2.9 (p = 2.3e-7).
    # ====================================================================
    e_wt_cl  <- fixed(0.75); label("Allometric body-weight exponent on CL/F referenced to 70 kg (unitless)")  # Reeves 2016 Table 3 Combined: beta-Cl,weight = 0.75 (RSE ne)
    e_age_cl <- -2.9;        label("Power exponent of age on CL/F referenced to mean age 75.98 years (unitless)")  # Reeves 2016 Table 3 Combined: beta-Cl,Age = -2.9 (p = 2.3e-7)

    # ====================================================================
    # Inter-individual variability (Reeves 2016 Table 3, 'Combined (n = 45)').
    # Monolix 4.33 reports log-scale SDs (omega_p, printed as %) and
    # pairwise correlations (corr_p_q, printed as %). Converted to variance-
    # covariance entries: var_p = omega_p^2, cov_pq = r_pq * omega_p * omega_q.
    #
    # Diagonal SDs: omega_ka = 0.48 (RSE 24%), omega_Cl = 0.36 (RSE 16%),
    # omega_V1 = 0.43 (RSE 27%), omega_Q = 0.63 (RSE 20%), omega_V2 = 0.46
    # (RSE 18%).
    # Correlations: r(Cl,V1) = 0.73 (RSE 23%), r(Cl,Q) = 0.60 (RSE 29%),
    # r(V1,Q) = 0.73 (RSE 23%), r(Cl,V2) = 0.66 (RSE 22%), r(V1,V2) = 0.90
    # (RSE 16%), r(Q,V2) = 0.60 (RSE 30%).
    # Positive definite (minimum eigenvalue of 4x4 covariance matrix = 0.0153).
    # ====================================================================
    etalka ~ 0.2304  # Reeves 2016 Table 3 Combined: omega_ka = 48% (RSE 24%), var = 0.48^2 = 0.2304
    etalcl + etalvc + etalq + etalvp ~ c(
      0.129600,
      0.113004, 0.184900,
      0.136080, 0.197757, 0.396900,
      0.109296, 0.178020, 0.173880, 0.211600
    )  # Reeves 2016 Table 3 Combined: 4x4 correlated IIV block on Cl, V1, Q, V2

    # ====================================================================
    # Residual unexplained variability (Reeves 2016 Table 3, 'Combined').
    # Separate proportional residual error SDs by study group.
    # ====================================================================
    propSd_Cc_hv <- 0.13; label("Proportional residual error, healthy elderly single-dose group 1 (fraction)")  # Reeves 2016 Table 3 Combined: sigma (group 1) = 13% (RSE 6%)
    propSd_Cc_ad <- 0.53; label("Proportional residual error, Alzheimer's disease steady-state group 2 (fraction)")  # Reeves 2016 Table 3 Combined: sigma (group 2) = 53% (RSE 24%)
  })

  model({
    # 1. Individual PK parameters (Reeves 2016 Methods 'Model predictions' & Table 3)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (AGE / 75.98)^e_age_cl * (WT / 70)^e_wt_cl
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)
    vp <- exp(lvp + etalvp)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. Two-compartment oral ODE system (amounts in mg, time in h)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation (mg/L) and group-specific proportional residual error
    Cc <- central / vc
    propSdCohort <- propSd_Cc_hv * (1 - DIS_AD) + propSd_Cc_ad * DIS_AD
    Cc ~ prop(propSdCohort)
  })
}
