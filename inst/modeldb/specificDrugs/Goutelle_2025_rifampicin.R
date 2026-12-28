Goutelle_2025_rifampicin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral rifampicin (RIF) and",
    "its active metabolite 25-deacetylrifampicin (25-dRIF) in adult patients",
    "with drug-susceptible pulmonary tuberculosis (Opti-4TB study, Goutelle",
    "2025). First-order oral absorption into a one-compartment rifampicin",
    "disposition model with partial metabolic conversion (fixed fraction Fm =",
    "0.862) into a one-compartment 25-deacetylrifampicin disposition model",
    "sharing the same apparent volume of distribution V/F. Time-dependent",
    "auto-induction with a shared induction half-time (DAY50 = 1.64 days =",
    "39.36 h) increases the metabolic clearance pathway of rifampicin (up to",
    "+160%) and the clearance of 25-deacetylrifampicin (up to +211%) while",
    "non-metabolic rifampicin clearance remains constant. Apparent volume and",
    "both clearances scale as power functions of ideal body weight (reference",
    "70 kg), and both clearances decrease as power functions of plasma",
    "bilirubin (reference 5 umol/L). Inter-individual variability on V/F,",
    "CL_RIF/F and CL_25-dRIF/F, inter-occasion variability on both clearances",
    "(five occasions), and combined additive plus proportional residual error",
    "for each analyte."
  )
  reference <- paste(
    "Goutelle S, Bahuaud O, Genestet C, Millet A, Parant F, Dumitrescu O,",
    "Ader F; on behalf of the Lyon TB Study Group.",
    "Exposure to Rifampicin and its Metabolite 25-Deacetylrifampicin Rapidly",
    "Decreases During Tuberculosis Therapy.",
    "Clin Pharmacokinet. 2025;64(3):387-396.",
    "doi:10.1007/s40262-025-01479-3.",
    "PMID: 39871048; PMCID: PMC11954713.",
    "Parameter estimates from Table 2 and Results text; structural model",
    "equations from Electronic Supplementary Material Figure S2.",
    sep = " "
  )
  vignette <- "Goutelle_2025_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_desacetylrif = list(
      analyte = "25-deacetylrifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight calculated by the Devine (1974) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power-law scaling referenced at 70 kg on V/F (exponent 0.90),",
        "CL_RIF/F (exponent 1.33), and CL_25-dRIF/F (exponent 2.00) per",
        "Table 2 and footnote c. Footnote c omits 'log' on the last term",
        "('beta_CL25-dRIF_IBW*(IBW/70)'); this is a typographical error for",
        "log(IBW/70) because the unlogged form inflates CL_25-dRIF/F by",
        "exp(2.00) = 7.39-fold at the 70 kg reference and drops the",
        "25-dRIF/RIF AUC24 ratio from ~14% to ~2%. Computed via Devine (1974)",
        "(reference [19] in Methods). Cohort median 71 kg (range 45-84 kg,",
        "Table 1)."
      ),
      source_name = "IBW"
    ),
    TBILI = list(
      description = "Plasma bilirubin concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power-law scaling referenced at 5 umol/L on CL_RIF/F (exponent",
        "-0.29) and CL_25-dRIF/F (exponent -0.80) per Table 2 and footnote c.",
        "Table 1 reports plasma bilirubin in uM (numerically identical to",
        "umol/L): median 5 umol/L (range 2-30 umol/L)."
      ),
      source_name = "BILI"
    ),
    OCC = list(
      description = "Therapeutic drug monitoring occasion index (1-5) for inter-occasion variability on CL_RIF/F and CL_25-dRIF/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 2 reports inter-occasion variability on CL_RIF/F (gamma = 0.16,",
        "CV 16.5%) and CL_25-dRIF/F (gamma = 0.28, CV 28.5%). Planned TDM",
        "schedule was four occasions (days 1-2, day 15, month 2, month 6),",
        "individually adjusted around hospital discharge and follow-up visits;",
        "Table 3 summarises exposure across five time periods (Day 1, Days",
        "4-6, Days 8-14, Days 15-30, Day >=30; 102 patient-occasions across",
        "35 patients). Five occasion slots are provided, with occasions 2-5",
        "fixed to the occasion-1 variance. Set OCC = 0 to disable IOV (e.g.",
        "for typical-value simulations)."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods). Cohort median 32 years (range 19-86 years, Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in covariate modelling and not retained (Methods). Cohort: 10 women, 25 men (28.6% female, Table 1)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained in favour of IBW (Methods). Cohort median 59 kg (range 41-88 kg, Table 1); 2% missing values imputed by predictive mean matching."
    ),
    LBM = list(
      description = "Lean body weight (James and Waterlow 1976)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods, reference [20])."
    ),
    BSA = list(
      description = "Body surface area (Gehan and George 1970)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods, reference [21])."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods). Cohort median 20 kg/m^2 (range 13-28 kg/m^2, Table 1)."
    ),
    SCR = list(
      description = "Plasma creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 0.9% missing values imputed."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate (CKD-EPI 2009)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods, reference [22]). Cohort median 119 mL/min/1.73 m^2 (range 82-156, Table 1)."
    ),
    ALB = list(
      description = "Plasma albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods). Cohort median 33 g/L (range 15-46 g/L, Table 1); 20.6% missing values imputed."
    ),
    TPRO = list(
      description = "Plasma total protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 3.9% missing values imputed."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 2.9% missing values imputed."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 2% missing values imputed."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 2% missing values imputed."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 2.9% missing values imputed."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate modelling and not retained (Methods); 2.9% missing values imputed."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "19-86 years",
    age_median = "32 years",
    weight_range = "41-88 kg",
    weight_median = "59 kg",
    ibw_range = "45-84 kg",
    ibw_median = "71 kg",
    bmi_range = "13-28 kg/m^2",
    bmi_median = "20 kg/m^2",
    egfr_range = "82-156 mL/min/1.73 m^2",
    egfr_median = "119 mL/min/1.73 m^2",
    albumin_range = "15-46 g/L",
    albumin_median = "33 g/L",
    bilirubin_range = "2-30 umol/L",
    bilirubin_median = "5 umol/L",
    sex_female_pct = 28.6,
    race_ethnicity = "Not reported",
    disease_state = "Drug-susceptible pulmonary tuberculosis (smear- or NAAT-positive and culture-confirmed Mycobacterium tuberculosis; RIF MIC 0.06-0.5 mg/L, median 0.25 mg/L in n = 31 isolates)",
    dose_range = "Oral rifampicin targeting 10 mg/kg once daily as part of standard four-drug anti-TB therapy; initial daily dose median 600 mg (range 480-900 mg)",
    regions = "Lyon, France (Infectious Disease Department, Lyon University Hospitals; Opti-4TB study, NCT04271397)",
    n_observations = "247 RIF (50 BLQ, 20%) and 243 25-dRIF (91 BLQ, 37%) plasma concentrations measured by LC-MS/MS (LLOQ 0.05 mg/L for both analytes)",
    notes = "Baseline demographics from Goutelle 2025 Table 1. Model fit in Monolix 2023R1 (SAEM) with BLQ observations handled as censored."
  )

  ini({
    # Structural PK parameters (apparent oral values assuming F = 1; Goutelle 2025 Table 2)
    lka <- log(0.95)
    label("First-order absorption rate constant Ka (1/h)") # Table 2 Ka = 0.95 h^-1 (RSE 1.0%)
    lvc <- log(35.38)
    label("Apparent central volume of distribution V/F shared by RIF and 25-dRIF at IBW = 70 kg (L)") # Table 2 V = 35.38 L (RSE 5.2%)
    lcl <- log(4.66)
    label("Baseline apparent total clearance of rifampicin CL_RIF/F at IBW = 70 kg and BILI = 5 umol/L (L/h)") # Table 2 CLRIF = 4.66 L/h (RSE 6.0%)
    lcl_desacetylrif <- log(26.51)
    label("Baseline apparent clearance of 25-deacetylrifampicin CL_25-dRIF/F at IBW = 70 kg and BILI = 5 umol/L (L/h)") # Table 2 CL25-dRIF = 26.51 L/h (RSE 10.9%)

    # Fraction of rifampicin clearance forming 25-deacetylrifampicin (held constant
    # at the preliminary-run estimate per Results text and Table 2).
    fm_desacetylrif <- fixed(0.862)
    label("Fraction of baseline rifampicin clearance metabolised to 25-deacetylrifampicin, Fm (fraction)") # Table 2 Fm = 0.86 (fixed); Results text gives unrounded value 0.862

    # Time-dependent auto-induction parameters (Figure S2 and Table 2).
    # DAY50 is reported in days (1.64 days) and converted to the model's hour time unit (39.36 h).
    lcl_t50 <- log(1.64 * 24)
    label("Time to half-maximal auto-induction increase in clearance, DAY50 = 1.64 days (h)") # Table 2 DAY50 = 1.64 days (RSE 7.4%)
    cl_time_max <- 1.60
    label("Maximal fractional increase in rifampicin metabolic clearance from baseline, MAX_RIF (unitless)") # Table 2 MAXRIF = 1.60 (RSE 5.1%)
    cl_time_max_desacetylrif <- 2.11
    label("Maximal fractional increase in 25-deacetylrifampicin clearance from baseline, MAX_25-dRIF (unitless)") # Table 2 MAX25-dRIF = 2.11 (RSE 13.5%)

    # Covariate power exponents (Table 2 and footnote c)
    cov_ibw_vc <- 0.90
    label("Power exponent of ideal body weight (IBW/70) on V/F (unitless)") # Table 2 beta_V_IBW = 0.90 (RSE 37.7%)
    cov_tbili_cl <- -0.29
    label("Power exponent of plasma bilirubin (BILI/5) on CL_RIF/F (unitless)") # Table 2 beta_CLRIF_BILI = -0.29 (RSE 22.1%)
    cov_ibw_cl <- 1.33
    label("Power exponent of ideal body weight (IBW/70) on CL_RIF/F (unitless)") # Table 2 beta_CLRIF_IBW = 1.33 (RSE 27.4%)
    cov_tbili_cl_desacetylrif <- -0.80
    label("Power exponent of plasma bilirubin (BILI/5) on CL_25-dRIF/F (unitless)") # Table 2 beta_CL25-dRIF_BILI = -0.80 (RSE 14.4%)
    cov_ibw_cl_desacetylrif <- 2.00
    label("Power exponent of ideal body weight (IBW/70) on CL_25-dRIF/F (unitless)") # Table 2 beta_CL25-dRIF_IBW = 2.00 (RSE 24.9%)

    # Inter-individual variability (log-scale variances). Monolix Table 2 reports
    # SDs rounded to 2 decimals alongside 3-sig-fig log-normal CV% =
    # 100*sqrt(exp(omega^2) - 1); variances below are log(CV^2 + 1), whose
    # square roots reproduce every printed omega/gamma to 2 decimals.
    etalvc ~ 0.013366 # Table 2 'omega_V' = 0.12 (11.6% CV, RSE 34.9%); log(0.116^2 + 1) = 0.013366 (sqrt = 0.1156)
    etalcl ~ 0.041166 # Table 2 'omega_CLRIF' = 0.20 (20.5% CV, RSE 23.1%); log(0.205^2 + 1) = 0.041166 (sqrt = 0.2029)
    etalcl_desacetylrif ~ 0.079153 # Table 2 'omega_CL25-dRIF' = 0.28 (28.7% CV, RSE 27.8%); log(0.287^2 + 1) = 0.079153 (sqrt = 0.2813)

    # Inter-occasion variability (log-scale variances) on CL_RIF/F and CL_25-dRIF/F.
    # Five occasion slots share a single variance (occasions 2-5 fixed to occasion 1).
    etaiov_cl_1 ~ 0.026861 # Table 2 'gamma_CLRIF' = 0.16 (16.5% CV, RSE 23.4%); log(0.165^2 + 1) = 0.026861 (sqrt = 0.1639)
    etaiov_cl_2 ~ fixed(0.026861) # shares occasion-1 IOV variance for CL_RIF/F
    etaiov_cl_3 ~ fixed(0.026861) # shares occasion-1 IOV variance for CL_RIF/F
    etaiov_cl_4 ~ fixed(0.026861) # shares occasion-1 IOV variance for CL_RIF/F
    etaiov_cl_5 ~ fixed(0.026861) # shares occasion-1 IOV variance for CL_RIF/F

    etaiov_cl_desacetylrif_1 ~ 0.078095 # Table 2 'gamma_CL25-dRIF' = 0.28 (28.5% CV, RSE 24.8%); log(0.285^2 + 1) = 0.078095 (sqrt = 0.2795)
    etaiov_cl_desacetylrif_2 ~ fixed(0.078095) # shares occasion-1 IOV variance for CL_25-dRIF/F
    etaiov_cl_desacetylrif_3 ~ fixed(0.078095) # shares occasion-1 IOV variance for CL_25-dRIF/F
    etaiov_cl_desacetylrif_4 ~ fixed(0.078095) # shares occasion-1 IOV variance for CL_25-dRIF/F
    etaiov_cl_desacetylrif_5 ~ fixed(0.078095) # shares occasion-1 IOV variance for CL_25-dRIF/F

    # Combined additive + proportional residual error (Table 2 and footnote b)
    addSd <- 0.06
    label("Additive residual error SD for rifampicin, aRIF (mg/L)") # Table 2 aRIF = 0.06 mg/L (RSE 14.5%)
    propSd <- 0.42
    label("Proportional residual error SD for rifampicin, bRIF (fraction)") # Table 2 bRIF = 0.42 (RSE 7.3%)
    addSd_desacetylrif <- 0.02
    label("Additive residual error SD for 25-deacetylrifampicin, a25-dRIF (mg/L)") # Table 2 a25-dRIF = 0.02 mg/L (RSE 15.3%)
    propSd_desacetylrif <- 0.51
    label("Proportional residual error SD for 25-deacetylrifampicin, b25-dRIF (fraction)") # Table 2 b25-dRIF = 0.51 (RSE 9.5%)
  })

  model({
    # 1. Occasion indicators for inter-occasion variability on clearances.
    #    Pass OCC = 0 to switch IOV off (e.g., typical-value simulations).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)

    iov_cl <- oc1 * etaiov_cl_1 +
      oc2 * etaiov_cl_2 +
      oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 +
      oc5 * etaiov_cl_5

    iov_cl_desacetylrif <- oc1 * etaiov_cl_desacetylrif_1 +
      oc2 * etaiov_cl_desacetylrif_2 +
      oc3 * etaiov_cl_desacetylrif_3 +
      oc4 * etaiov_cl_desacetylrif_4 +
      oc5 * etaiov_cl_desacetylrif_5

    # 2. Individual baseline PK parameters with IBW (ref 70 kg) and TBILI (ref 5 umol/L) scaling.
    #    V/F is shared between rifampicin and 25-deacetylrifampicin (Table 2, Figure S2).
    ka <- exp(lka)
    vc <- exp(lvc + etalvc) * (IBW / 70)^cov_ibw_vc
    cl_base <- exp(lcl + etalcl + iov_cl) *
      (TBILI / 5)^cov_tbili_cl *
      (IBW / 70)^cov_ibw_cl
    cl_desacetylrif_base <- exp(lcl_desacetylrif + etalcl_desacetylrif + iov_cl_desacetylrif) *
      (TBILI / 5)^cov_tbili_cl_desacetylrif *
      (IBW / 70)^cov_ibw_cl_desacetylrif

    # 3. Time-dependent auto-induction (Figure S2).
    #    Auto-induction accelerates the RIF -> 25-dRIF metabolic pathway and
    #    25-dRIF elimination with shared half-time cl_t50 (1.64 days = 39.36 h);
    #    non-metabolic RIF clearance cl_base * (1 - fm_desacetylrif) is uninduced.
    cl_t50 <- exp(lcl_t50)
    cl_met <- cl_base * fm_desacetylrif * (1 + cl_time_max * t / (cl_t50 + t))
    cl_nonmet <- cl_base * (1 - fm_desacetylrif)
    cl_desacetylrif <- cl_desacetylrif_base * (1 + cl_time_max_desacetylrif * t / (cl_t50 + t))

    # 4. Micro-rate constants (1/h)
    k_met <- cl_met / vc
    k_nonmet <- cl_nonmet / vc
    kel_desacetylrif <- cl_desacetylrif / vc

    # 5. ODE system (Figure S2). Both compartments carry amounts in mg without
    #    molecular-weight conversion, matching the mass-balance diagram in Figure S2.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (k_nonmet + k_met) * central
    d/dt(central_desacetylrif) <- k_met * central - kel_desacetylrif * central_desacetylrif

    # 6. Plasma concentration predictions (mg/L) and combined residual error
    Cc <- central / vc
    Cc_desacetylrif <- central_desacetylrif / vc

    Cc ~ add(addSd) + prop(propSd)
    Cc_desacetylrif ~ add(addSd_desacetylrif) + prop(propSd_desacetylrif)
  })
}
