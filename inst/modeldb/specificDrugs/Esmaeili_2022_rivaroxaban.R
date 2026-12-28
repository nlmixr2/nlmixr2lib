Esmaeili_2022_rivaroxaban <- function() {
  description <- paste(
    "Sequential population pharmacokinetic-pharmacodynamic model for oral",
    "rivaroxaban in Iranian adult patients (Esmaeili 2022). The PK layer is a",
    "one-compartment oral model with first-order absorption (ka fixed at",
    "0.821 1/h from Willmann 2018) and first-order elimination; MDRD-estimated",
    "creatinine clearance (CRCL) and numeric Child-Turcotte-Pugh hepatic-function",
    "score (SCORE_CTP) enter CL/F as weighted-average-normalized power terms.",
    "Three direct-effect (no-delay) pharmacodynamic biomarkers are driven by",
    "predicted rivaroxaban plasma concentration (Cc): prothrombin time (PT,",
    "linear model with baseline), activated partial thromboplastin time (aPTT,",
    "linear model with baseline), and LMWH-calibrated anti-factor Xa activity",
    "(antiFXa, sigmoidal Emax model without baseline). No covariates were",
    "retained on V/F or on any PD parameter.",
    sep = " "
  )
  reference <- paste(
    "Esmaeili T, Rezaee M, Abdar Esfahani M, Davoudian A, Omidfar D, Rezaee S.",
    "Rivaroxaban population pharmacokinetic and pharmacodynamic modeling in",
    "Iranian patients.",
    "J Clin Pharm Ther. 2022;47(8):1284-1292.",
    "doi:10.1111/jcpt.13673.",
    sep = " "
  )
  vignette <- "Esmaeili_2022_rivaroxaban"

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the MDRD equation (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Calculated using the Modification of Diet in Renal Disease (MDRD)",
        "equation (Methods 2.1, Table 1 footnote c). Cohort median 63.8",
        "(range 23.5-128.5) mL/min/1.73 m^2 (Table 1); population weighted",
        "average used for normalization in Equation 3 is 62.3 mL/min/1.73 m^2",
        "(Section 3.3, p. 1287). Enters CL/F as (CRCL / 62.3)^cov_crcl_cl.",
        sep = " "
      ),
      source_name = "CLCr"
    ),
    SCORE_CHILD_PUGH = list(
      description = "Child-Turcotte-Pugh (CTP) numeric hepatic-function score (5-15 points)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Numeric Child-Turcotte-Pugh hepatic-function score (Methods 2.1,",
        "Table 1). Cohort median 5 (range 5-8; patients with cirrhosis were",
        "excluded); population weighted average used for normalization in",
        "Equation 3 is 5.7 (Section 3.3, p. 1287). Enters CL/F as",
        "(SCORE_CTP / 5.7)^cov_score_ctp_cl.",
        sep = " "
      ),
      source_name = "CTP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 64 years (range 36-86, Table 1)."
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened via Monolix COSSAC ('sex') and not retained (Methods 2.4). Cohort 36/69 female (52.2%, Table 1)."
    ),
    HT = list(
      description = "Body height",
      units = "m",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 1.65 m (range 1.49-1.85, Table 1)."
    ),
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 70 kg (range 46-112, Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 25.8 kg/m^2 (range 18.0-49.1, Table 1)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 1.81 m^2 (range 1.42-2.31, Table 1)."
    ),
    LBM = list(
      description = "Lean body mass (Boer equation)",
      units = "kg",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 49.6 kg (range 34.8-72.0, Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 4.6 g/dL (range 3.0-6.5, Table 1)."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 15.0 mg/dL (range 7.0-52.9, Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened via Monolix COSSAC and not retained (Methods 2.4). Median 1.10 mg/dL (range 0.27-2.60, Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 69L,
    n_studies = 1L,
    n_observations = "126 rivaroxaban plasma concentrations (range 7-898 ng/mL; LLOQ 3 ng/mL, linear to 1600 ng/mL), with simultaneous PT, aPTT, and anti-factor Xa activity measurements collected closely before and 1-4 h after dosing in the fasting state (Methods 2.2-2.3, Results 3.2).",
    age_range = "36-86 years",
    age_median = "64 years",
    weight_range = "46-112 kg",
    weight_median = "70 kg",
    height_range = "1.49-1.85 m (median 1.65 m)",
    bmi_range = "18.0-49.1 kg/m^2 (median 25.8 kg/m^2)",
    bsa_range = "1.42-2.31 m^2 (median 1.81 m^2)",
    sex_female_pct = 52.2,
    race_ethnicity = "Iranian patients (100%)",
    disease_state = "61 patients with non-valvular atrial fibrillation (NVAF) and 8 patients with other approved rivaroxaban indications including pulmonary embolism (PE) and deep vein thrombosis (DVT). Patients with internal bleeding, cirrhosis, history of stroke or transient ischemic attack, concurrent anticoagulants, or PK-interacting drugs were excluded (Methods 2.1, Results 3.1).",
    dose_range = "Oral rivaroxaban at steady state (>= 7 days): 10 mg q24h (n = 7), 15 mg q24h (n = 24), 20 mg q24h (n = 37), and 20 mg q12h (n = 1) (Methods 2.1, Table 1).",
    regions = "Iran (Chamran Hospital and Erythron Laboratory, Isfahan, Iran; Feb-May 2019).",
    renal_function = "MDRD creatinine clearance: median 63.8 (range 23.5-128.5) mL/min/1.73 m^2; population weighted average 62.3 mL/min/1.73 m^2 (Table 1, Section 3.3).",
    hepatic_function = "Child-Turcotte-Pugh score: median 5 (range 5-8); population weighted average 5.7 (Table 1, Section 3.3). Serum albumin median 4.6 g/dL (3.0-6.5); total bilirubin median 1.10 mg/dL (0.27-2.60).",
    notes = paste(
      "Baseline demographics from Table 1 (p. 1286): 33 men (48%), 36 women",
      "(52.2%). Also screened in COSSAC (Methods 2.4) but not retained: body",
      "fat % (Boer equation, median 28%, range 13-54%), rivaroxaban dose, and",
      "clinical indication. Rivaroxaban plasma concentration was measured by",
      "HPLC-MS/MS; PT and aPTT by Fisherbrand reagents; anti-factor Xa activity",
      "by STA-Liquid Anti-Xa chromogenic assay calibrated to LMWH (Diagnostica",
      "Stago, calibration range 0.1-2 IU/mL, values outside range left/right",
      "censored in Monolix). Sequential PK/PD estimation used Monolix 2019R2",
      "(SAEM) with 1000-replicate bootstrap validation via RSMLX 2.0.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # PK structural parameters (Table 2, p. 1287; Section 3.2-3.3, p. 1287;
    # Equation 3, p. 1288). Ka was fixed to the literature value of
    # 0.821 1/h from Willmann et al. (2018) because sparse sampling did not
    # support precise estimation (Section 3.2 & Discussion, p. 1287, 1289).
    # CL/F is reported as 3.7 L/h in Table 2, Section 3.3, and Equation 3
    # (Abstract and Discussion report the unrounded 3-sig-fig value 3.68 L/h).
    # =====================================================================
    lka <- fixed(log(0.821)); label("First-order absorption rate constant, from Willmann 2018 (1/h)") # Table 2 & Section 3.2 (p. 1287): Ka = 0.821 1/h, fixed from Willmann 2018 (ref 4)
    lvc <- log(61.2);         label("Apparent oral volume of distribution (L)")                      # Table 2 (p. 1287): final PK V/F = 61.2 L (RSE 10%; bootstrap 59.5, 90% CI 48.8-78.0)
    lcl <- log(3.7);          label("Apparent oral clearance (L/h)")                                 # Table 2, Section 3.3, Equation 3 (p. 1287-1288): CL/F = 3.7 L/h (RSE 8%; bootstrap 3.6, 90% CI 3.1-4.2; Abstract/Discussion print 3.68 L/h)

    # =====================================================================
    # PK covariate effects on CL/F (Table 2, p. 1287; Equation 3, p. 1288):
    #   (CL/F)_i = 3.7 * (CLCr_i / 62.3)^0.89 * (CTP_i / 5.7)^(-1.76) * exp(eta_CL)
    # =====================================================================
    cov_crcl_cl      <-  0.89; label("Power exponent of MDRD creatinine clearance on CL/F (unitless)") # Table 2 & Equation 3 (p. 1287-1288): beta_1 = 0.89 (RSE 31%, Wald p = 0.0013; bootstrap 0.98, 90% CI 0.38-1.55)
    cov_score_child_pugh_cl <- -1.76; label("Power exponent of Child-Turcotte-Pugh score on CL/F (unitless)") # Table 2 & Equation 3 (p. 1287-1288): beta_2 = -1.76 (RSE 32%, Wald p = 0.0018; bootstrap -1.78, 90% CI -2.95 to -0.87)

    # =====================================================================
    # PK inter-individual variability (Table 2, p. 1287; log-normal, Eq. 1).
    # Translated from CV% via omega^2 = log(CV^2 + 1):
    #   V/F  CV 21% -> log(0.21^2 + 1) = 0.0431552
    #   CL/F CV 61% -> log(0.61^2 + 1) = 0.316342
    # =====================================================================
    etalvc ~ 0.0431552 # Table 2 (p. 1287): 'IIV of V/F (%)' = 21% (RSE 28%; bootstrap 31%, 90% CI 12-33%); omega^2 = log(0.21^2 + 1)
    etalcl ~ 0.316342  # Table 2 (p. 1287): 'IIV of CL/F (%)' = 61% (RSE 11%; bootstrap 56%, 90% CI 49-77%); omega^2 = log(0.61^2 + 1)

    # =====================================================================
    # PK residual variability (Table 2, p. 1287; proportional error b).
    # =====================================================================
    propSd <- 0.38; label("Proportional residual error on rivaroxaban plasma concentration (fraction)") # Table 2 (p. 1287): proportional error b = 0.38 (RSE 11%; bootstrap 0.35, 90% CI 0.31-0.40)

    # =====================================================================
    # PD model 1: Prothrombin time (PT, s) -- direct linear model
    #   PT = PT0 + S * Cc  (Table 3, p. 1287; Section 3.4 & Table 4, p. 1288)
    # Per Methods 2.4 (p. 1286), IIV on PT0 is NORMAL (Eq. 2: P_i = P_TV + eta_i),
    # whereas IIV on S is log-normal (Eq. 1: P_i = P_TV * exp(eta_i)).
    #   PT0 CV 2% on 12.6 s -> SD = 0.02 * 12.6 = 0.252 s, var = 0.063504 s^2
    #   S   CV 54%          -> omega^2 = log(0.54^2 + 1) = 0.255882
    # =====================================================================
    rbase_pt  <- 12.6;       label("Baseline prothrombin time (s)")                                  # Table 4 (p. 1288): PT0 = 12.6 s (RSE 2%; bootstrap 12.6, 90% CI 12.0-13.2)
    lslope_pt <- log(0.018); label("Linear slope of prothrombin time on concentration (s/(ng/mL))")  # Table 4 (p. 1288): PT slope S = 0.018 s*mL/ng (RSE 10%; bootstrap 0.018, 90% CI 0.015-0.021)
    etarbase_pt  ~ 0.063504  # Table 4 (p. 1288): 'IIV of PT0 (%)' = 2% (RSE 33%; bootstrap 3%, 90% CI 2-5%); normal IIV (Eq. 2), var = (0.02 * 12.6)^2 = 0.063504 s^2
    etalslope_pt ~ 0.255882  # Table 4 (p. 1288): 'IIV of S (%)' = 54% (RSE 13%; bootstrap 53%, 90% CI 19-83%); log-normal IIV (Eq. 1), omega^2 = log(0.54^2 + 1)
    propSd_PT <- 0.12;       label("Proportional residual error on prothrombin time (fraction)")     # Table 4 (p. 1288): PT proportional error b = 0.12 (RSE 9%; bootstrap 0.12, 90% CI 0.10-0.14)

    # =====================================================================
    # PD model 2: Activated partial thromboplastin time (aPTT, s) -- direct
    # linear model:
    #   aPTT = aPTT0 + S * Cc  (Table 3, p. 1287; Section 3.4, p. 1288)
    # Note: Table 4 footnote e erroneously prints 'aPTT0 + S x LnCRX', but
    # Section 3.4 (p. 1288) and Discussion (p. 1291) explicitly select the
    # linear model (rejecting LnCRX for -0.88 slope-intercept collinearity),
    # Table 4 prints slope units s*mL/ng, and linear scaling matches Figs 1C/2C.
    # Per Methods 2.4 (p. 1286), IIV on aPTT0 is NORMAL (Eq. 2) and IIV on
    # S is log-normal (Eq. 1):
    #   aPTT0 CV 15% on 35.0 s -> SD = 0.15 * 35.0 = 5.25 s, var = 27.5625 s^2
    #   S     CV 28%           -> omega^2 = log(0.28^2 + 1) = 0.0754784
    # =====================================================================
    rbase_aptt  <- 35.0;       label("Baseline activated partial thromboplastin time (s)")                         # Table 4 (p. 1288): aPTT0 = 35.0 s (RSE 3%; bootstrap 34.7, 90% CI 33.1-36.5)
    lslope_aptt <- log(0.033); label("Linear slope of activated partial thromboplastin time on concentration (s/(ng/mL))") # Table 4 (p. 1288): aPTT slope S = 0.033 s*mL/ng (RSE 11%; bootstrap 0.033, 90% CI 0.026-0.042)
    etarbase_aptt  ~ 27.5625   # Table 4 (p. 1288): 'IIV of aPTT0 (%)' = 15% (RSE 16%; bootstrap 13%, 90% CI 5-18%); normal IIV (Eq. 2), var = (0.15 * 35.0)^2 = 27.5625 s^2
    etalslope_aptt ~ 0.0754784 # Table 4 (p. 1288): 'IIV of S (%)' = 28% (RSE 29%; bootstrap 45%, 90% CI 23-81%); log-normal IIV (Eq. 1), omega^2 = log(0.28^2 + 1)
    propSd_aPTT <- 0.13;       label("Proportional residual error on activated partial thromboplastin time (fraction)") # Table 4 (p. 1288): aPTT proportional error b = 0.13 (RSE 10%; bootstrap 0.12, 90% CI 0.09-0.15)

    # =====================================================================
    # PD model 3: Anti-factor Xa activity (antiFXa, IU/mL, LMWH-calibrated)
    # -- direct sigmoidal Emax model without baseline (Table 3, p. 1287;
    # Section 3.4 & Table 4, p. 1288; Discussion, p. 1291):
    #   antiFXa = Emax * Cc^gamma / (EC50^gamma + Cc^gamma)
    # IIV of Emax was not estimated (Table 4). Hill coefficient (gamma) was
    # estimated on the natural scale in Monolix (gamma_pop = 1.44) with
    # log-normal IIV (CV 108% -> omega^2 = log(1.08^2 + 1) = 0.773067).
    # EC50 IIV: CV 24% -> omega^2 = log(0.24^2 + 1) = 0.0560022.
    # =====================================================================
    lemax <- log(4.0); label("Maximum anti-factor Xa activity (IU/mL)")                                    # Table 4 (p. 1288): Emax = 4.0 IU/mL (RSE 8%; bootstrap 4.0, 90% CI 3.5-4.5; IIV not estimated)
    lec50 <- log(180); label("Rivaroxaban concentration at half-maximal anti-factor Xa activity (ng/mL)")  # Table 4 (p. 1288): EC50 = 180 ng/mL (RSE 9%; bootstrap 182, 90% CI 155-210)
    hill  <- 1.44;     label("Hill coefficient of the anti-factor Xa activity Emax model (unitless)")      # Table 4 (p. 1288): gamma = 1.44 (RSE 17%; bootstrap 1.45, 90% CI 1.09-1.99); Monolix natural-scale gamma_pop
    etalec50 ~ 0.0560022 # Table 4 (p. 1288): 'IIV of EC50 (%)' = 24% (RSE 31%; bootstrap 25%, 90% CI 14-41%); log-normal IIV (Eq. 1), omega^2 = log(0.24^2 + 1)
    etahill  ~ 0.773067  # Table 4 (p. 1288): 'IIV of gamma (%)' = 108% (RSE 14%; bootstrap 114%, 90% CI 74-169%); log-normal IIV (Eq. 1), omega^2 = log(1.08^2 + 1)
    propSd_antiFXa <- 0.31; label("Proportional residual error on anti-factor Xa activity (fraction)")     # Table 4 (p. 1288): anti-factor Xa proportional error b = 0.31 (RSE 12%; bootstrap 0.30, 90% CI 0.24-0.36)
  })

  model({
    # 1. Individual PK parameters (Equation 3, p. 1288)
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * (CRCL / 62.3)^cov_crcl_cl * (SCORE_CHILD_PUGH / 5.7)^cov_score_child_pugh_cl

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment oral ODE system
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Plasma rivaroxaban concentration (ng/mL; dose in mg, vc in L -> mg/L * 1000 = ng/mL)
    Cc <- central / vc * 1000

    # 5. Direct-effect PD biomarkers driven by predicted plasma concentration Cc
    #    PT (s) and aPTT (s): linear models with normally distributed baselines (Eq. 2)
    rbase_pt_i   <- rbase_pt + etarbase_pt
    slope_pt     <- exp(lslope_pt + etalslope_pt)
    PT           <- rbase_pt_i + slope_pt * Cc

    rbase_aptt_i <- rbase_aptt + etarbase_aptt
    slope_aptt   <- exp(lslope_aptt + etalslope_aptt)
    aPTT         <- rbase_aptt_i + slope_aptt * Cc

    #    Anti-factor Xa activity (IU/mL): direct sigmoidal Emax model without baseline.
    #    max(Cc, 0) guards against tiny negative solver noise under non-integer hill_i.
    emax    <- exp(lemax)
    ec50    <- exp(lec50 + etalec50)
    hill_i  <- hill * exp(etahill)
    cc_pos  <- max(Cc, 0)
    antiFXa <- emax * cc_pos^hill_i / (ec50^hill_i + cc_pos^hill_i)

    # 6. Residual error models (proportional on all four endpoints)
    Cc      ~ prop(propSd)
    PT      ~ prop(propSd_PT)
    aPTT    ~ prop(propSd_aPTT)
    antiFXa ~ prop(propSd_antiFXa)
  })
}
