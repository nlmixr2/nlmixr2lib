Yang_2026_voriconazole <- function() {
  description <- "One-compartment population pharmacokinetic model with first-order absorption (ka and F fixed) and zero-order intravenous infusion for voriconazole in Chinese hospitalised adults managed in ICU and non-ICU wards (Yang 2026); clearance carries median-normalised power effects of age, body weight, C-reactive protein, serum albumin, total bilirubin and serum creatinine, with a combined additive-plus-proportional residual error."
  reference <- "Yang L, Yaling C, Li L, Lu H, Zeng X, Chen H. Population Pharmacokinetics and Exposure-Response Analysis of Voriconazole in ICU and Non-ICU Hospitalized Adults. Infect Drug Resist. 2026;19:636395. doi:10.2147/IDR.S636395"
  vignette <- "Yang_2026_voriconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "voriconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "voriconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 70 years, (AGE / 70)^cov_age_cl (Yang 2026 Supplemental File 2, $PK: COV1 = (AGE/70)**THETA(7)). Cohort median 70, range 20-94 years (Table 1).",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 55 kg, (WT / 55)^cov_wt_cl (Supplemental File 2, $PK: COV2 = (WT/55)**THETA(8)). Weight enters CL only; V carries no covariate. Cohort median 55, range 30-85 kg (Table 1); 29.8% of patients had weight missing and imputed to the cohort median (Supplementary Table S2).",
      source_name = "WT"
    ),
    CRP = list(
      description = "C-reactive protein (standard clinical assay), time-varying: the measurement closest to each voriconazole concentration within the treatment episode",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 40 mg/L, (CRP / 40)^cov_crp_cl (Supplemental File 2, $PK: COV4 = (CRP/40)**THETA(9)). Cohort median 40.5, range 0.1-250 mg/L (Table 1); 7.5% missing, imputed to the cohort median (Table S2).",
      source_name = "CRP"
    ),
    ALB = list(
      description = "Serum albumin, time-varying (closest measurement to each concentration)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 30 g/L, (ALB / 30)^cov_alb_cl (Supplemental File 2, $PK: COV7 = (ALB/30)**THETA(10)). Note the normalising value 30 differs from the Table 1 cohort median of 31.0 g/L; the control stream is followed. Range 20.1-47.0 g/L.",
      source_name = "ALB"
    ),
    TBILI = list(
      description = "Total serum bilirubin, time-varying (closest measurement to each concentration)",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 6.5 umol/L, (TBILI / 6.5)^cov_tbili_cl (Supplemental File 2, $PK: COV9 = (TOTBLI/6.5)**THETA(11)). Table 1 cohort median 6.9, range 1.8-47.2 umol/L; the control stream's 6.5 is followed.",
      source_name = "TOTBLI"
    ),
    CREAT = list(
      description = "Serum creatinine, time-varying (closest measurement to each concentration)",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 68 umol/L, (CREAT / 68)^cov_creat_cl (Supplemental File 2, $PK: COV11 = (CREATININE/68)**THETA(12)). Cohort median 67.8, range 26-434 umol/L (Table 1).",
      source_name = "CREATININE"
    )
  )

  covariatesDataExcluded <- list(
    PLT = list(
      description = "Platelet count",
      units = "10^9/L",
      type = "continuous",
      notes = "Carried forward from univariable screening (dOFV -7.057) and removed first in backward elimination (Supplementary Table S3)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Carried forward from univariable screening (dOFV -10.391) and removed in backward elimination (Supplementary Table S3)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Not significant in univariable screening (dOFV -0.488; Supplementary Table S3)."
    ),
    DBIL = list(
      description = "Direct (conjugated) bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Carried forward from univariable screening (dOFV -16.074) and removed in backward elimination (Supplementary Table S3)."
    ),
    SEXF = list(
      description = "Sex indicator, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Not significant in univariable screening (dOFV -0.036; Supplementary Table S3)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 292L,
    n_studies = 1L,
    n_observations = 473L,
    age_range = "20-94 years",
    age_median = "70 years",
    weight_range = "30-85 kg",
    weight_median = "55 kg",
    sex_female_pct = 20.5,
    race_ethnicity = c(Chinese = 100),
    care_setting = c(non_ICU = 217L, ICU = 75L),
    route = c(IV_only = 244L, PO_only = 1L, switched = 47L),
    disease_state = "Hospitalised adults (respiratory and critical-care wards) receiving voriconazole for invasive fungal infection, predominantly pulmonary (76.7%); Aspergillus spp. 41.6%, Candida spp. 24.2% (Supplementary Table S1).",
    dose_range = "IV loading 6 mg/kg q12h for 24 h then 4 mg/kg q12h; oral or enteral 200 mg q12h (100 mg q12h below 40 kg); adjusted clinically and by TDM.",
    regions = "Single centre: Changsha Central Hospital, Hunan, China (November 2023 - April 2025).",
    exposure_response = paste(
      "Not encoded as a model output: no logistic-regression intercept is printed in the paper or its",
      "supplement, so the published odds ratios cannot produce a probability. Treatment failure",
      "(72/292), multivariable: Cavg OR 1.461 per mg/L (95% CI 1.072-2.025), CRP OR 1.005 per mg/L",
      "(0.999-1.011), ICU vs non-ICU OR 7.843 (4.025-15.680) (Supplementary Table S6). Adverse drug",
      "reactions (33/292), multivariable: Cavg OR 0.72 (0.486-1.027), age OR 1.052 per year",
      "(1.011-1.098), ICU OR 2.297 (1-5.162) (Supplementary Table S7). Cavg was the model-predicted",
      "cumulative AUC from the first dose divided by time after first dose."
    ),
    notes = paste(
      "Retrospective single-centre TDM study; 473 concentrations, 459 (97.0%) sampled 10-13 h after",
      "the preceding dose (Results). HPLC-UV assay, LLOQ 0.16 mg/L. Continuous covariates with <40%",
      "missingness were imputed to the cohort median (Supplementary Table S2)."
    )
  )

  ini({
    # Absorption parameters fixed to literature values because trough-only
    # TDM sampling carries no absorption-phase information.
    lka <- fixed(log(1.2)); label("Absorption rate constant (1/h)")  # Table 2 'Ka (1/h)-FIX' = 1.2; Supplemental File 2 $THETA (1.2 FIX) ;3 Ka
    lfdepot <- fixed(log(0.84)); label("Oral bioavailability (fraction)")  # Table 2 'F-FIX' = 0.84; Supplemental File 2 $THETA (0.84 FIX) ;4 F

    lcl <- log(3.33); label("Clearance at the reference covariate values (L/h)")  # Table 2 final model CL = 3.33 L/h (RSE 10%)
    lvc <- log(92); label("Volume of distribution (L)")  # Table 2 final model V = 92 L (RSE 4%)

    # Power exponents on CL; each covariate is normalised by the value in
    # the control stream's $PK block (Supplemental File 2).
    cov_age_cl <- -0.54; label("Power exponent of AGE/70 on CL (unitless)")  # Table 2 'AGE on CL' = -0.54 (RSE 34%)
    cov_wt_cl <- 0.92; label("Power exponent of WT/55 on CL (unitless)")  # Table 2 'Weight on CL' = 0.92 (RSE 21%)
    cov_crp_cl <- -0.04; label("Power exponent of CRP/40 on CL (unitless)")  # Table 2 'CRP on CL' = -0.04 (RSE 34%)
    cov_alb_cl <- 0.99; label("Power exponent of ALB/30 on CL (unitless)")  # Table 2 'ALB on CL' = 0.99 (RSE 23%)
    cov_tbili_cl <- -0.21; label("Power exponent of TBILI/6.5 on CL (unitless)")  # Table 2 'Total bilirubin on CL' = -0.21 (RSE 31%)
    cov_creat_cl <- -0.23; label("Power exponent of CREAT/68 on CL (unitless)")  # Table 2 'Creatinine on CL' = -0.23 (RSE 30%)

    # IIV on CL only (exponential). Table 2 prints 32.6%; read as
    # sqrt(omega^2), so omega^2 = 0.326^2. See the vignette for the check
    # against Supplementary Table S5.
    etalcl ~ 0.106276  # Table 2 final model 'IIV-CL (%)' = 32.6 (RSE 15.7%, shrinkage 29%); 0.326^2

    # Residual error: W = IPRED*THETA(1) + THETA(2) with SIGMA 1 FIX, i.e.
    # an SD that is the SUM of proportional and additive parts (combined1).
    propSd <- 0.34; label("Proportional residual error (fraction)")  # Table 2 final model 'Proportional error' = 0.34 (RSE 20.9%)
    addSd <- 0.34; label("Additive residual error (mg/L)")  # Table 2 final model 'Additive error' = 0.34 (RSE 48.1%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (AGE / 70)^cov_age_cl *
      (WT / 55)^cov_wt_cl *
      (CRP / 40)^cov_crp_cl *
      (ALB / 30)^cov_alb_cl *
      (TBILI / 6.5)^cov_tbili_cl *
      (CREAT / 68)^cov_creat_cl
    vc <- exp(lvc)
    kel <- cl / vc

    # Oral / enteral doses enter the depot; intravenous infusions are
    # dosed into central with their recorded duration.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- exp(lfdepot)

    # mg / L = mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
