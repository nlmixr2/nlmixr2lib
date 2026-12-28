Balevic_2024_abatacept <- function() {
  description <- "Two-compartment population PK model for intravenous abatacept in adults hospitalized with moderate to severe COVID-19 (Balevic 2024, ACTIV-1 IM trial), with linear elimination, power scaling of body weight (70 kg reference) on CL and V1, IIV on CL only, and a proportional residual error."
  reference <- "Balevic SJ, Benjamin DK Jr, Powderly WG, et al; ACTIV-1 IM Study Group. Abatacept Pharmacokinetics and Exposure Response in Patients Hospitalized With COVID-19: A Secondary Analysis of the ACTIV-1 IM Randomized Clinical Trial. JAMA Netw Open. 2024;7(4):e247615. doi:10.1001/jamanetworkopen.2024.7615"
  vignette <- "Balevic_2024_abatacept"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # What each ODE state holds, in what amount units, in what biological matrix.
  compartmentData <- list(
    central = list(analyte = "abatacept", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "abatacept", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 70 kg ('a power relationship for weight normalized to a 70-kg adult on V1 and CL', Balevic 2024 Results). Power exponents 0.62 on CL and 0.50 on V1 (Table 2). Cohort median 91 kg (range 38.6-243.6; Table 1). Baseline value; the dose was a single infusion so time variation is moot.",
      source_name = "WT"
    )
  )

  # Covariates screened (Supplement 2 eMethods) and retained in the authors'
  # 'full' covariate model, but dropped from the final (reduced) model. The
  # full-model estimates are not printed anywhere in the paper or supplement.
  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Effect on CL and V1 retained in the full covariate model (normalized to the population median), then removed for collinearity with weight (Balevic 2024 Results, Population Pharmacokinetic Model Development). Full-model estimates not reported.",
      source_name = "BMI"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL and V1 (Supplement 2 eMethods); not retained.",
      source_name = "SEX"
    ),
    ECMO_STATUS = list(
      description = "Extracorporeal membrane oxygenation at the time of PK sampling",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ECMO)",
      notes = "Screened on CL and V1 (Supplement 2 eMethods); not retained. Post hoc CL was higher in the 8 patients ever on ECMO (median 0.07 vs 0.04 L/h; Results).",
      source_name = "ECMO"
    ),
    CONMED_DEXAMETHASONE = list(
      description = "Concomitant dexamethasone at the time of PK sampling",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dexamethasone)",
      notes = "Screened on CL (Supplement 2 eMethods); not retained. Tocilizumab and baricitinib (ever used) were screened the same way.",
      source_name = "dexamethasone"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 395L,
    n_observations = 848L,
    n_studies = 1L,
    age_range = "19-89 years (median 55)",
    weight_range = "38.6-243.6 kg (median 91)",
    sex_female_pct = 36.7,
    race_ethnicity = c(
      White = 60.5,
      Black = 12.2,
      Asian = 3.8,
      `American Indian or Alaska Native` = 1.3,
      Other = 16.2,
      Unknown = 6.1,
      `Hispanic or Latino` = 41.3
    ),
    disease_state = "Adults hospitalized with moderate to severe COVID-19 (8-point ordinal scale at baseline: 2 = 8.6%, 3 = 33.2%, 4 = 53.7%, 5 = 4.6%); 86.1% on dexamethasone; 57.8% obese; median BMI 31.1.",
    dose_range = "Single 10 mg/kg IV infusion over approximately 30 minutes, maximum 1000 mg (median 10 mg/kg, range 4.1-12.9; median 910 mg, range 386-1000 mg).",
    regions = "Multinational (ACTIV-1 IM master protocol; country breakdown not reported in the PK analysis).",
    notes = "Secondary PK / exposure-response analysis of the abatacept arm of the ACTIV-1 IM randomized trial (October 2020 - December 2021). Sparse sampling: day 1 within 24 h post-dose, day 8, and day 29; median 2 samples per patient (range 1-4). Serum ELISA (LLOQ 1.00 ng/mL); BQL samples excluded. Fit in Phoenix NLME 8.4 with FOCE-ELS. Balevic 2024 Results and Table 1; Supplement 2 eMethods."
  )

  ini({
    # Final population PK model, Balevic 2024 Table 2. Time in hours.
    lcl <- log(0.031); label("Clearance at 70 kg (L/h)") # Table 2: CL = 0.031 L/h/70 kg (RSE 3.76%)
    lvc <- log(4.40); label("Central volume V1 at 70 kg (L)") # Table 2: V1 = 4.40 L/70 kg (RSE 3.70%)
    lq <- log(0.031); label("Intercompartmental clearance Q (L/h)") # Table 2: Q = 0.031 L/h (RSE 32.17%)
    lvp <- log(4.49); label("Peripheral volume V2 (L)") # Table 2: V2 = 4.49 L (RSE 8.46%)

    cov_wt_cl <- 0.62; label("Power exponent of WT/70 on CL (unitless)") # Table 2: 'Exponential scaling of weight/70 kg on CL' = 0.62 (RSE 13.21%)
    cov_wt_vc <- 0.50; label("Power exponent of WT/70 on V1 (unitless)") # Table 2: 'Exponential scaling of weight/70 kg on V1' = 0.50 (RSE 26.38%)

    # IIV on CL only (IIV on V1, V2, Q removed for shrinkage > 30%; Supplement 2
    # eResults). Supplement 2 eMethods defines %CV = 100 * sqrt(omega^2), so
    # omega^2 = 0.3208^2 = 0.10291.
    etalcl ~ 0.10291 # Table 2: IIV CL = 32.08 %CV (RSE 20.01%)

    # Multiplicative error Cobs = Cpred * (1 + eps) (Supplement 2 eMethods Eq. 3),
    # reported as a percent standard deviation.
    propSd <- 0.2766; label("Proportional residual error (fraction)") # Table 2: 'Multiplicative error (%)' = 27.66 (RSE 7.23%)
  })

  model({
    # Covariate equations, Balevic 2024 Methods (Pharmacokinetic Model
    # Development and Simulations): CL = tvCL * (WT/70)^dClwt * exp(etaCL);
    # V1 = tvV1 * (WT/70)^dVwt; V2 = tvV2; Q = tvQ.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L, the paper's concentration unit.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
