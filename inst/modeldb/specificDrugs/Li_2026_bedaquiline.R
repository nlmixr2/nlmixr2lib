Li_2026_bedaquiline <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for oral",
    "bedaquiline in Chinese adults with pulmonary multidrug-resistant",
    "tuberculosis (Li 2026). Body weight scales CL/F (fixed allometric exponent",
    "0.75) and Vc/F (fixed exponent 1) referenced to 54 kg, and serum albumin",
    "scales CL/F via a power function referenced to 40.5 g/L."
  )
  reference <- paste(
    "Li J, Zhang R, Ma X, Zhou F, Cai X.",
    "Population Pharmacokinetics and QTc Prolongation of Bedaquiline in",
    "Chinese Patients with Multidrug-Resistant Tuberculosis Using Sparse",
    "Sampling Data.",
    "Drug Des Devel Ther. 2026;20:633681. doi:10.2147/DDDT.S633681.",
    sep = " "
  )
  vignette <- "Li_2026_bedaquiline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight (time-invariant in the retrospective TDM dataset;",
        "8 missing values imputed to the cohort median of 54 kg, IQR 48-60 kg,",
        "range 30-92.5 kg). Scales CL/F as (WT / 54)^0.75 and Vc/F as",
        "(WT / 54)^1 (Li 2026 Results equations and Discussion)."
      ),
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline serum albumin (time-invariant; 6 missing values imputed to",
        "the cohort median of 40.5 g/L, IQR 35.8-43.7 g/L). Scales CL/F as",
        "(ALB / 40.5)^0.873 (Li 2026 Results equations and Table 2)."
      ),
      source_name = "ALB"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    n_observations = paste(
      "241 plasma bedaquiline concentrations (median 2 per patient, range",
      "1-11; 86 during loading phase and 155 during maintenance phase).",
      "Assayed by LC-MS/MS (LLOQ 1.0 mg/L, linear range 1.0-40.0 mg/L); BLQ",
      "observations imputed as LLOQ/2 (M5 method)."
    ),
    age_range = ">=18 years (inclusion criterion; IQR 29-58 years)",
    age_median = "37 years (IQR 29-58 years)",
    weight_range = "30-92.5 kg",
    weight_median = "54 kg (IQR 48-60 kg)",
    bmi_median = "19.5 kg/m^2 (IQR 17.6-21.3 kg/m^2)",
    albumin_median = "40.5 g/L (IQR 35.8-43.7 g/L)",
    sex_female_pct = 36.9,
    race_ethnicity = c(Chinese = 100),
    disease_state = paste(
      "Pulmonary multidrug-resistant tuberculosis: 60.4% MDR-TB (67/111),",
      "36.9% pre-XDR-TB (41/111), 2.7% XDR-TB (3/111); comorbidities included",
      "diabetes (18.9%) and hypertension (10.8%)."
    ),
    dose_range = paste(
      "Standard oral bedaquiline regimen: 400 mg once daily (QD) for 2 weeks",
      "(loading phase), followed by 200 mg three times weekly (TIW) for 22",
      "weeks (maintenance phase)."
    ),
    co_medication = paste(
      "Concomitant QTc-prolonging drugs: clofazimine 82.0% (91/111),",
      "levofloxacin 35.1% (39/111), moxifloxacin 15.3% (17/111)."
    ),
    regions = paste(
      "China (single center: Zhejiang Hospital of Integrated Traditional",
      "Chinese and Western Medicine, Hangzhou, Zhejiang, Jan 2020 - Dec 2025)"
    ),
    notes = paste(
      "Baseline demographics from Table 1 (Li et al. 2026); cohort weight",
      "range 30-92.5 kg from Methods (Model-Based Simulation). Exclusions:",
      "baseline QTcF > 450 ms, severe hepatic impairment (ALT > 3x ULN),",
      "severe renal impairment (CrCL < 30 mL/min), pregnancy or lactation."
    )
  )

  ini({
    # Structural PK parameters (Table 2 and Results final model equations)
    lka <- log(0.207); label("First-order absorption rate constant (1/h)") # Table 2: Ka = 0.207 h^-1 (RSE 19.0%; bootstrap median 0.174, 95% CI 0.080-0.271)
    lcl <- log(1.07); label("Apparent clearance CL/F at WT 54 kg and ALB 40.5 g/L (L/h)") # Table 2: CL/F = 1.07 L/h (RSE 23.0%; bootstrap median 0.95, 95% CI 0.38-1.61)
    lvc <- log(23.7); label("Apparent central volume Vc/F at WT 54 kg (L)") # Table 2: Vc/F = 23.7 L (RSE 28.0%; bootstrap median 19.6, 95% CI 4.3-35.5)
    lq <- log(21.6); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2: Q/F = 21.6 L/h (RSE 14.0%; bootstrap median 19.0, 95% CI 11.3-27.6)
    lvp <- log(360); label("Apparent peripheral volume Vp/F (L)") # Table 2: Vp/F = 360.0 L (RSE 12.0%; bootstrap median 365.0, 95% CI 291.4-701.3); Results equation prints unit typo 'L/h'

    # Covariate effects (Results final model equations, Table 2, and Discussion)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Results equation: (WT / 54)^0.75; standard allometric exponent not estimated in Table 2
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Results equation: (WT / 54)^1; Discussion: 'body weight also affected Vc/F (exponent fixed to 1)'
    cov_alb_cl <- 0.873; label("Power exponent of serum albumin on CL/F (unitless)") # Table 2: Alb on CL/F = 0.873 (RSE 20.0%; bootstrap median 0.999, 95% CI 0.06-2.59)

    # Inter-individual variability: omega^2 = log(CV^2 + 1) from Table 2 %CV
    etalcl ~ log(0.212^2 + 1) # Table 2: IIV CL/F = 21.2% CV (RSE 50.0%, shrinkage 78.0%; bootstrap median 23.4%, 95% CI 3.57-60.4%)
    etalvc ~ fixed(0) # Results equation writes exp(eta_Vc) but Table 2 reports no IIV estimate for Vc/F; held at zero rather than inventing a variance
    etalq ~ log(0.691^2 + 1) # Table 2: IIV Q/F = 69.1% CV (RSE 23.0%, shrinkage 40.0%; bootstrap median 68.5%, 95% CI 39.9-103.5%)
    etalvp ~ log(0.455^2 + 1) # Table 2: IIV Vp/F = 45.5% CV (RSE 21.0%, shrinkage 35.0%; bootstrap median 46.2%, 95% CI 32.4-85.5%)

    # Residual unexplained variability (Table 2)
    propSd <- 0.0913; label("Proportional residual error (fraction)") # Table 2: Proportional error = 9.13% CV (RSE 16.0%, shrinkage 17.0%; bootstrap median 9.06%, 95% CI 5.41-11.50%)
  })

  model({
    # 1. Covariate scaling factors (referenced to Table 1 cohort medians: 54 kg, 40.5 g/L)
    wt_cl <- (WT / 54)^cov_wt_cl
    wt_vc <- (WT / 54)^cov_wt_vc
    alb_cl <- (ALB / 40.5)^cov_alb_cl

    # 2. Individual PK parameters (Results final model equations)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt_cl * alb_cl
    vc <- exp(lvc + etalvc) * wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with first-order oral absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (dose in mg, volume in L -> mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
