Wang_2022_doripenem <- function() {
  description <- "Two-compartment IV-infusion population PK model for doripenem in 12 healthy Chinese adult volunteers (0.25-1.0 g over 1 h and 1.0 g over 4 h), with body weight as a power covariate on peripheral volume of distribution (Wang 2022)."
  reference <- paste(
    "Wang Y, Liu X, Li K, Fan Y, Yu J, Wu H, Li Y, Wu X, Guo B, Li X,",
    "Hu J, Wu J, Cao G, Zhang J.",
    "Pharmacokinetics and Safety of Doripenem in Healthy Chinese Subjects",
    "and Monte Carlo Dosing Simulations.",
    "Antibiotics (Basel). 2022;11(7):958.",
    "doi:10.3390/antibiotics11070958.",
    sep = " "
  )
  vignette <- "Wang_2022_doripenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central     = list(analyte = "doripenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doripenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Wang 2022 Table 1: mean 61.3 kg (SD 9.71 kg, n = 12).",
        "Table 4 reports theta_BW on Vp = 0.713 (bootstrap median 0.700,",
        "95% CI 0.246-0.987) without printing the explicit covariate",
        "equation or reference weight. Encoded as a centered power model",
        "(WT / 61.3)^cov_wt_vp referenced to the Table 1 cohort mean weight",
        "(61.3 kg)."
      ),
      source_name        = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL, Vc, Vp, and Q in Wang 2022 Section 4.5; not retained. Table 1 mean 30.5 years (SD 7.17; eligibility 18-45 years)."
    ),
    SEXF = list(
      description        = "Biological sex, 1 = female",
      units              = "(binary)",
      type               = "binary",
      reference_category = "male",
      notes              = "Screened on CL, Vc, Vp, and Q in Wang 2022 Section 4.5; not retained. Table 1: 6 male, 6 female (50% female)."
    ),
    CRCL = list(
      description        = "Cockcroft-Gault creatinine clearance",
      units              = "mL/min",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL in Wang 2022 Section 4.5 (source name Ccr); not retained because healthy subjects had a narrow range (Table 1 mean 120 mL/min, SD 17.3)."
    ),
    CREAT = list(
      description        = "Serum creatinine",
      units              = "umol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL in Wang 2022 Section 4.5 (source name SCR); not retained."
    ),
    WBC = list(
      description        = "White blood cell count",
      units              = "10^9 cells/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL, Vc, Vp, and Q in Wang 2022 Section 4.5; not retained."
    ),
    TPRO = list(
      description        = "Total serum protein",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL, Vc, Vp, and Q in Wang 2022 Section 4.5; not retained."
    ),
    ALB = list(
      description        = "Serum albumin",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL, Vc, Vp, and Q in Wang 2022 Section 4.5; not retained."
    ),
    ALT = list(
      description        = "Alanine aminotransferase",
      units              = "U/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL in Wang 2022 Section 4.5; not retained."
    ),
    TBILI = list(
      description        = "Total bilirubin",
      units              = "umol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL in Wang 2022 Section 4.5 (source name TBIL); not retained."
    ),
    HGB = list(
      description        = "Hemoglobin",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on Vc, Vp, and Q in Wang 2022 Section 4.5; not retained."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 12L,
    n_studies      = 1L,
    age_range      = "18-45 years (eligibility); mean 30.5 years (SD 7.17)",
    weight_range   = "mean 61.3 kg (SD 9.71)",
    height_range   = "mean 164 cm (SD 9.59)",
    bmi_range      = "mean 22.8 kg/m^2 (SD 2.08)",
    sex_female_pct = 50,
    race_ethnicity = c(Chinese = 100),
    disease_state  = "Healthy Chinese adult volunteers",
    renal_function = "Cockcroft-Gault Ccr mean 120 mL/min (SD 17.3)",
    dose_range     = "Single IV infusions of 0.25 g, 0.5 g, and 1.0 g over 1 h (randomized 3-period crossover, 7-day washout) followed by 1.0 g over 4 h in the same 12 subjects",
    regions        = "China (Phase I Clinical Trial Center, Huashan Hospital affiliated to Fudan University, Shanghai; CTR20180182)",
    notes          = paste(
      "Baseline demographics from Wang 2022 Table 1 (n = 12; 6 male, 6 female).",
      "Dense plasma sampling pre-dose and at 15, 30, 45, 60, 75, 90, 105, 120,",
      "180, 240, 360, 480, 600, and 720 min post-infusion start (Section 4.3).",
      "Validated LC-MS/MS assay with LLOQ 0.100 mg/L (Section 4.4).",
      "NONMEM 7.4 with FOCEI; 1000-run bootstrap (100% convergence).",
      "Unbound fraction used in Monte Carlo PTA simulations was 0.915 (Section 4.5)."
    )
  )

  ini({
    # Structural PK parameters (Wang 2022 Table 4)
    lcl <- log(14.2); label("Clearance (L/h)")                                                   # Wang 2022 Table 4: CL = 14.2 L/h (bootstrap median 14.2, 95% CI 12.9-15.5)
    lvc <- log(8.17); label("Central volume of distribution (L)")                                # Wang 2022 Table 4: Vc = 8.17 L (bootstrap median 8.20, 95% CI 7.42-8.67)
    lq  <- log(8.54); label("Intercompartmental clearance (L/h)")                                # Wang 2022 Table 4: Q = 8.54 L/h (bootstrap median 8.59, 95% CI 7.30-9.72)
    lvp <- log(6.95); label("Peripheral volume of distribution at 61.3 kg (L)")                  # Wang 2022 Table 4: Vp = 6.95 L (bootstrap median 6.95, 95% CI 6.24-7.58)

    # Covariate effect (Wang 2022 Table 4; power form centered on Table 1 mean weight 61.3 kg)
    cov_wt_vp <- 0.713; label("Power exponent of body weight on peripheral volume (unitless)")     # Wang 2022 Table 4: theta_BW on Vp = 0.713 (bootstrap median 0.700, 95% CI 0.246-0.987)

    # Inter-individual variability (Wang 2022 Table 4; omega^2 = log(CV^2 + 1))
    etalcl ~ 0.022545   # Wang 2022 Table 4: BSV on CL = 15.1% (bootstrap 14.4%); log(0.151^2 + 1) = 0.022545
    etalvc ~ 0.023139   # Wang 2022 Table 4: BSV on Vc = 15.3% (bootstrap 14.3%); log(0.153^2 + 1) = 0.023139
    etalq  ~ fixed(0)   # Wang 2022 Table 4: BSV on Q = 0 (FIX)
    etalvp ~ 0.005417   # Wang 2022 Table 4: BSV on Vp = 7.37% (bootstrap 6.70%); log(0.0737^2 + 1) = 0.005417

    # Residual error (Wang 2022 Table 4)
    propSd <- 0.121;  label("Proportional residual error (fraction)")                            # Wang 2022 Table 4: Proportional Error (%) = 12.1 (bootstrap median 12.0, 95% CI 10.4-13.7)
    addSd  <- 0.0376; label("Additive residual error; scaled from 3.76% entry (mg/L)")           # Wang 2022 Table 4: Additive Error (%) = 3.76 (bootstrap 3.71, 95% CI 2.59-5.54); interpreted as 0.0376 mg/L (~38% of LLOQ 0.100 mg/L) per Figures 4-5
  })

  model({
    # 1. Individual PK parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)
    vp <- exp(lvp + etalvp) * (WT / 61.3)^cov_wt_vp

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system (IV infusion into central)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation and combined residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
