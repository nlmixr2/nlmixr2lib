Huang_2026_cholecalciferol_pbpk <- function() {
  description <- paste(
    "PBPK (lumped whole-body, nlmixr2/rxode2). Serum 25-hydroxyvitamin D3",
    "in healthy US and European children and adolescents (under 18) given",
    "repeated daily oral vitamin D3, fitted to external-validation arm data",
    "(Huang 2026, 'Model 3'). Model 3 shares the structure of the earlier",
    "healthy-adult models: vitamin D3 is absorbed first-order from a",
    "gastrointestinal depot into the liver and distributes between venous",
    "blood, arterial blood, liver and a single lumped rest-of-body",
    "compartment, and one third of hepatic vitamin D3 clearance forms",
    "25(OH)D3. 25(OH)D3 occupies its own four compartments and leaves the",
    "liver through a sigmoidal (Hill) clearance that rises with the",
    "25(OH)D3 concentration, producing the known less-than-dose-",
    "proportional exposure. A per-child constant input ENDOG, representing",
    "combined cutaneous synthesis and dietary intake, is back-calculated so",
    "the untreated system starts and stays at that child's measured",
    "baseline 25(OH)D3. Compartment volumes scale linearly with body weight",
    "(30 kg reference) and the maximum clearance rate constant",
    "allometrically with an exponent of 0.75. Only the maximum clearance",
    "rate constant CLmax and the rest-of-body partition coefficient Kp25rb",
    "were estimated (with correlated interindividual variability); every",
    "other value was fixed from the authors' healthy-adult / Cape Town",
    "paediatric models. Combined additive and proportional residual error."
  )
  reference <- paste(
    "Huang Z, Muhamad N, You T. Pharmacokinetics Modelling Reveals",
    "Inconsistency Between the US and European Vitamin D Safety Guidelines.",
    "Biomedicines. 2026;14(9):1974. doi:10.3390/biomedicines14091974.",
    sep = " "
  )
  vignette <- "Huang_2026_cholecalciferol_pbpk"

  # Huang 2026 works in hours throughout (ka and CLmax in h^-1, blood flows
  # in L/h). Both analytes are carried as nmol so the 1/3 metabolic
  # stoichiometry and the nmol/L assay scale line up; an oral dose stated in
  # ug must be divided by the cholecalciferol molar mass before use (see the
  # vignette).
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )

  # Vitamin D3 itself was not assayed in the external-validation data (only
  # serum 25(OH)D3 was reported); the vitamin D3 states are mechanistic and
  # carry no measured matrix of their own. The assayed quantity is serum
  # 25(OH)D3, read off the venous 25(OH)D3 compartment.
  compartmentData <- list(
    depot = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    venous = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    liver = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    other = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    arterial = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    venous_25d3 = list(
      analyte = "25-hydroxyvitamin D3",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    liver_25d3 = list(
      analyte = "25-hydroxyvitamin D3",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_25d3 = list(
      analyte = "25-hydroxyvitamin D3",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    arterial_25d3 = list(
      analyte = "25-hydroxyvitamin D3",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Huang 2026 Section 2.4: Model 3 assumes the volume of each",
        "compartment is directly proportional to weight and CLmax scales",
        "allometrically. All four lumped compartment volumes scale as WT/30",
        "and CLmax as (WT/30)^0.75. Unlike Model 2, Model 3 ignores",
        "within-subject weight change (Section 4.6: 'Model 3 ignores weight",
        "changes'), so WT is supplied as a single per-child value. Reference",
        "weight 30 kg is the paediatric lumping weight (Muhamad 2025 Table",
        "S3). External-validation cohort mean weight 46.9 kg (SD 10.9,",
        "Section 3.1)."
      ),
      source_name = "WT"
    ),
    D25OH_BL = list(
      description = "Baseline (pre-supplementation) serum 25-hydroxyvitamin D concentration",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per child. Plays the same dual role as the endogenous",
        "baseline in the authors' healthy-adult model: it is the initial",
        "condition of every 25(OH)D3 compartment (each scaled by that",
        "compartment's volume and partition coefficient), and it fixes the",
        "per-child constant vitamin D3 input ENDOG, back-solved so the",
        "sigmoidal clearance exactly balances production at baseline and the",
        "untreated system holds flat. External-validation cohort mean",
        "baseline 54.7 nmol/L (SD 12.0, Section 3.1). Source symbol D25BASE."
      ),
      source_name = "D25BASE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "21 trial arms from 11 clinical trials (arm-level data)",
    n_studies = 11,
    age_range = "6.7-16.5 years (baseline age; mean 11.5, SD 2.1)",
    weight_range = "mean 46.9 kg (SD 10.9)",
    height_range = "mean 150.1 cm (SD 33.7)",
    bmi_z_range = "mean ZBMI 0.87 (SD 0.44)",
    disease_state = "healthy children and adolescents (no condition affecting vitamin D metabolism)",
    dose_range = "200-4000 IU (5-100 ug) oral vitamin D3 daily; durations 1 month to 1 year",
    regions = "United States and Europe",
    notes = paste(
      "Huang 2026 Section 3.1 and Table S1. External-validation dataset",
      "compiled from published US and European paediatric vitamin D3",
      "supplementation trials (2005-2025) reporting serum 25(OH)D at",
      "baseline and at least one follow-up, with age, weight and sex.",
      "Average baseline serum 25(OH)D 54.7 nmol/L (SD 12.0). Model 3 was",
      "fitted to these arm-level time courses; it was NOT fitted to the",
      "Cape Town children of Model 2 (Muhamad 2025). The fitted CLmax is",
      "higher and Kp25rb lower than Model 2, resembling the healthy adults",
      "(Section 4.6)."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # ESTIMATED (Huang 2026 Table S4, "Model 3" column). Both are
    # reported on the natural-log scale, the scale used here verbatim.
    # ---------------------------------------------------------------
    lclmax <- -3.32
    label("Maximum 25(OH)D3 clearance rate constant at 30 kg (h^-1)")  # Huang 2026 Table S4 Model 3: est. in natural log -3.32, SE 0.138, %RSE 4.17; linear 0.0362 (95% CI 0.0276, 0.0474) h^-1
    lpc_other_25d3 <- -1.22
    label("25(OH)D3 rest-of-body:venous-blood partition coefficient Kp25rb (unitless)")  # Huang 2026 Table S4 Model 3: est. in natural log -1.22, SE 0.336, %RSE 27.6; linear 0.296 (95% CI 0.153, 0.571)

    # ---------------------------------------------------------------
    # FIXED - vitamin D3 disposition. Huang 2026 Section 2.4: "Model 3
    # shares the same physiological parameters as Model 2." Model 2 is
    # Muhamad 2025, whose supplement Table S4 tabulates these values
    # (all also carried in the packaged Muhamad_2025_cholecalciferol_pbpk
    # sibling model). Only the daily-dose hepatic clearance MCLH applies,
    # because the external-validation data are all repeated daily dosing.
    # ---------------------------------------------------------------
    lka <- fixed(log(0.19))
    label("Vitamin D3 first-order absorption rate constant (h^-1)")  # Muhamad 2025 Table S4 (Huang 2026 Model 2 physiology): Ka = 0.19 h^-1
    lcl_hepatic_repeated_dose <- fixed(log(0.222))
    label("Vitamin D3 hepatic clearance after repeated daily dosing MCLH (L/h)")  # Muhamad 2025 Table S4: MCLH = 0.222 (see vignette Errata on the unit label)
    lpc_liver <- fixed(log(1))
    label("Vitamin D3 liver:venous-blood partition coefficient Kpl (unitless)")  # Muhamad 2025 Table S4: Kpl = 1
    lpc_other <- fixed(log(0.09))
    label("Vitamin D3 rest-of-body:venous-blood partition coefficient Kprb (unitless)")  # Muhamad 2025 Table S4: Kprb = 0.09

    # ---------------------------------------------------------------
    # FIXED - 25(OH)D3 disposition and the sigmoidal clearance shape.
    # Same physiological parameters as Model 2 (Muhamad 2025 Table S4).
    # ---------------------------------------------------------------
    lpc_liver_25d3 <- fixed(log(1))
    label("25(OH)D3 liver:venous-blood partition coefficient Kp25l (unitless)")  # Muhamad 2025 Table S4: Kp25l = 1
    lec50_cl <- fixed(log(86.3))
    label("25(OH)D3 concentration at half-maximum clearance rate C50 (nmol/L)")  # Muhamad 2025 Table S4: C50 = 86.3 nmol/L
    lhill <- fixed(log(5.64))
    label("Hill exponent of the sigmoidal 25(OH)D3 clearance (unitless)")  # Muhamad 2025 Table S4: gamma = 5.64
    fm_25d3 <- fixed(1 / 3)
    label("Fraction of hepatic vitamin D3 elimination forming 25(OH)D3 (unitless)")  # Muhamad 2025 / Huang 2021 Section 2.1: Fm = 0.33; the supplement equations use exactly 1/3 (formation x 1/3, ENDOG x 3), so 1/3 keeps the baseline balance exact

    # ---------------------------------------------------------------
    # FIXED - allometry. Huang 2026 Section 2.4: "Model 3 assumes the
    # volume of each compartment is directly proportional to weight" and
    # CLmax x (WT/30)^0.75; the exponent carries no standard error.
    # ---------------------------------------------------------------
    cov_wt_clmax <- fixed(0.75)
    label("Allometric exponent of body weight on CLmax (unitless)")  # Huang 2026 Section 2.4: CLmax x (WT/30)^0.75

    # ---------------------------------------------------------------
    # IIV. Huang 2026 Table S4 reports a variance-covariance matrix for
    # Model 3's random effects on Kp25rb and CLmax:
    #   var(etaKp25rb) = 0.320, cov = -0.178, var(etaCLmax) = 0.367.
    # Check against the reported IIV CV%: sqrt(exp(0.320)-1) = 61.4% vs
    # 61.5 for Kp25rb; sqrt(exp(0.367)-1) = 66.6% vs 66.6 for CLmax.
    # ---------------------------------------------------------------
    etalpc_other_25d3 + etalclmax ~ c(
      0.320,
      -0.178, 0.367
    )

    # ---------------------------------------------------------------
    # Residual error. Huang 2026 Section 2.4: "All models assumed
    # combined additive and proportional residual errors."
    # ---------------------------------------------------------------
    propSd <- 0.0186
    label("Proportional residual error (fraction)")  # Huang 2026 Table S4 Model 3: proportional error 0.0186
    addSd <- 0.00394
    label("Additive residual error (nmol/L)")  # Huang 2026 Table S4 Model 3: additive error 0.00394 nmol/L
  })

  model({
    # =================================================================
    # 1. PAEDIATRIC PHYSIOLOGY at the 30 kg reference child (Muhamad 2025
    #    Table S3, "Physiological parameters of the PBPK model for
    #    paediatrics after compartments are lumped together", and Table S2
    #    for the arterial volume). Shared with Model 2 (Huang 2026 Section
    #    2.4). Blood flows are not weight-scaled; only volumes and CLmax
    #    are (Huang 2026 Section 2.4). Vrb = 30 - Vl - Vven - Vart = 26.83;
    #    Qrb = Qco - Ql = 211.03.
    # =================================================================
    q_co <- 273.00 # L/h  cardiac output
    q_liver <- 61.97 # L/h  liver blood flow (22.7% of cardiac output)
    q_other <- 211.03 # L/h  rest-of-body blood flow = Qco - Ql
    v_venous_ref <- 1.80 # L
    v_liver_ref <- 0.77 # L
    v_arterial_ref <- 0.60 # L
    v_other_ref <- 26.83 # L  = 30 - 1.80 - 0.77 - 0.60

    # =================================================================
    # 2. INDIVIDUAL PARAMETERS
    # =================================================================
    ka <- exp(lka)
    cl_hepatic_repeated_dose <- exp(lcl_hepatic_repeated_dose)
    pc_liver <- exp(lpc_liver)
    pc_other <- exp(lpc_other)
    pc_liver_25d3 <- exp(lpc_liver_25d3)
    pc_other_25d3 <- exp(lpc_other_25d3 + etalpc_other_25d3)
    ec50_cl <- exp(lec50_cl)
    hill <- exp(lhill)

    # Huang 2026 Section 2.4: every lumped volume is directly proportional
    # to weight, referenced to the 30 kg lumping weight.
    v_venous <- v_venous_ref * WT / 30
    v_liver <- v_liver_ref * WT / 30
    v_arterial <- v_arterial_ref * WT / 30
    v_other <- v_other_ref * WT / 30

    # Huang 2026 Section 2.4: CLmax = exp(TCLmax + etaCLmax) * (WT/30)^0.75.
    clmax <- exp(lclmax + etalclmax) * (WT / 30)^cov_wt_clmax

    # =================================================================
    # 3. ENDOGENOUS VITAMIN D3 INPUT. ENDOG is the combined rate of
    #    cutaneous synthesis and dietary intake, back-solved per child so
    #    that the sigmoidal 25(OH)D3 clearance exactly balances 25(OH)D3
    #    formation at the measured baseline. The factor 1/Fm = 3 restores
    #    the vitamin D3 production that forms that much 25(OH)D3.
    # =================================================================
    endog <- clmax * D25OH_BL^hill / (ec50_cl^hill + D25OH_BL^hill) *
      D25OH_BL / fm_25d3

    # =================================================================
    # 4. VITAMIN D3 (lumped-structure ODEs, Huang 2021 / Model 0-1;
    #    external-validation data are all repeated daily dosing, so the
    #    hepatic clearance is MCLH throughout).
    # =================================================================
    cliver <- liver / (v_liver * pc_liver)
    cother <- other / (v_other * pc_other)
    cvenous <- venous / v_venous
    carterial <- arterial / v_arterial

    d/dt(depot) <- -ka * depot
    d/dt(venous) <- q_liver * cliver + q_other * cother - q_co * cvenous
    d/dt(liver) <- q_liver * carterial - q_liver * cliver - cl_hepatic_repeated_dose * cliver +
      endog + ka * depot
    d/dt(other) <- q_other * carterial - q_other * cother
    d/dt(arterial) <- q_co * cvenous - q_liver * carterial - q_other * carterial

    # =================================================================
    # 5. 25(OH)D3 (lumped-structure ODEs). Vitamin D3 metabolised in the
    #    liver enters as fm_25d3 of hepatic vitamin D3 elimination;
    #    25(OH)D3 leaves only through the sigmoidal hepatic clearance,
    #    which rises with 25(OH)D3 and so makes exposure less than
    #    proportional to dose.
    # =================================================================
    c25_liver <- liver_25d3 / (v_liver * pc_liver_25d3)
    c25_other <- other_25d3 / (v_other * pc_other_25d3)
    c25_venous <- venous_25d3 / v_venous
    c25_arterial <- arterial_25d3 / v_arterial

    cl_25d3 <- clmax * c25_liver^hill / (ec50_cl^hill + c25_liver^hill)

    d/dt(venous_25d3) <- q_liver * c25_liver + q_other * c25_other -
      q_co * c25_venous
    d/dt(liver_25d3) <- q_liver * c25_arterial - q_liver * c25_liver +
      fm_25d3 * cl_hepatic_repeated_dose * cliver - cl_25d3 * c25_liver
    d/dt(other_25d3) <- q_other * c25_arterial - q_other * c25_other
    d/dt(arterial_25d3) <- q_co * c25_venous - q_liver * c25_arterial -
      q_other * c25_arterial

    # =================================================================
    # 6. INITIAL CONDITIONS: the pre-dose steady state sustained by ENDOG.
    #    Every 25(OH)D3 compartment starts at the child's measured
    #    baseline concentration times its own volume and partition
    #    coefficient; the vitamin D3 states start at the steady state
    #    that ENDOG sustains under MCLH.
    # =================================================================
    depot(0) <- 0
    venous(0) <- endog / cl_hepatic_repeated_dose * v_venous
    liver(0) <- endog / cl_hepatic_repeated_dose * v_liver * pc_liver
    other(0) <- endog / cl_hepatic_repeated_dose * v_other * pc_other
    arterial(0) <- endog / cl_hepatic_repeated_dose * v_arterial
    venous_25d3(0) <- D25OH_BL * v_venous
    liver_25d3(0) <- D25OH_BL * v_liver * pc_liver_25d3
    other_25d3(0) <- D25OH_BL * v_other * pc_other_25d3
    arterial_25d3(0) <- D25OH_BL * v_arterial

    # =================================================================
    # 7. OBSERVATION - serum 25(OH)D3, the only quantity the trials
    #    measured (Section 2.2).
    # =================================================================
    Cc <- c25_venous
    Cc ~ add(addSd) + prop(propSd)
  })
}
