BarrancoGarduno_2020_pirfenidone <- function() {
  description <- paste(
    "Two-compartment oral population PK model with absorption lag time and",
    "linear elimination for immediate-release (IR, Esbriet) and",
    "extended-release (XR, Kitocell) pirfenidone in adult Mexican patients",
    "with idiopathic pulmonary fibrosis (IPF) or chronic hypersensitivity",
    "pneumonitis (cHP) under fed steady-state conditions (Barranco-Garduno",
    "2020). Fitted in Phoenix NLME 7.0 with FOCE-ELS. Extended-release",
    "formulation reduces absorption rate constant ka and increases central",
    "volume Vc; body weight scales Vc as a power function centered at 72 kg.",
    "Table 3 reports THETA(7) 'F1 = 0.10' without defining its scale; it is",
    "encoded on the logit scale (F = expit(0.10) = 0.525) to reconcile the",
    "printed estimate with the paper's NCA and VPC summaries (see vignette",
    "Assumptions and deviations). Inter-individual variability and additive",
    "residual-error magnitudes are not reported in the source and are held",
    "at zero."
  )
  reference <- paste(
    "Barranco-Garduno LM, Buendia-Roldan I, Rodriguez JJ, Gonzalez-Ramirez R,",
    "Cervantes-Nevarez AN, Neri-Salvador JC, Carrasco-Portugal MDC,",
    "Castaneda-Hernandez G, Martinez-Espinosa K, Selman M,",
    "Flores-Murrieta FJ. Pharmacokinetic evaluation of two pirfenidone",
    "formulations in patients with idiopathic pulmonary fibrosis and chronic",
    "hypersensitivity pneumonitis. Heliyon. 2020;6(10):e05279.",
    "doi:10.1016/j.heliyon.2020.e05279"
  )
  vignette <- "BarrancoGarduno_2020_pirfenidone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "pirfenidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pirfenidone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "pirfenidone",
      units = "mg",
      specimen = "plasma",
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
        "Baseline body weight; scales central volume Vc via (WT / 72)^cov_wt_vc",
        "(Table 3 footnote). Reference weight 72 kg approximates the overall",
        "cohort median (72.5 kg, range 40-90 kg in n = 28 XR cohort; 69 kg,",
        "range 40-85 kg in n = 17 IR crossover subset; Table 1)."
      ),
      source_name = "WT"
    ),
    FORM_PIRFENIDONE_XR = list(
      description = paste(
        "Pirfenidone formulation indicator (1 = extended-release XR, Kitocell;",
        "0 = immediate-release IR, Esbriet)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release IR, Esbriet; source FFcov = 1)",
      notes = paste(
        "Derived from source column FFcov (Table 3 footnote: FFcov = 1 for",
        "Immediate release formulation, FFcov = 2 for Extended release",
        "formulation) via FORM_PIRFENIDONE_XR = as.integer(FFcov == 2). Enters",
        "exponentially on ka and Vc per Table 3 footnote:",
        "Ka = THETA(1) * EXP(THETA(8) * (FFcov=2)) and",
        "V = THETA(2) * (WT/72)^THETA(10) * EXP(THETA(9) * (FFcov=2))."
      ),
      source_name = "FFcov"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened graphically and via stepwise covariate modeling (Methods,",
        "Data analysis) but not retained in the final model. Table 1 reports",
        "Gender (1:Male/2:Female): 17/11 overall (n = 28 XR) and 15/2 in the",
        "IR crossover subset (n = 17)."
      ),
      source_name = "Gender"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in covariate modeling (Methods, Data analysis; Results)",
        "and not retained. Table 1: median 67 (range 30-86) years overall",
        "(n = 28 XR); median 72 (range 59-86) years in IR subset (n = 17).",
        "Results text quotes an overall median of 70 years."
      ),
      source_name = "Age"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Screened in covariate modeling (Methods, Data analysis) and not",
        "retained. Table 1: median 26.5 (range 16.0-38.3) kg/m^2 overall",
        "(n = 28 XR); median 26.2 (range 16.0-34.5) kg/m^2 in IR subset."
      ),
      source_name = "BMI"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Screened in covariate modeling (Methods, Data analysis) and not",
        "retained. Table 1 (Cr): median 0.74 (range 0.42-2.96) mg/dL overall",
        "(n = 28 XR); median 0.81 (range 0.59-2.96) mg/dL in IR subset."
      ),
      source_name = "Cr"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = paste(
        "Screened in covariate modeling (Methods, Data analysis) and not",
        "retained. Table 1 reports ALB in g/dL: median 4.1 (range 3.5-4.5)",
        "g/dL (41, range 35-45 g/L) in both cohorts."
      ),
      source_name = "ALB"
    ),
    DIS_CHP = list(
      description = paste(
        "Chronic hypersensitivity pneumonitis indicator (1 = cHP, 0 = IPF)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (idiopathic pulmonary fibrosis, IPF)",
      notes = paste(
        "Disease state (IPF n = 17 vs cHP n = 11) was screened in covariate",
        "modeling (Methods, Study design and Data analysis) to rule out",
        "disease-related PK differences and was not retained in the final model."
      ),
      source_name = "disease"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    n_concentrations = 212L,
    age_range = "30-86 years",
    age_median = "67 years (all 28 patients, Table 1 XR; 72 years in n = 17 IR subset; Results text states 70 years)",
    weight_range = "40-90 kg",
    weight_median = "72.5 kg (all 28 patients, Table 1 XR; 69 kg in n = 17 IR subset)",
    sex_female_pct = 39.3,
    disease_state = paste(
      "Idiopathic pulmonary fibrosis (IPF, n = 17) and chronic",
      "hypersensitivity pneumonitis with progressive fibrosis (cHP, n = 11;",
      "NCT02496182)"
    ),
    dose_range = paste(
      "Extended-release XR (Kitocell) 900 mg every 12 h (n = 28: 17 IPF + 11",
      "cHP) and immediate-release IR (Esbriet) 801 mg every 8 h (n = 17 IPF",
      "crossover after 2 weeks on XR), administered under fed conditions at",
      "steady state"
    ),
    regions = "Mexico (Instituto Nacional de Enfermedades Respiratorias Ismael Cosio Villegas, Mexico City)",
    notes = paste(
      "Baseline demographics from Barranco-Garduno 2020 Table 1. Seventeen IPF",
      "patients contributed sparse samples (three samples over 12 h) on XR and",
      "after switching to IR; 11 cHP patients on XR contributed extensive PK",
      "sampling. A total of 212 plasma pirfenidone samples were quantified by",
      "HPLC-UV (linear range 0.2-30 ug/mL = mg/L). All dosing occurred under",
      "fed conditions to improve gastrointestinal tolerability."
    )
  )

  ini({
    # Structural PK parameters -- Barranco-Garduno 2020 Table 3 (Phoenix NLME
    # FOCE-ELS final estimates; reference subject: WT = 72 kg, IR formulation).
    lka <- log(4.00); label("Absorption rate constant, IR reference (1/h)") # Table 3 THETA(1): Ka = 4.00 1/h (SE 2.43, CV 60.85%, bootstrap median 3.38)
    lvc <- log(13.70); label("Central volume of distribution at 72 kg, IR reference (L)") # Table 3 THETA(2): V = 13.70 L (SE 4.26, CV 31.09%, bootstrap median 13.37)
    lcl <- log(6.14); label("Elimination clearance (L/h)") # Table 3 THETA(3): Cl = 6.14 L/h (SE 0.59, CV 9.53%, bootstrap median 6.10)
    ltlag <- log(0.25); label("Absorption lag time (h)") # Table 3 THETA(4): Tlag = 0.25 h (SE 0.08, CV 31.23%, bootstrap median 0.26)
    lvp <- log(14.21); label("Peripheral volume of distribution (L)") # Table 3 THETA(5): V2 = 14.21 L (SE 3.63, CV 25.51%, bootstrap median 13.77)
    lq <- log(13.72); label("Intercompartmental clearance (L/h)") # Table 3 THETA(6): Q = 13.72 L/h (SE 5.27, CV 38.43%, bootstrap median 12.31)

    # Bioavailability F1. Table 3 prints THETA(7) 'F1 = 0.10 (SE 0.29, CV%
    # 27.53, bootstrap median 0.02 [0.00, 0.81])' without defining its scale.
    # Interpreting 0.10 as logit(F) gives F = expit(0.10) = 0.525, which
    # reconciles the anomalous SE/Mean ratio and reproduces the paper's NCA
    # Cmax/Cav and Fig. 5 VPC medians for both formulations (literal F = 0.10
    # under-predicts by 5-8x). See vignette Assumptions and deviations.
    logitfdepot <- 0.10; label("Logit of oral bioavailability F1 (unitless)") # Table 3 THETA(7): F1 = 0.10 (SE 0.29); logit-scale reading F = expit(0.10) = 0.525

    # Covariate effects -- Barranco-Garduno 2020 Table 3 and footnote equations.
    cov_form_pirfenidone_xr_ka <- -1.14; label("Log-scale effect of XR formulation on ka (unitless)") # Table 3 THETA(8): Ka-FFcov2 = -1.14 (SE 0.62, bootstrap median -1.12)
    cov_form_pirfenidone_xr_vc <- 2.14; label("Log-scale effect of XR formulation on Vc (unitless)") # Table 3 THETA(9): Vd-FFcov2 = 2.14 (SE 0.42, bootstrap median 2.09)
    cov_wt_vc <- 2.24; label("Power exponent of body weight on Vc relative to 72 kg (unitless)") # Table 3 THETA(10): Vd-WT = 2.24 (SE 1.25, bootstrap median 2.21)

    # Inter-individual variability. Methods state exponential IPV and Results
    # note modest IIV on CL and V and higher IIV on ka, but no omega/CV
    # estimates are reported anywhere in the paper. Held at zero rather than
    # invented; see vignette Assumptions and deviations.
    etalka ~ fixed(0) # Results text: higher IIV on ka; numeric variance not reported in source
    etalvc ~ fixed(0) # Results text: modest IIV on V; numeric variance not reported in source
    etalcl ~ fixed(0) # Results text: modest IIV on CL; numeric variance not reported in source

    # Residual error. Methods state an additive error model was applied in the
    # final model, but no sigma/SD value is reported anywhere in the paper.
    addSd <- fixed(0); label("Additive residual SD; 0 -- not reported in the source (mg/L)") # Methods Data analysis: additive residual error applied; magnitude not reported
  })

  model({
    # 1. Individual PK parameters (Table 3 footnote equations):
    #    Ka = THETA(1) * EXP(THETA(8) * (FFcov=2))
    #    V  = THETA(2) * (WT/72)^THETA(10) * EXP(THETA(9) * (FFcov=2))
    ka <- exp(lka + cov_form_pirfenidone_xr_ka * FORM_PIRFENIDONE_XR + etalka)
    vc <- exp(lvc + cov_form_pirfenidone_xr_vc * FORM_PIRFENIDONE_XR + etalvc) * (WT / 72)^cov_wt_vc
    cl <- exp(lcl + etalcl)
    tlag <- exp(ltlag)
    vp <- exp(lvp)
    q <- exp(lq)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system with first-order absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Bioavailability (logit-scale THETA(7) = 0.10 -> F = 0.525) and lag time
    f(depot) <- expit(logitfdepot)
    alag(depot) <- tlag

    # 5. Observation and error model (dose in mg, volumes in L -> mg/L)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
