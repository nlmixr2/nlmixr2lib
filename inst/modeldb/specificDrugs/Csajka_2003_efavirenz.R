Csajka_2003_efavirenz <- function() {
  description <- paste(
    "One-compartment first-order-absorption population PK model for oral",
    "efavirenz (600 mg once daily at steady state) in HIV-positive adults,",
    "assigning all interindividual variability to relative oral",
    "bioavailability (F = 1, CV = 54.6%) with an exponential residual error",
    "model (CV = 26.0%) and no covariates retained in the final model",
    "(Csajka 2003)."
  )
  reference <- paste(
    "Csajka C, Marzolini C, Fattinger K, Decosterd LA, Fellay J, Telenti A,",
    "Biollaz J, Buclin T. Population pharmacokinetics and effects of",
    "efavirenz in patients with human immunodeficiency virus infection.",
    "Clin Pharmacol Ther. 2003;73(1):20-30. doi:10.1067/mcp.2003.22"
  )
  vignette <- "Csajka_2003_efavirenz"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "efavirenz",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "efavirenz",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # No covariates were retained in the final population PK model (Csajka 2003
  # Results, page 25: "The model with no covariates was therefore chosen as
  # the final population model.").
  covariateData <- list()

  # Covariates screened in Csajka 2003 Table II and Results (pages 25-26) but
  # excluded from the final model due to lack of statistical or clinical
  # significance (or exploratory 33-patient genotyping subgroup only).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened linearly on CL (deltaOF = -2.9; 4% change on weight doubling) and Vd (deltaOF = -0.0) in Table II; not retained in the final model. Median 66 kg (range 41-114 kg, Table I).",
      source_name = "BW"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened linearly on CL (deltaOF = -1.1) and Vd (deltaOF = -0.2) in Table II; not retained in the final model. Median 172 cm (range 144-198 cm, Table I).",
      source_name = "HT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (deltaOF = -0.0) and Vd (deltaOF = -0.0) in Table II; not retained in the final model. Median 38 years (range 18-75 years, Table I).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened (coded male = 1 in source) on CL (deltaOF = -0.0) and Vd (deltaOF = -2.0) in Table II; not retained in the final model. 65/235 (28%) women (Table I).",
      source_name = "sex"
    ),
    RACE_BLACK = list(
      description = "Black / African ethnicity indicator (1 = Black, 0 = non-Black)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = "Screened on CL (deltaOF = -9.2) and relative F (F = 1.24 vs 1.00, deltaOF = -11.5; F = 1.31 combined with CYP3A4 inhibitors, deltaOF = -20.4) in Table II; excluded from the final model due to small IIV reduction (2%), limited clinical magnitude, and wide 95% CI (Results, page 25). 30/235 (13%) Black patients (Table I).",
      source_name = "Black (q = 0) versus nonblack (q = 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 235L,
    n_studies = 1L,
    n_observations = 719L,
    age_range = "18-75 years",
    age_median = "38 years",
    weight_range = "41-114 kg",
    weight_median = "66 kg",
    height_range = "144-198 cm",
    height_median = "172 cm",
    sex_female_pct = 27.7,
    race_ethnicity = c(White = 82.1, Black = 12.8, Hispanic = 3.4, Asian = 1.7),
    disease_state = "HIV-positive adults on combination antiretroviral therapy; CD4 count 6-1428 cells/mm^3 (median 354, n = 195), HIV viral load 20-400000 copies/mm^3 (median 30, n = 195) (Csajka 2003 Table I).",
    dose_range = "600 mg oral efavirenz once daily (233 patients) or 800 mg once daily (2 patients), steady state (>= 1 month unchanged dosage).",
    regions = "Switzerland (University Hospital, Lausanne; University Hospital, Zurich).",
    notes = "Observational outpatient cohort followed over 28 months. Sparse steady-state sampling (median 2 samples/patient, range 1-12, mostly 8-20 h postdose) plus intensive 10-sample profiles (0.3-20 h) in 7 patients. Plasma efavirenz assayed by reversed-phase HPLC (LOD 250 ug/L; measured 295-11705 ug/L after excluding 13 undetectable occasions and 1 outlier with ~15000 ug/L troughs). NONMEM V / NM-TRAN II, FO method (ADVAN2 TRANS2). Demographics from Table I; covariate screen from Table II; final parameter estimates from Table III. Note: Figure 1 caption misprints 253 patients for 235 patients."
  )

  ini({
    # Structural PK parameters from Csajka 2003 Table III (page 26) and
    # Results text (page 25).
    lcl <- log(9.4)
    label("Apparent oral clearance (L/h)")                             # Csajka 2003 Table III: CL = 9.4 L/h (SE 3.9%, 95% CI 8.7-10.3 L/h)
    lvc <- log(252)
    label("Apparent volume of distribution (L)")                       # Csajka 2003 Table III: Vd = 252 L (SE 14%, 95% CI 200-326 L)
    lka <- log(0.30)
    label("First-order absorption rate constant (1/h)")                # Csajka 2003 Table III: ka = 0.30 1/h (SE 31%)

    # Relative oral bioavailability anchored at 1 in the absence of IV data
    # (Csajka 2003 Table III footnote: 'Set to 1 because intravenous drug
    # administration not available').
    lfdepot <- fixed(log(1.0))
    label("Relative oral bioavailability; no IV reference data (fraction)") # Csajka 2003 Table III: F = 1.0 (anchored to 1, no IV data)

    # Interindividual variability: Csajka 2003 assigns all IIV to relative
    # bioavailability F under an exponential (log-normal) error model
    # (Methods, page 23; Results, page 24; Table III: CV = 54.6%, SE 39.2%).
    # Log-normal variance omega^2 = log(1 + CV^2) = log(1 + 0.546^2) = 0.26091.
    etalfdepot ~ log(1 + 0.546^2)  # Csajka 2003 Table III: IIV on F = 54.6% CV (SE 39.2%)

    # Residual intraindividual variability: exponential error model
    # (Methods, pages 23-24; Appendix Eq 6; Table III: sigma = 26.0% CV,
    # SE 47.3%). Log-scale SD = sqrt(log(1 + 0.260^2)) = 0.25575.
    expSd <- sqrt(log(1 + 0.260^2))
    label("Exponential residual error SD on natural-log scale (unitless)") # Csajka 2003 Table III: sigma = 26.0% CV (SE 47.3%)
  })

  model({
    # Individual PK parameters (all IIV assigned to relative bioavailability F)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ka <- exp(lka)
    fdepot <- exp(lfdepot + etalfdepot)

    # Elimination rate micro-constant (lambda_z = CL / Vd in Csajka 2003 Eq 3)
    kel <- cl / vc

    # ODE system: one-compartment open model with first-order oral absorption
    # (NONMEM ADVAN2 TRANS2; Csajka 2003 Methods, page 23)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Relative oral bioavailability applied to the depot compartment
    f(depot) <- fdepot

    # Observation: dose in mg and volume in L give Cc in mg/L
    # (1 mg/L = 1000 ug/L; paper displays concentrations in ug/L)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
