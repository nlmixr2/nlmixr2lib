Petermann_2024_binimetinib <- function() {
  description <- "One-compartment exploratory base population PK model for oral binimetinib in real-world adults with BRAF V600E/K-mutated unresectable or metastatic melanoma on routine therapeutic drug monitoring (PAGE 32, 2024, Abstr 11018): first-order absorption, linear elimination, log-normal IIV on apparent CL/F and V/F, proportional residual error, and no retained covariates."
  reference <- paste(
    "Petermann YJ, Khani A, Puszkiel A, Blanchet B, Csajka C, Guidi M.",
    "Population pharmacokinetic model of encorafenib and binimetinb in real life settings.",
    "PAGE 32 (2024) Abstr 11018 [www.page-meeting.org/?abstract=11018].",
    sep = " "
  )
  vignette <- "Petermann_2024_encorafenib_binimetinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  # Covariates screened in the exploratory analysis (Methods) and not retained
  # (Results: 'None of the tested covariates demonstrated a significant
  # improvement in the binimetinib and encorafenib data description.').
  # Documentation only.
  covariatesDataExcluded <- list(
    HEPIMP = list(
      description = "Hepatic impairment indicator by the National Cancer Institute Organ Dysfunction Working Group classification.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "hepatic function (NCI-ODWG)"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "sex"
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "body weight"
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "body mass index"
    ),
    FFM = list(
      description = "Fat-free mass.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "fat-free mass"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Baseline distribution not reported in the PAGE 32 (2024) abstract.",
      source_name = "age"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "binimetinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "binimetinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_observations = 154L,
    n_studies = 1L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    disease_state = "BRAF V600E- or BRAF V600K-mutated unresectable or metastatic melanoma treated with encorafenib plus binimetinib in routine care.",
    dose_range = "Binimetinib median 45 mg (range 30-45 mg) oral twice daily.",
    regions = "France (Cochin Hospital, Paris).",
    notes = "Exploratory real-world therapeutic drug monitoring cohort fitted in NONMEM 7.5.1 (PAGE 32, 2024, Abstr 11018); sparse sampling, 154 plasma concentrations from 26 patients. Baseline demographic summaries are not reported in the abstract. Distinct from the later two-compartment final model in Petermann_2026_binimetinib."
  )

  ini({
    lka <- log(1.61); label("First-order absorption rate constant (1/h)") # PAGE 32 (2024) Abstr 11018 Results: binimetinib base model ka = 1.61 1/h
    lcl <- log(23.4); label("Apparent clearance CL/F (L/h)") # PAGE 32 (2024) Abstr 11018 Results: binimetinib base model CL = 23.4 L/h
    lvc <- log(127); label("Apparent central volume of distribution V/F (L)") # PAGE 32 (2024) Abstr 11018 Results: binimetinib base model V = 127 L

    etalcl ~ 0.10939 # PAGE 32 (2024) Abstr 11018 Results: binimetinib IIV on CL = 34% CV; log-normal variance log(1 + 0.34^2)
    etalvc ~ 0.30748 # PAGE 32 (2024) Abstr 11018 Results: binimetinib IIV on V = 60% CV; log-normal variance log(1 + 0.60^2)

    propSd <- 0.43; label("Proportional residual error (fraction)") # PAGE 32 (2024) Abstr 11018 Results: binimetinib proportional RUV = 43%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 reports ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
