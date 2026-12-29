Petermann_2024_encorafenib <- function() {
  description <- "One-compartment exploratory base population PK model for oral encorafenib in real-world adults with BRAF V600E/K-mutated unresectable or metastatic melanoma on routine therapeutic drug monitoring (PAGE 32, 2024, Abstr 11018): first-order absorption with ka held constant at 2.15 1/h, linear elimination, log-normal IIV on relative oral bioavailability F (typical value 1), combined proportional and additive residual error, and no retained covariates."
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
    depot = list(analyte = "encorafenib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "encorafenib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_observations = 175L,
    n_studies = 1L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    disease_state = "BRAF V600E- or BRAF V600K-mutated unresectable or metastatic melanoma treated with encorafenib plus binimetinib in routine care.",
    dose_range = "Encorafenib median 450 mg (range 300-450 mg) oral once daily.",
    regions = "France (Cochin Hospital, Paris).",
    notes = "Exploratory real-world therapeutic drug monitoring cohort fitted in NONMEM 7.5.1 (PAGE 32, 2024, Abstr 11018); sparse sampling without absorption-phase samples, 175 plasma concentrations from 27 patients. Baseline demographic summaries are not reported in the abstract. Distinct from the later two-compartment final model in Petermann_2026_encorafenib."
  )

  ini({
    lka <- fixed(log(2.15)); label("First-order absorption rate constant (1/h)") # PAGE 32 (2024) Abstr 11018 Methods: encorafenib ka fixed to 2.15 1/h due to lack of absorption-phase samples
    lcl <- log(27); label("Apparent clearance CL/F (L/h)") # PAGE 32 (2024) Abstr 11018 Results: encorafenib base model CL = 27 L/h
    lvc <- log(112); label("Apparent central volume of distribution V/F (L)") # PAGE 32 (2024) Abstr 11018 Results: encorafenib base model V = 112 L
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability F (fraction)") # PAGE 32 (2024) Abstr 11018 Results: encorafenib bioavailability F anchored at 1 to carry IIV on F

    etalfdepot ~ 0.08618 # PAGE 32 (2024) Abstr 11018 Results: encorafenib IIV on F = 30% CV; log-normal variance log(1 + 0.30^2)

    propSd <- 0.502; label("Proportional residual error (fraction)") # PAGE 32 (2024) Abstr 11018 Results: encorafenib proportional RUV = 50.2% CV
    addSd <- 10.7; label("Additive residual error (ng/mL)") # PAGE 32 (2024) Abstr 11018 Results: encorafenib additive RUV = 10.7 ng/mL
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot + etalfdepot)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # Dose in mg and volume in L give mg/L; x 1000 reports ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
