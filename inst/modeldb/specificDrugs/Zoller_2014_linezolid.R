Zoller_2014_linezolid <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous linezolid in",
    "critically ill adult ICU patients with suspected severe infection",
    "(Zoller 2014). Linear elimination from the central compartment; no",
    "covariates. The paper reports only the four structural estimates",
    "(log-normally distributed parameters, NONMEM 7.2 FOCE-I); the",
    "between-subject variances and the residual-error model are not",
    "reported, so the packaged model is typical-value only (no IIV, no",
    "residual error)."
  )
  reference <- paste(
    "Zoller M, Maier B, Hornuss C, Neugebauer C, Dobbeler G, Nagel D,",
    "Holdt LM, Bruegel M, Weig T, Grabein B, Frey L, Teupser D, Vogeser M,",
    "Zander J. Variability of linezolid concentrations after standard dosing",
    "in critically ill patients: a prospective observational study.",
    "Crit Care. 2014;18(4):R148. doi:10.1186/cc13984"
  )
  vignette <- "Zoller_2014_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "linezolid", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "28-84 years",
    age_median = "57 years",
    bmi_range = "16-35 kg/m^2",
    bmi_median = "25.5 kg/m^2",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Critically ill medical-surgical ICU adults with confirmed or suspected",
      "severe infection (septic pneumonia, septic peritonitis, ARDS, pleural",
      "empyema, endocarditis); APACHE II 9-37 (median 27.5). Ten lung- and",
      "five liver-transplant recipients; five on continuous renal replacement",
      "therapy (CVVHD/CVVHDF) and seven on extracorporeal lung assist."
    ),
    dose_range = "600 mg IV every 12 h as a 15-60 min short infusion, sampled over 4 days (26-43 samples per patient).",
    regions = "Germany (University Hospital of Munich, two ICUs, March-November 2013).",
    renal_function = "Measured 24-h urinary creatinine clearance 21-163 mL/min (median 83) in the 25 patients not on CRRT.",
    study_id = "NCT01793012",
    notes = paste(
      "Demographics from Results text and Table 1. Body weight is not",
      "reported (BMI only)."
    )
  )

  ini({
    # Results, paragraph after Table 1: 'The parameter estimates (standard
    # error) of the population model were: volume of distribution of the
    # first compartment = 19.3 (3.9) L, volume of distribution of the second
    # compartment = 26.4 (3.8) L, elimination clearance = 8.3 (0.9) L/h and
    # inter-compartmental clearance = 56.0 (19.3) L/h.'
    lcl <- log(8.3); label("Elimination clearance (L/h)") # Results text: elimination clearance = 8.3 (SE 0.9) L/h
    lvc <- log(19.3); label("Central volume of distribution (L)") # Results text: volume of the first compartment = 19.3 (SE 3.9) L
    lq <- log(56.0); label("Intercompartmental clearance (L/h)") # Results text: inter-compartmental clearance = 56.0 (SE 19.3) L/h
    lvp <- log(26.4); label("Peripheral volume of distribution (L)") # Results text: volume of the second compartment = 26.4 (SE 3.8) L
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
  })
}
