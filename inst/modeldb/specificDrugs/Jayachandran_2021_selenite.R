Jayachandran_2021_selenite <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model with first-order",
    "absorption for oral sodium selenite in 15 adults with metastatic cancer",
    "receiving palliative radiation therapy (Jayachandran 2021). The observed",
    "quantity is total plasma selenium: the central compartment starts at an",
    "estimated endogenous baseline amount (BASE, with IIV) that is eliminated",
    "with the same apparent clearance as the absorbed selenite and is not",
    "replenished. Relative bioavailability falls with dose through the",
    "empirical logarithmic function F = -0.229 x ln(DOSE [ug]) + 3.02",
    "(F ~ 1 at 5.5 mg, the reference dose); it is only supported over the",
    "studied 5.5-49.5 mg range. Additive residual error."
  )
  reference <- paste(
    "Jayachandran P, Knox SJ, Garcia-Cremades M, Savic RM. Clinical",
    "Pharmacokinetics of Oral Sodium Selenite and Dosing Implications in the",
    "Treatment of Patients with Metastatic Cancer. Drugs R D.",
    "2021;21(2):169-178. doi:10.1007/s40268-021-00340-9.",
    "Parameter estimates and the bioavailability-dose function are from",
    "Table 1; the structural model (baseline amount as the central initial",
    "condition) from Methods 2.2 (model development) and 2.4 (optimal",
    "sampling design, PopED set-up) and Figure 2."
  )
  vignette <- "Jayachandran_2021_selenite"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    DOSE_SELENITE_UG = list(
      description = "Amount of oral sodium selenite in the current administration",
      units = "ug",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the relative bioavailability as F = 3.02 - 0.229 x",
        "ln(DOSE_SELENITE_UG) (Table 1 footnote). The paper's DOSE is in ug:",
        "the printed per-dose F values 1.0, 0.9, 0.8, 0.6 and 0.5 for 5.5,",
        "11, 16.5, 33 and 49.5 mg (Results) are reproduced only with the",
        "dose in ug. Must equal the amt of the dosing record. Studied",
        "levels 5500, 11000, 16500, 33000 and 49500 ug."
      ),
      source_name = "DOSE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "sodium selenite",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "total selenium (endogenous baseline plus selenite-derived)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "37-92 years",
    weight_range = "cohort medians 68-93 kg (ESM Table 1)",
    sex_female_pct = 13.3,
    disease_state = paste(
      "Metastatic cancer (including castrate-resistant prostate cancer)",
      "receiving palliative radiation therapy"
    ),
    dose_range = paste(
      "5.5, 11, 16.5, 33 or 49.5 mg sodium selenite orally once daily, about",
      "2 h before each radiotherapy session, for up to ten doses; fasted"
    ),
    baseline_selenium = "93-196 ng/mL (Results)",
    regions = "USA (Stanford; NCT02184533)",
    notes = paste(
      "Phase I, nonrandomized, open-label dose-escalation trial (Methods",
      "2.1). 13 men and 2 women; cohorts of 3, 3, 3, 5 and 1 subjects at",
      "5.5, 11, 16.5, 33 and 49.5 mg (ESM Table 1). Only the intensive",
      "day-1 samples (pre-dose, 0.25, 1, 2, 4 and 24 h) were modelled."
    )
  )

  ini({
    lka <- log(0.642)
    label("Absorption rate constant ka (1/h)") # Table 1 'ka, h-1' = 0.642 (RSE 16%)
    lcl <- log(1.59)
    label("Apparent clearance CL/F at the 5.5 mg reference dose (L/h)") # Table 1 'CL/F5.5, L/h' = 1.59 (RSE 6%)
    lvc <- log(42.5)
    label("Apparent volume V/F at the 5.5 mg reference dose (L)") # Table 1 'V/F5.5, L' = 42.5 (RSE 10%)
    lrbase <- log(5270)
    label("Baseline endogenous selenium amount in the central compartment BASE (ug)") # Table 1 'BASE, ug' = 5270 (RSE 13%)

    fdepot_ldose_int <- 3.02
    label("Intercept of the relative bioavailability-ln(dose) line, F at a 1 ug dose (unitless)") # Table 1 footnote 'F = -0.229 x ln(DOSE) + 3.02'
    fdepot_ldose_slope <- -0.229
    label("Slope of relative bioavailability per unit natural-log dose in ug (unitless)") # Table 1 footnote 'F = -0.229 x ln(DOSE) + 3.02'

    etalrbase ~ 0.02849 # Table 1 BASE IIV 17 %CV (RSE 46%); omega^2 = log(1 + 0.17^2)

    addSd <- 55.9
    label("Additive residual error SD (ng/mL)") # Table 1 'Additive error, ug/L' = 55.9 (RSE 10%); reported as an SD (Methods 2.4)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    rbase <- exp(lrbase + etalrbase)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # The endogenous selenium amount is the initial condition of the central
    # compartment and is eliminated with kel (PopED set-up, Methods 2.4).
    central(0) <- rbase

    # Empirical dose-bioavailability relationship; DOSE in ug.
    f(depot) <- fdepot_ldose_int + fdepot_ldose_slope * log(DOSE_SELENITE_UG)

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
