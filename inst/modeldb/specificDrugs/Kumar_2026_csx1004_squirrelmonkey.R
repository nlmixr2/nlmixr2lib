Kumar_2026_csx1004_squirrelmonkey <- function() {
  description <- paste(
    "Preclinical (squirrel monkey). Two-compartment population PK model for the",
    "anti-fentanyl monoclonal antibody CSX-1004 with first-order SC absorption",
    "and linear elimination, pooling IV and SC administration (Kumar 2026)"
  )
  reference <- paste(
    "Kumar M, Burke EL, Zang Y, Sharma A, Bremer PT, Desai RI. Comparison of",
    "subcutaneous and intravenous administration of the monoclonal antibody",
    "CSX-1004 on fentanyl-induced respiratory depression in squirrel monkeys.",
    "Front Pharmacol. 2026;17:1964162. doi:10.3389/fphar.2026.1964162.",
    sep = " "
  )
  vignette <- "Kumar_2026_csx1004"
  # Model parameters (Table 2) are in absolute units: central/peripheral volumes
  # in mL and clearances in mL/h, so an amount in ug divided by a volume in mL
  # gives ug/mL. Dose a 40 mg/kg animal with amt = 40 * bodyweight_kg * 1000 ug.
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "CSX-1004", units = "ug", specimen = "administration site", verified = FALSE),
    central = list(analyte = "CSX-1004", units = "ug", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "CSX-1004", units = "ug", specimen = "serum", verified = FALSE)
  )

  covariateData <- list(
    DOSE_HIGH = list(
      description = "Highest-dose-cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (10 mg/kg dose cohort)",
      notes = paste(
        "1 = 40 mg/kg dose cohort (either route); 0 = 10 mg/kg IV reference",
        "cohort. Gates the treatment-group effect on the central volume of",
        "distribution (Kumar 2026 Equation 3 / Table 2), estimated separately in",
        "the IV and SC strata via ROUTE_IV."
      ),
      source_name = "treatment group (dose level)"
    ),
    ROUTE_IV = list(
      description = "IV-vs-SC administration route indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SC)",
      notes = paste(
        "1 = intravenous, 0 = subcutaneous. Selects the dosing compartment",
        "(central for IV, depot for SC) and, within the 40 mg/kg cohort, which",
        "treatment-group effect applies to the central volume of distribution."
      ),
      source_name = "treatment group (route)"
    )
  )

  population <- list(
    species = "squirrel monkey (Saimiri sciureus)",
    n_subjects = 8,
    n_observations = 158,
    sex = "5 male, 3 female",
    sex_female_pct = 37.5,
    age_range = "8-18 years",
    weight_range = "0.65-1.0 kg",
    disease_state = paste(
      "Healthy squirrel monkeys used as an experimental model of",
      "fentanyl-induced respiratory depression; CSX-1004 given prophylactically."
    ),
    dose_range = "10 and 40 mg/kg IV; 40 mg/kg SC",
    notes = paste(
      "Pooled PK analysis of 158 serum CSX-1004 concentrations across three",
      "treatment conditions (10 mg/kg IV, 40 mg/kg IV, 40 mg/kg SC). IV data",
      "were historical (Bremer et al. 2023) in the same animals; SC data were",
      "generated in the current study. Successive administrations in an animal",
      "were separated by a washout of at least 62 days (> 5 terminal half-lives).",
      "Monolix 2024R1 SAEM; no sex effect detected (data pooled across sexes)."
    )
  )

  ini({
    lka <- log(0.076)
    label("Absorption rate constant for SC administration (1/h)")
    lcl <- log(0.16)
    label("Clearance from the central compartment (mL/h)")
    lvc <- log(19.1)
    label("Central volume of distribution, 10 mg/kg IV reference cohort (mL)")
    lvp <- log(34.8)
    label("Peripheral volume of distribution (mL)")
    lq <- log(0.78)
    label("Intercompartmental clearance (mL/h)")
    # F estimated on the logit scale in the source (constrained to (0,1));
    # SAEM point estimate 0.99 (RSE 49.3%). The authors interpret F as the
    # bootstrap median 0.85 (95% CI 0.61-1.00) because of its imprecision; the
    # final-model value 0.99 (Table 2) is used here and, with no IIV on F,
    # reproduces the published simulations. See vignette Errata.
    lfdepot <- log(0.99)
    label("Absolute SC bioavailability (fraction)")

    # Treatment-group effect on the central volume of distribution: the
    # high-dose (40 mg/kg) shift relative to the 10 mg/kg IV reference,
    # estimated separately in the IV and SC strata (Kumar 2026 Eq 3, Table 2).
    cov_dose_high_vc_iv <- 0.68
    label("Central-volume shift of the 40 mg/kg IV cohort vs 10 mg/kg IV reference (unitless)")
    cov_dose_high_vc_sc <- 0.86
    label("Central-volume shift of the 40 mg/kg SC cohort vs 10 mg/kg IV reference (unitless)")

    # Inter-individual variability (Table 2, reported as omega SD; variance = SD^2)
    etalcl ~ 0.1369 # omega 0.37 (SD); 38.5% CV
    etalvc ~ 0.16 # omega 0.40 (SD); 41.4% CV
    etalvp ~ 0.2809 # omega 0.53 (SD); 57.1% CV

    propSd <- 0.28
    label("Proportional residual error (fraction)")
  })
  model({
    # Treatment-group (dose level x route) indicators for the central-volume
    # effect: XIV40 = 40 mg/kg IV cohort, XSC40 = 40 mg/kg SC cohort; the
    # 10 mg/kg IV reference cohort has both = 0 (Kumar 2026 Equation 3).
    grpIV40 <- DOSE_HIGH * ROUTE_IV
    grpSC40 <- DOSE_HIGH * (1 - ROUTE_IV)

    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + cov_dose_high_vc_iv * grpIV40 + cov_dose_high_vc_sc * grpSC40 + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Amount in ug, volume in mL -> ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
