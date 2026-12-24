Eljebari_2014_bupivacaine <- function() {
  description <- "One-compartment population PK model for total plasma bupivacaine in adults after a combined posterior lumbar plexus block and sciatic nerve block (150 mg of plain 0.5% bupivacaine per block, 30 min apart), with two parallel first-order absorption depots, one per injection site (Eljebari 2014)."
  reference <- paste(
    "Eljebari H, Jebabli N, Salouage I, Gaies E, Lakhal M, Boussofara M, Klouz A.",
    "Population pharmacokinetics of bupivacaine in combined lumbar and sciatic",
    "nerve block. Indian J Pharmacol. 2014;46(2):201-206.",
    "doi:10.4103/0253-7613.129318"
  )
  vignette <- "Eljebari_2014_bupivacaine"
  # CL is reported in mL/min and VC in mL; they are written here in L/min and
  # L so that a dose in mg gives Cc in mg/L, which equals the paper's ug/mL.
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")
  # depot = lumbar plexus injection site, depot2 = sciatic nerve injection site.
  dosing <- c("depot", "depot2")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested in the covariate step and not retained (Results: 'Body weight, age and sex have no discernible effects'). Mean 71.65 kg, range 55-92 kg (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the covariate step and not retained (Results). Mean 50.06 years, range 21-87 years (Table 1)."
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the covariate step and not retained (Results). 10 female / 21 male (Table 1)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bupivacaine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 31,
    n_studies = 1,
    age_range = "21-87 years",
    age_median = "50 years",
    weight_range = "55-92 kg",
    weight_median = "70 kg",
    sex_female_pct = 100 * 10 / 31,
    disease_state = "ASA physical status I-II adults scheduled for elective lower-extremity surgery under combined lumbar plexus and sciatic nerve block; hepatic or renal insufficiency excluded",
    dose_range = "150 mg plain bupivacaine 0.5% (30 mL, injected over 5 min) by posterior lumbar plexus block, then 150 mg (30 mL over 5 min) by sciatic nerve block (Labat approach) 30 min later; 300 mg total",
    regions = "Tunisia (Aziza Othmana Hospital, Tunis)",
    notes = "Table 1: age 50.06 +/- 21.43 years, weight 71.65 +/- 10.60 kg, height 168.4 +/- 8.7 cm, 10 F / 21 M. Total (racemic) bupivacaine measured by HPLC-UV, LLOQ 0.042 ug/mL. Sampling before injection, after block placement, and at 5, 10, 30, 45, 60, 120 and 240 min after the end of the second (sciatic) injection, which the paper takes as time 0."
  )

  ini({
    # Table 2, final model with two absorption kinetics (NONMEM VI, FOCE-I).
    lka <- log(0.00462); label("Absorption rate constant from the lumbar plexus site, Ka1 = K13 (1/min)") # Results text and Abstract Ka1 = 0.00462/min (Table 2 rounds to 0.0046)
    lka_depot2 <- log(0.292); label("Absorption rate constant from the sciatic nerve site, Ka2 = K23 (1/min)") # Table 2 theta4 Ka2 = 0.292 min^-1
    lcl <- log(930 / 1000); label("Systemic clearance CL (L/min)") # Table 2 theta1 CL = 930 mL/min
    lvc <- log(134000 / 1000); label("Central volume of distribution VC = V3 (L)") # Table 2 theta2 VC = 134000 mL

    # Table 2 'Inter individual variability (CV %)'; exponential IIV (Methods).
    # No CV definition is stated, so variances use log(1 + CV^2). Table 2
    # prints no IIV for Ka1 ('-').
    etalcl ~ log(1 + 0.7529^2) # Table 2 CL IIV 75.29 CV%
    etalvc ~ log(1 + 0.6340^2) # Table 2 VC IIV 63.40 CV%
    etalka_depot2 ~ log(1 + 1.071^2) # Table 2 Ka2 IIV 107.1 CV%

    # Methods: 'An exponential term was used to model the residual error'; no
    # residual estimate is reported anywhere in the paper.
    expSd <- fixed(0); label("Exponential (log-scale) residual error SD; not reported (unitless)") # Methods: exponential residual error, value not reported
  })

  model({
    ka <- exp(lka)
    ka_depot2 <- exp(lka_depot2 + etalka_depot2)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
