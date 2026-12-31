Umezaki_2022_pazufloxacin_mouse_pk <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ddY; Pseudomonas aeruginosa",
    "thigh infection). One-compartment PK model with first-order",
    "subcutaneous absorption and first-order elimination for pazufloxacin",
    "serum concentrations after single subcutaneous doses of 2.5, 10 and",
    "40 mg/kg (Umezaki 2022 Methods 4.7 equation; Results 2.2 and Figure 1",
    "legend: ka = 0.96 1/h, ke = 2.40 1/h, Vd = 0.84 L/kg, the means of the",
    "per-dose fits). Doses are in mg/kg and the volume in L/kg, so Cc is in",
    "ug/mL. ka is smaller than ke, so the terminal phase is absorption-rate",
    "limited (flip-flop). Serum protein binding was 20.25% (fu = 0.7975),",
    "carried in the sibling PK/PD-index models",
    "Umezaki_2022_pazufloxacin_mouse_aucmic and",
    "Umezaki_2022_pazufloxacin_mouse_cmaxmic, which the authors drove with",
    "exposures simulated from this model. No between-animal variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Umezaki Y, Matsumoto K, Ikawa K, Yokoyama Y, Enoki Y, Shigemi A,",
    "Watanabe E, Nakamura K, Ueno K, Terazono H, Morikawa N, Takeda Y. (2022).",
    "Concentration-Dependent Activity of Pazufloxacin against Pseudomonas",
    "aeruginosa: An In Vivo Pharmacokinetic/Pharmacodynamic Study.",
    "Antibiotics (Basel) 11(7):982. doi:10.3390/antibiotics11070982.",
    "PMID: 35884236. PMCID: PMC9312304."
  )
  vignette <- "Umezaki_2022_pazufloxacin_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL (total serum pazufloxacin)"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "pazufloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pazufloxacin",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ddY, female, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "5 weeks at the start of cyclophosphamide",
    sex_female_pct = 100,
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP for 4 days then 100 mg/kg",
      "for 1 day) mice with a Pseudomonas aeruginosa ATCC 27853 thigh",
      "infection (100 uL of 6 x 10^4 CFU/mL per posterior thigh)"
    ),
    dose_range = "single subcutaneous doses of 2.5, 10 and 40 mg/kg",
    regions = "Japan (Kagoshima University)",
    notes = paste(
      "Serum sampled at 10, 15, 30, 60 and 120 min after the dose, three",
      "mice per time point (Figure 1: mean +/- SD, n = 3), assayed by HPLC",
      "(Supplementary Table S1). A one-compartment model was fitted to each",
      "dose level and the three per-dose estimates averaged: ka 0.96 +/- 0.25",
      "1/h, ke 2.40 +/- 0.55 1/h, Vd 0.84 +/- 0.12 L/kg (the +/- values are",
      "the spread across the three dose levels, not between-animal",
      "variability). Serum protein binding by ultrafiltration 20.25 +/-",
      "3.88%. The fitting program was MULTI (nonlinear least squares)."
    )
  )

  ini({
    # Methods 4.7: Cp = D * ka * (exp(-ke t) - exp(-ka t)) / (Vd * (ka - ke)),
    # D in mg/kg. The three values are the means over the 2.5, 10 and 40 mg/kg
    # per-dose fits (Results 2.2), repeated in the Figure 1 legend.
    lka <- log(0.96)
    label("First-order subcutaneous absorption rate constant ka (1/h)") # Results 2.2 and Figure 1 legend: ka = 0.96 1/h
    lkel <- log(2.40)
    label("First-order elimination rate constant ke (1/h)") # Results 2.2 and Figure 1 legend: ke = 2.40 1/h
    lvc <- log(0.84)
    label("Apparent volume of distribution Vd (L/kg)") # Results 2.2 and Figure 1 legend: Vd = 0.84 L/kg

    propSd <- fixed(0)
    label("Proportional residual error (fraction)") # not reported in Umezaki 2022
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    cl <- kel * vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg divided by L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
