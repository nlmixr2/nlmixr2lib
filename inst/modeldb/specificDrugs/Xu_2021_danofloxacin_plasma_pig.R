Xu_2021_danofloxacin_plasma_pig <- function() {
  description <- paste(
    "Preclinical (pig, Duroc x Large White x Landrace crossbred). Two-compartment",
    "PK model with first-order absorption for danofloxacin in PLASMA after a single",
    "2.5 mg/kg intramuscular dose in healthy six-week-old pigs (Xu 2021). Xu 2021",
    "fitted each animal's plasma profile in WinNonlin 5.2.1 and reports the means of",
    "the individual estimates (Table 1, n = 6); the WinNonlin primary parameters",
    "(central volume V/F and the micro-constants K01, K10, K12, K21) are packaged as",
    "typical values. Volume and rate constants are apparent (bioavailability not",
    "estimated) and body-weight normalised, so the model is dosed in mg/kg and",
    "returns Cc in ug/mL. No between-animal variability model or residual error was",
    "reported, so the model has no etas and propSd is fixed at 0 (typical-value",
    "simulation). Companion model: Xu_2021_danofloxacin_elf_pig, the separate fit",
    "to pulmonary epithelial lining fluid (PELF) concentrations in the same study,",
    "which also carries the ex vivo PK/PD (sigmoid Imax) model."
  )
  reference <- paste(
    "Xu Z, Huang A, Luo X, Zhang P, Huang L, Wang X, Mi K, Fang S, Huang X, Li J,",
    "Yuan Z, Hao H. (2021). Exploration of Clinical Breakpoint of Danofloxacin for",
    "Glaesserella parasuis in Plasma and in PELF. Antibiotics (Basel) 10(7):808.",
    "doi:10.3390/antibiotics10070808. PMID: 34356730. PMCID: PMC8300709.",
    "PK parameters: Table 1, Plasma column. Design: Sections 2.2 and 2.4.3.",
    "Observed mean concentrations: Supplementary Table S2 and Figure 3.",
    sep = " "
  )
  vignette <- "Xu_2021_danofloxacin_pig"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "danofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "danofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "danofloxacin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (crossbred, Duroc x Large White x Landrace)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "six weeks old at purchase, acclimatised for 7 days before the study",
    weight_range = "20 +/- 2 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = "single 2.5 mg/kg body-weight intramuscular dose",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    sampling = "Plasma at 0, 0.08, 0.17, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 24, 36 and 48 h; not detected at 36 and 48 h (Table S2).",
    bioanalysis = "HPLC-UV (280 nm); plasma LOD 0.02 ug/mL, LOQ 0.05 ug/mL, linear 0.05-5 ug/mL (Section 3.2.3).",
    notes = paste(
      "Section 2.4.3 states that twelve pigs were dosed; Table 1 and Table S2 report",
      "n = 6 for each matrix (plasma and PELF), consistent with six animals per",
      "matrix. Sex was not reported. Danofloxacin protein binding: fraction",
      "unbound 0.8974 by equilibrium dialysis (Section 2.4.5)."
    )
  )

  ini({
    # Xu 2021 Table 1, Plasma column: means of the six per-animal WinNonlin
    # two-compartment fits (per-kg apparent values). The table's 'Vd/F' is
    # the WinNonlin primary central volume V/F: with K01, K10, K12 and K21
    # it reproduces the Table S2 mean profile (vignette), whereas a
    # terminal-phase volume would not.
    lka <- log(25.04)
    label("Absorption rate constant from the intramuscular site ka (1/h)") # Table 1, Plasma, K01 = 25.04 +/- 32.21 1/h
    lvc <- log(3.53173)
    label("Apparent central volume of distribution Vc/F (L/kg)") # Table 1, Plasma, Vd/F = 3531.73 +/- 49.12 mL/kg
    lkel <- log(0.13)
    label("Elimination rate constant from the central compartment kel (1/h)") # Table 1, Plasma, K10 = 0.13 +/- 0.03 1/h
    lk12 <- log(0.12)
    label("Central-to-peripheral distribution rate constant k12 (1/h)") # Table 1, Plasma, K12 = 0.12 +/- 0.04 1/h
    lk21 <- log(0.13)
    label("Peripheral-to-central distribution rate constant k21 (1/h)") # Table 1, Plasma, K21 = 0.13 +/- 0.10 1/h

    propSd <- fixed(0)
    label("Proportional residual SD; not reported for the per-animal fits (fraction)") # Section 2.4.5 reports no error model
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
