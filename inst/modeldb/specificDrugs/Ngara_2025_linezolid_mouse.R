Ngara_2025_linezolid_mouse <- function() {
  description <- "Preclinical (mouse, BALB/c). One-compartment oral population PK model for linezolid in Mycobacterium tuberculosis H37Rv-infected female BALB/c mice receiving the BPaL (bedaquiline, pretomanid, linezolid) regimen with or without coadministered BTZ-043 (BPaLT). Coadministration with BTZ-043 reduces relative oral bioavailability F to 0.34-fold (a 66% exposure reduction). Residual error is proportional; no interindividual variability was estimated from the destructive-sampling combotherapy PK dataset."
  reference <- paste(
    "Ngara B, Flori L, van Wijk RC, Ernest JP, Tyagi S, Soni H, Holscher C,",
    "Walter K, Dreisbach J, Hoelscher M, Nuermberger EL, Savic RM.",
    "Translational Modeling of BTZ-043 to Predict Phase 2A Efficacy and",
    "Evaluate Drug-Drug Interactions With Bedaquiline, Pretomanid, and",
    "Linezolid in Murine Models. J Infect Dis. 2025;231(5):1252-1261.",
    "doi:10.1093/infdis/jiaf088. PMID: 39957252. PMCID: PMC12128049.",
    "Parameter estimates from Table 2 (BPaL mouse-PK model, Linezolid);",
    "structural ODEs from Supplementary Equations S1, S6, and S8.",
    sep = " "
  )
  vignette <- "Ngara_2025_btz043_bpal_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_BTZ043 = list(
      description = "Binary indicator for coadministration of BTZ-043 (100 mg/kg twice daily) alongside the BPaL regimen.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (BPaL regimen without BTZ-043)",
      notes = "Ngara 2025 Table 2 and footnote: 'F = Typicalvalue x FT' with FT = 34% (14% RSE) when BTZ-043 is coadministered (CONMED_BTZ043 = 1). Results: 'a 0.34-fold decrease in linezolid bioavailability', reducing AUC by 66%.",
      source_name = "BPaLT"
    )
  )

  population <- list(
    species = "mouse (BALB/c, female)",
    n_subjects = 6L,
    n_studies = 2L,
    sex_female_pct = 100,
    disease_state = "Female BALB/c mice aerosol-infected with Mycobacterium tuberculosis H37Rv (JHU2d and JHU2d2 experiments), treated starting 2 weeks post-infection.",
    dose_range = "Oral gavage linezolid 100 mg/kg once daily (2.0 mg per 20 g mouse), 5 days/week, combined with bedaquiline 25 mg/kg and pretomanid 100 mg/kg, with or without BTZ-043 100 mg/kg twice daily. Simulations evaluate dose adjustment to 300 mg/kg in BPaLT.",
    regions = "Johns Hopkins University Center for Tuberculosis Research, Baltimore, MD, USA",
    notes = "Plasma PK samples were collected in n = 3 mice per regimen (BPaL and BPaLT) from predose (24 h) to 6 h postdose on the last dosing day of week 4 of treatment (Methods, 'Combotherapy Mouse-PK and Mouse-PD Data'). Model doses are entered in mg per mouse (20 g standard BALB/c weight: dose_mg = dose_mgkg * 0.02)."
  )

  ini({
    # Structural PK parameters (Ngara 2025 Table 2, BPaL mouse-PK model: Linezolid)
    lcl     <- log(0.009)     ; label("Apparent clearance CL/F (L/h)")                                                    # Table 2 'CL/F, Lh-1 = 0.009 (11% RSE)'
    lvc     <- log(0.013)     ; label("Apparent central volume of distribution Vc/F (L)")                                 # Table 2 'Vc/F, L = 0.013 (30% RSE)'
    lka     <- log(0.22)      ; label("First-order oral absorption rate constant Ka (1/h)")                               # Table 2 'Ka, h-1 = 0.22 (7% RSE)'
    lfdepot <- fixed(log(1))  ; label("Relative oral bioavailability F without BTZ-043, structural anchor (fraction)")    # Table 2 'F = 1' (footnote a: fixed parameter value)

    # BTZ-043 drug-drug interaction covariate effect on relative bioavailability F
    cov_conmed_btz043_fdepot <- 0.34 ; label("Multiplicative factor on linezolid relative bioavailability F during BTZ-043 coadministration (unitless)") # Table 2 'FT, % = 34 (14% RSE)'; Results: '0.34-fold decrease in linezolid bioavailability'

    # Residual unexplained variability (no IIV estimated in combotherapy PK)
    propSd <- 0.47 ; label("Proportional residual error on linezolid plasma concentration (fraction)")                    # Table 2 'Proportional error, CV % = 47 (20% RSE)'
  })

  model({
    # 1. Individual parameters
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    ka  <- exp(lka)
    kel <- cl / vc

    # 2. One-compartment oral ODEs (Supplementary Equations S1, S6, S8)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 3. Bioavailability (Table 2 footnote: F = Typicalvalue * FT)
    f(depot) <- exp(lfdepot) * cov_conmed_btz043_fdepot^CONMED_BTZ043

    # 4. Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
