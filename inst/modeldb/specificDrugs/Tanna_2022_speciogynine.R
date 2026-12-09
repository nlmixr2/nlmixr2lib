Tanna_2022_speciogynine <- function() {
  description <- paste0(
    "Two-compartment PK model with first-order absorption, an absorption lag and linear elimination ",
    "from the central compartment for speciogynine, a 3S-configuration indole alkaloid of kratom (Mitragyna ",
    "speciosa), in healthy adults given a single 2 g oral dose of a characterised kratom leaf powder ",
    "(K51, 3.18 mg speciogynine per g) as a tea. Fitted by Tanna 2022 in Phoenix WinNonlin to the MEDIAN ",
    "concentration-time profile of the five participants who completed the study (naive pooled, ",
    "weighting 1/yhat^2), so all parameters are apparent (/F) typical values with no between-subject ",
    "variability and no reported residual error magnitude. Dose in nmol of speciogynine; concentration in nM. ",
    "Sibling models from the same paper: Tanna_2022_mitragynine, Tanna_2022_paynantheine, Tanna_2022_mitraciliatine, Tanna_2022_speciociliatine, Tanna_2022_isopaynantheine."
  )
  reference <- paste(
    "Tanna RS, Nguyen JT, Hadi DL, Manwill PK, Flores-Bocanegra L, Layton ME, White JR, Cech NB,",
    "Oberlies NH, Rettie AE, Thummel KE, Paine MF. (2022).",
    "Clinical Pharmacokinetic Assessment of Kratom (Mitragyna speciosa), a Botanical Product with",
    "Opioid-like Effects, in Healthy Adult Participants. Pharmaceutics 14(3):620.",
    "doi:10.3390/pharmaceutics14030620. PMCID: PMC8950611.",
    "Model structure: Section 3.3 and Figure 4. Parameter estimates: Table 2, column 'Speciogynine'.",
    sep = " "
  )
  vignette <- "Tanna_2022_kratom"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "speciogynine", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "speciogynine", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "speciogynine", units = "nmol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "26-40 years (all six dosed participants)",
    sex_female_pct = 40,
    race_ethnicity = c(White = 66.7, Black = 16.7, Multiracial = 16.7),
    disease_state = "healthy adults with prior intermittent kratom use, abstinent for at least two weeks",
    dose_range = "single oral dose of 2 g kratom leaf powder (K51) steeped as a tea in 240 mL water, after an overnight fast",
    regions = "United States (Washington State University, NCT04392011)",
    notes = paste0(
      "Seven participants were enrolled (three male, four female); one female vomited 20 min post-dose ",
      "and was replaced, and the replacement was withdrawn after the 48 h sample, leaving five completers ",
      "(three male, two female) whose median profile was modelled. Race and age are reported for the six ",
      "dosed participants (Section 3.1); no weights were reported. Sampling 0.25-120 h (Section 2.2)."
    )
  )

  ini({
    lka <- log(0.970); label("First-order absorption rate constant k01 (1/h)") # Table 2 k01 = 0.970 (SE 0.352)
    lcl <- log(32.7); label("Apparent clearance CL/F (L/h)") # Table 2 CL/F = 32.7 (SE 1.38)
    lvc <- log(157); label("Apparent central volume V1/F (L)") # Table 2 V1/F = 157 (SE 43.6)
    lvp <- log(468); label("Apparent peripheral volume V2/F (L)") # Table 2 V2/F = 468 (SE 42.9)
    lq <- log(33.9); label("Apparent intercompartmental clearance CLD/F (L/h)") # Table 2 CLD/F = 33.9 (SE 5.93)
    ltlag <- log(0.48); label("Absorption lag time (h)") # Table 2 tlag = 0.48 (SE 0.004)
    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)") # Section 3.3 weighting 1/yhat^2; no residual estimate reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    tlag <- exp(ltlag)

    # Table 2 secondary microconstants: k10 = 0.208, k12 = 0.215, k21 = 0.072 (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
