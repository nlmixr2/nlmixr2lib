RiberaArmengol_2022_mirabegron <- function() {
  description <- paste(
    "Five-compartment, seven-parameter linear population PK model for oral",
    "controlled-release mirabegron (50 mg tablet) fitted in Monolix 2020R1 to",
    "pooled published human plasma concentration-time profiles across seven",
    "literature studies to characterise mirabegron kinetics in plasma and the",
    "bladder detrusor for overactive bladder in spinal cord injury patients.",
    "Comprises a three-compartment sequential absorption chain (depot ->",
    "transit1 -> transit2 -> central) with distinct first-order rate constants",
    "(ka1, ka2, ka3), a central plasma compartment (volume Vi, elimination rate",
    "kel), and reversible first-order exchange (k45, k54) with an unobserved",
    "detrusor peripheral compartment (peripheral1). PAGE 30 (2022) Abstr 10012",
    "by Ribera Armengol and Chappell; distinct from their 3-compartment PAGE",
    "2023 mirabegron model."
  )
  reference <- "Ribera Armengol M, Chappell MJ. A perspective on the kinetics of the oral administration of Mirabegron to treat overactive bladder in spinal cord injury patients. PAGE 30 (2022) Abstr 10012 [www.page-meeting.org/?abstract=10012]."
  vignette <- "RiberaArmengol_2022_mirabegron"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  # Paper-specific first-order transfer rates for the first two steps of the
  # non-uniform three-compartment absorption chain (ka1: depot -> transit1,
  # ka2: transit1 -> transit2). The terminal absorption rate into plasma
  # (ka3: transit2 -> central) uses the registered lk_<organ>_central pattern
  # (lk_transit2_central), and plasma-detrusor exchange uses canonical lk12 / lk21.
  paper_specific_parameters <- c(
    "lk_depot_transit1",
    "lk_transit1_transit2"
  )

  compartmentData <- list(
    depot = list(analyte = "mirabegron", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "mirabegron", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "mirabegron", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mirabegron", units = "mg", specimen = "plasma", verified = TRUE),
    # Compartment 5 in Ribera Armengol 2022 represents the bladder detrusor
    # (unobserved; only plasma concentrations were fitted).
    peripheral1 = list(analyte = "mirabegron", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 7L,
    age_range = "not reported in abstract (pooled pediatric/adolescent and adult literature cohorts)",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract (includes healthy Japanese [4], East Asian [6], and general cohorts [3],[5],[7]-[9])",
    disease_state = "Overactive bladder / neurogenic detrusor overactivity target indication (spinal cord injury OAB); fitted to pooled published plasma PK profiles from healthy adults and pediatric/adolescent OAB/NDO patients receiving 50 mg oral controlled-release mirabegron tablets (cited studies [3]-[9]).",
    dose_range = "50 mg oral controlled-release mirabegron tablet",
    notes = "Pooled published plasma concentration-time profiles from 7 studies ([3] Rittig 2020, [4] Iitsuka 2014, [5] Krauwinkel 2012, [6] Iitsuka 2015, [7] Lee 2013, [8] Eltink 2012, [9] Malik 2012) fitted in Monolix 2020R1. Subject counts, demographic distributions, covariates, bioavailability, and residual error are not reported in the PAGE 30 (2022) abstract."
  )

  ini({
    # Structural PK parameters (PAGE 30 2022 Abstr 10012 Results).
    # Bioavailability F is not stated in the abstract and is taken as 1.
    lk_depot_transit1 <- log(0.75)
    label("Absorption chain rate constant from depot to transit1, ka1 (1/h)") # Results: ka1 = 0.75 h^-1 (20% IIV)
    lk_transit1_transit2 <- log(2.26)
    label("Absorption chain rate constant from transit1 to transit2, ka2 (1/h)") # Results: ka2 = 2.26 h^-1 (126% IIV; max fixed-effect RSE 33.8%)
    lk_transit2_central <- log(0.88)
    label("Absorption chain rate constant from transit2 to plasma, ka3 (1/h)") # Results: ka3 = 0.88 h^-1 (40% IIV)
    lk12 <- log(0.25)
    label("Plasma-to-detrusor transfer rate constant, k45 (1/h)") # Results: k45 = 0.25 h^-1 (16% IIV)
    lk21 <- log(0.067)
    label("Detrusor-to-plasma transfer rate constant, k54 (1/h)") # Results: k54 = 0.067 h^-1 (63% IIV)
    lkel <- log(0.095)
    label("Elimination rate constant from plasma, kel (1/h)") # Results: kel = 0.095 h^-1 (40% IIV)
    lvc <- log(3.5)
    label("Volume of plasma compartment, Vi (L)") # Results: Vi = 3.5 L (123% IIV)

    # Inter-individual variability (PAGE 30 2022 Abstr 10012 Results).
    # Abstract reports % IIV for each parameter; converted to log-normal
    # variance omega^2 = log(CV^2 + 1). No eta correlations reported.
    etalk_depot_transit1 ~ 0.039221 # Results: ka1 20% IIV -> log(0.20^2 + 1) = 0.039221
    etalk_transit1_transit2 ~ 0.950731 # Results: ka2 126% IIV -> log(1.26^2 + 1) = 0.950731
    etalk_transit2_central ~ 0.148420 # Results: ka3 40% IIV -> log(0.40^2 + 1) = 0.148420
    etalk12 ~ 0.025278 # Results: k45 16% IIV (RE SD RSE 121%) -> log(0.16^2 + 1) = 0.025278
    etalk21 ~ 0.334255 # Results: k54 63% IIV -> log(0.63^2 + 1) = 0.334255
    etalkel ~ 0.148420 # Results: kel 40% IIV (RE SD RSE 56.9%) -> log(0.40^2 + 1) = 0.148420
    etalvc ~ 0.921437 # Results: Vi 123% IIV -> log(1.23^2 + 1) = 0.921437

    # Residual error is not reported in the PAGE 30 (2022) abstract;
    # encoded as 0 (see vignette Errata).
    propSd <- fixed(0)
    label("Proportional residual error; not reported in abstract (fraction)") # Residual error not reported in PAGE 30 (2022) Abstr 10012
  })

  model({
    # 1. Individual structural parameters (log-normal IIV; no covariates reported)
    k_depot_transit1 <- exp(lk_depot_transit1 + etalk_depot_transit1)
    k_transit1_transit2 <- exp(lk_transit1_transit2 + etalk_transit1_transit2)
    k_transit2_central <- exp(lk_transit2_central + etalk_transit2_central)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)

    # 2. Five-compartment linear ODE system:
    #    1 -> 2 -> 3 (depot -> transit1 -> transit2) absorption input chain
    #    -> 4 (central, plasma; volume Vi, elimination kel)
    #    <-> 5 (peripheral1, bladder detrusor; k45 = k12, k54 = k21)
    d/dt(depot) <- -k_depot_transit1 * depot
    d/dt(transit1) <- k_depot_transit1 * depot - k_transit1_transit2 * transit1
    d/dt(transit2) <- k_transit1_transit2 * transit1 - k_transit2_central * transit2
    d/dt(central) <- k_transit2_central * transit2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation: mirabegron plasma concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
