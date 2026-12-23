Iihara_2026_netupitant <- function() {
  description <- paste(
    "Two-compartment PK model with first-order absorption and an absorption",
    "lag for oral netupitant in healthy adults, linked to a sigmoid Emax",
    "model of striatal neurokinin-1 (NK1) receptor occupancy as a function",
    "of plasma netupitant concentration (Iihara 2026). The PK layer was fitted",
    "with PKSolver to the mean plasma profile after a single 300 mg oral dose",
    "(fasted); the occupancy layer is the [11C]-GR205171 PET sigmoid Emax fit",
    "of Spinelli 2013 as reported by Iihara 2026. Deterministic",
    "typical-value model with no between-subject or residual variability.",
    "Outputs: Cc (ng/mL) and RO (striatal NK1 receptor occupancy, %).",
    sep = " "
  )
  reference <- paste(
    "Iihara H, Bianchini G, Aapro M, Licata L, Bernareggi A, Navari RM,",
    "Park YH, Jordan K, Vidal M, Scotte F, Roeland EJ, Schwartzberg L,",
    "Rugo HS. Netupitant versus aprepitant: model-predicted neurokinin-1",
    "receptor occupancy and implications for long-delayed nausea and",
    "vomiting prevention. Support Care Cancer. 2026;34(10):933.",
    "doi:10.1007/s00520-026-11175-y.",
    "Occupancy parameters originate from Spinelli T, et al. Netupitant PET",
    "imaging and ADME studies in humans. J Clin Pharmacol. 2013;54:97-108.",
    "doi:10.1002/jcph.198.",
    sep = " "
  )
  vignette <- "Iihara_2026_nk1_receptor_occupancy"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot")

  compartmentData <- list(
    depot = list(analyte = "netupitant", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "netupitant", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "netupitant", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 2L,
    age_range = "22-45 years (PK study); 20-25 years (PET study)",
    sex_female_pct = 26.7,
    disease_state = "Healthy volunteers",
    dose_range = "Single oral 300 mg netupitant (with palonosetron 0.5 mg as NEPA), fasted, for the PK fit; single oral 100, 300 or 450 mg netupitant for the PET occupancy fit",
    regions = "Not reported",
    notes = paste(
      "PK: arithmetic-mean plasma netupitant concentrations of the fasted arm",
      "of a randomized crossover phase 1 study in 24 healthy adults (8 female,",
      "16 male, 22-45 years, BMI 18.5-30 kg/m^2; Calcagnile 2015) sampled to",
      "240 h (Iihara 2026 Supplementary Material 'PK source data').",
      "Occupancy: striatal NK1 receptor occupancy by [11C]-GR205171 PET in 6",
      "healthy males (mean age 22.3 years, BMI 21-28 kg/m^2) scanned about 6,",
      "24, 48, 72 and 96 h after a single 100, 300 or 450 mg dose (Spinelli",
      "2013; Supplementary Material 'PD source data'). sex_female_pct counts",
      "both studies (8 of 30). Only mean data were modelled, so no",
      "variability was estimated.",
      sep = " "
    )
  )

  ini({
    # Iihara 2026 Table 1, 'Netupitant' column (PKSolver fit to the mean profile).
    lka <- log(0.45357); label("Absorption rate constant (1/h)") # Table 1 'Ka' = 0.45357 h-1
    ltlag <- log(0.825); label("Absorption lag time (h)") # Table 1 'tlag' = 0.825 h
    lcl <- log(15.05); label("Apparent clearance CL/F (L/h)") # Table 1 'CL/F' = 15.05 L/h
    lvc <- log(463.5); label("Apparent central volume V/F (L)") # Table 1 'V/F' = 463.5 L
    lq <- log(17.27); label("Apparent intercompartmental clearance CL2/F (L/h)") # Table 1 'CL2/F' = 17.27 L/h
    lvp <- log(1032.3); label("Apparent peripheral volume V2/F (L)") # Table 1 'V2/F' = 1032.3 L

    # Sigmoid Emax occupancy model (Supplementary Equation 3), parameters taken
    # unchanged from Spinelli 2013 (Methods 'PD modeling'; Results 'Netupitant').
    lemax <- fixed(log(93.0)); label("Maximal striatal NK1 receptor occupancy (%)") # Results 'Emax of 93.0%'; Supplementary Table 1 'Emax' = 93.0%
    lec50 <- fixed(log(10.2)); label("Plasma concentration for half-maximal occupancy (ng/mL)") # Results 'EC50 of 10.2 ng/mL'; Supplementary Table 1 'EC50 for NK1 RO' = 10.2 ng/mL
    lhill <- fixed(log(1.1)); label("Sigmoidicity of the concentration-occupancy relationship (unitless)") # Results 'gamma = 1.1'; Supplementary Table 1 'gamma' = 1.1
  })

  model({
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc

    # Supplementary Equation 3: RO% = Emax * Conc^gamma / (EC50^gamma + Conc^gamma)
    RO <- emax * Cc^hill / (ec50^hill + Cc^hill)
  })
}
