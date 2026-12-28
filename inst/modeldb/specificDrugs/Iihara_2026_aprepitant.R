Iihara_2026_aprepitant <- function() {
  description <- paste(
    "One-compartment PK model with first-order absorption (no lag) for oral",
    "aprepitant in healthy adults, linked to a simple Emax model of striatal",
    "neurokinin-1 (NK1) receptor occupancy as a function of plasma",
    "aprepitant concentration (Iihara 2026). The PK layer was fitted with",
    "PKSolver to the mean plasma profile after a single 125 mg oral dose",
    "(fasted); the occupancy layer was refitted by Iihara 2026 to the",
    "[18F]SPA-RQ PET trough occupancy data of Bergstrom 2004. Deterministic",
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
    sep = " "
  )
  vignette <- "Iihara_2026_nk1_receptor_occupancy"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot")

  compartmentData <- list(
    depot = list(analyte = "aprepitant", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "aprepitant", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 3L,
    age_range = "18-43 years (PK study); 23-41 years (PET studies)",
    weight_range = "66-92 kg (first PET study); within 20% of ideal body weight (PK study)",
    sex_female_pct = 31.7,
    disease_state = "Healthy volunteers",
    dose_range = "Single oral 125 mg aprepitant capsule, fasted, for the PK fit; oral 10, 30, 100 or 300 mg once daily for 14 days for the PET occupancy fit",
    regions = "Not reported",
    notes = paste(
      "PK: mean plasma aprepitant concentrations of the fasted arm of part 2",
      "of study 1 of a 4-period crossover study in 25 healthy subjects (13",
      "female, 12 male, mean age 28 years, range 18-43; Majumdar 2006),",
      "sampled to 96 h and read by the authors from Figure 2 of that paper",
      "(Iihara 2026 Supplementary Material 'PK source data'). Occupancy:",
      "striatal NK1 receptor occupancy by [18F]SPA-RQ PET 24 h after the last",
      "of 14 daily doses in two placebo-controlled studies of 12 and 4",
      "healthy males (Bergstrom 2004 Table 1; Supplementary Material 'PD",
      "source data'). sex_female_pct counts the three studies (13 of 41).",
      "Only mean data were modelled, so no variability was estimated.",
      sep = " "
    )
  )

  ini({
    # Iihara 2026 Table 1, 'Aprepitant' column (PKSolver fit to the mean profile).
    lka <- log(0.79217); label("Absorption rate constant (1/h)") # Table 1 'Ka' = 0.79217 h-1
    lcl <- log(5.52); label("Apparent clearance CL/F (L/h)") # Table 1 'CL/F' = 5.52 L/h
    lvc <- log(132.5); label("Apparent volume V/F (L)") # Table 1 'V/F' = 132.5 L

    # Simple Emax occupancy model (Supplementary Equation 4, gamma = 1),
    # refitted by Iihara 2026 to the Bergstrom 2004 PET data.
    lemax <- log(98.1); label("Maximal striatal NK1 receptor occupancy (%)") # Results 'Emax of 98.1%'; Supplementary Table 1 'Emax' = 98.1%
    lec50 <- log(10.4); label("Plasma concentration for half-maximal occupancy (ng/mL)") # Results 'EC50 of 10.4 ng/mL'; Supplementary Table 1 'EC50 for NK1 RO' = 10.4 ng/mL
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc

    # Supplementary Equation 4: RO% = Emax * Conc / (EC50 + Conc)
    RO <- emax * Cc / (ec50 + Cc)
  })
}
