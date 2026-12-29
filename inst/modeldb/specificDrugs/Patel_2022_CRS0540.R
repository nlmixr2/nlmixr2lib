Patel_2022_CRS0540 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order oral absorption,",
    "oral bioavailability (50%), and linear elimination for the novel PolC",
    "DNA polymerase inhibitor CRS0540 (CRS370540) in virtual human patients",
    "with disseminated listeriosis (Patel 2022). Because CRS0540 had not yet",
    "been dosed in humans, the clearance (0.36 L/h/kg), volume of",
    "distribution (3.50 L/kg), and absorption rate constant (1.44 1/h) are",
    "rodent-to-human allometric projections entered into the ADAPT PRIOR",
    "subroutine with 40% between-subject CV for 10,000-subject Monte Carlo",
    "simulations of once-daily oral and IV bolus dosing (10-100 mg/kg/day).",
    "Oral doses enter depot (bioavailability F = 0.50 from rodents) and IV",
    "bolus doses enter central directly (F = 1). Outputs total plasma",
    "concentration Cc and unbound plasma concentration Cu = 0.21 * Cc (79%",
    "human plasma protein binding) used to evaluate probability of target",
    "attainment against the hollow-fibre EC80 target (fAUC0-24/MIC >= 36.4).",
    "Companion model: Patel_2022_CRS0540_hfs."
  )
  reference <- paste(
    "Patel S, Chapagain M, Mason C, Gingrich M, Athale S, Ribble W,",
    "Hoang T, Day J, Sun X, Jarvis T, Ochsner UA, Howe D, Gumbo T.",
    "Potency of the novel PolC DNA polymerase inhibitor CRS0540 in a",
    "disseminated Listeria monocytogenes intracellular hollow-fibre model.",
    "J Antimicrob Chemother. 2022;77(10):2876-2885.",
    "doi:10.1093/jac/dkac269. PMCID: PMC9525089. PK parameters from Methods",
    "'PK assumptions' and 'Monte Carlo simulations', and Table 3."
  )
  vignette <- "Patel_2022_CRS0540"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "CRS0540", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CRS0540", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10000L,
    n_studies = NA_integer_,
    disease_state = "disseminated listeriosis (Listeria monocytogenes; virtual human population)",
    dose_range = "10, 20, 40, 80, and 100 mg/kg once daily for 7 days (oral and IV bolus)",
    regions = NA_character_,
    notes = paste(
      "Not a fitted human cohort. CRS0540 had not been dosed in humans at",
      "publication; CL (0.36 L/h/kg), V (3.50 L/kg), and Ka (1.44 1/h) were",
      "projected by rodent-to-human allometry (predicted human half-life",
      "6.74 h), with 79% human plasma protein binding (fu = 0.21) and 50%",
      "oral bioavailability assumed from rodents. Parameters with 40%",
      "between-subject CV were entered into ADAPT subroutine PRIOR for",
      "10,000-subject Monte Carlo simulations (Methods and Table 3). All",
      "PK parameters and doses are weight-normalized (per kg)."
    )
  )

  ini({
    # Allometry-projected human PK prior (Patel 2022 Methods and Table 3).
    lka <- log(1.44)
    label("First-order oral absorption rate constant Ka (1/h)") # Patel 2022 Table 3 and Methods, 'absorption rate constant (Ka) of 1.44 per h'
    lcl <- log(0.36)
    label("Total plasma clearance per unit body weight CL (L/h/kg)") # Patel 2022 Table 3 and Methods, 'clearance of 0.36 L/h/kg'
    lvc <- log(3.50)
    label("Central volume of distribution per unit body weight V (L/kg)") # Patel 2022 Table 3 and Methods, 'volume of 3.5 L/kg'

    # Rodent oral bioavailability and human plasma protein binding.
    lfdepot <- fixed(log(0.50))
    label("Oral bioavailability, assumed from rodents (fraction)") # Patel 2022 Methods, 'For per oral dosing, the bioavailability of 50% identified in rodents was assumed'
    fu <- fixed(0.21)
    label("Unbound fraction in human plasma, 79% protein binding (fraction)") # Patel 2022 Methods 'PK assumptions', 'Protein binding in humans is 79%'; Results 'Monte Carlo experiments'

    # Between-subject variability: 40% CV on CL, V, and Ka -> omega^2 = log(1 + 0.40^2) = 0.14842.
    etalka ~ 0.14842 # Patel 2022 Table 3, Ka CV = 40%: log(1 + 0.40^2) = 0.14842
    etalcl ~ 0.14842 # Patel 2022 Table 3, Clearance CV = 40%: log(1 + 0.40^2) = 0.14842
    etalvc ~ 0.14842 # Patel 2022 Table 3, Volume CV = 40%: log(1 + 0.40^2) = 0.14842

    # No residual error was reported or used in the Monte Carlo simulations.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # Patel 2022 reports no residual error for the Monte Carlo simulations
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    fdepot <- exp(lfdepot)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # (mg/kg) / (L/kg) = mg/L. Total (Cc) and unbound (Cu) plasma CRS0540.
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
