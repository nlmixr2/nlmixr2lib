Sang_2015_ciprofloxacin_chicken_infected <- function() {
  description <- paste0(
    "Preclinical (chicken, KeBao broiler, infected). One-compartment PK model with first-order ",
    "absorption and linear elimination for the ciprofloxacin (des-ethyl metabolite of enrofloxacin) concentration in INTESTINAL CONTENTS after a single ",
    "10 mg/kg oral enrofloxacin dose (Sang 2015 Table 2, column 'Infected model CIP'). ",
    "The ciprofloxacin curve was fitted on its own (not as a parent-metabolite model), so ka, V/F ",
    "and CL/F are apparent values referenced to the enrofloxacin dose: dose enrofloxacin into depot ",
    "and read Cc as ciprofloxacin. ",
    "Fitted by Sang 2015 in WinNonlin 5.2 to the mean concentrations of six broilers per sampling ",
    "time (destructive sampling); parameters are apparent (V/F, CL/F) per kg body weight. No ",
    "between-animal variability or residual error was reported, so the model is typical-value only."
  )
  reference <- paste(
    "Sang K, Hao H, Huang L, Wang X, Yuan Z. (2015).",
    "Pharmacokinetic-Pharmacodynamic Modeling of Enrofloxacin Against Escherichia coli in Broilers.",
    "Frontiers in Veterinary Science 2:80. doi:10.3389/fvets.2015.00080.",
    sep = " "
  )
  vignette <- "Sang_2015_enrofloxacin_chicken"
  units <- list(
    time = "h",
    dosing = "mg/kg (enrofloxacin)",
    concentration = "ug/mL (intestinal contents)"
  )

  compartmentData <- list(
    depot = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "chicken (KeBao broiler)",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "30 days at arrival, dosed after a 7-day acclimatisation",
    weight_range = "0.9-1.2 kg",
    sex_female_pct = 50,
    disease_state = "E. coli O2:K88 (strain Anhui 112)-INFECTED",
    dose_range = "10 mg/kg enrofloxacin as a single oral dose (API suspended in 5% sodium carboxymethyl cellulose)",
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    sampling = paste(
      "Destructive sampling: six broilers per group killed at each of 0, 0.25, 0.5, 0.75, 1,",
      "1.5, 2, 3, 4, 8, 12, 24 and 48 h after dosing; plasma and intestinal contents assayed",
      "for enrofloxacin and ciprofloxacin by HPLC-UV (Sang 2015 Methods, Pharmacokinetic Experiment)."
    ),
    notes = paste(
      "160 broilers were split into a healthy group and an infected group (80 each); the",
      "infected group received 8 mL of 1.2 x 10^9 CFU/mL E. coli Anhui 112 by oral gavage.",
      "Sang 2015 states plasma was also fitted with a one-compartment model but prints",
      "parameters for intestinal contents only. Sibling fits from the same table:",
      "Sang_2015_enrofloxacin_chicken_healthy, Sang_2015_enrofloxacin_chicken_infected, Sang_2015_ciprofloxacin_chicken_healthy, Sang_2015_enrofloxacin_totalFluoroquinolone_chicken_healthy, Sang_2015_enrofloxacin_totalFluoroquinolone_chicken_infected."
    )
  )

  ini({
    # Sang 2015 Table 2, column 'Infected model CIP'. WinNonlin one-compartment
    # first-order-absorption fit; V/F and CL/F are per kg body weight and
    # are converted here from mL/kg and mL/h/kg to L/kg and L/h/kg so that
    # a mg/kg dose gives ug/mL. Table 2 also prints Ke = 0.07 1/h and
    # T1/2e = 9.56 h, which are secondary: CL/F / (V/F) = 0.0725 1/h and
    # ln(2) / that = 9.56 h reproduce them.
    lka <- log(0.31)
    label("Absorption rate constant ka (1/h)") # Sang 2015 Table 2, Infected model CIP, 'Ka (h-1)' = 0.31
    lvc <- log(4.39284)
    label("Apparent volume of distribution V/F (L/kg)") # Sang 2015 Table 2, Infected model CIP, 'V/F (mL/kg)' = 4392.84 mL/kg
    lcl <- log(0.31852)
    label("Apparent clearance CL/F (L/h/kg)") # Sang 2015 Table 2, Infected model CIP, 'Cl/F (mL/h/kg)' = 318.52 mL/h/kg

    # Not reported: the fit was to group means with no error model printed,
    # so the residual error is held at zero.
    propSd <- fixed(0)
    label("Proportional residual error; not reported in Sang 2015 (fraction)") # Sang 2015 reports no residual error model
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
