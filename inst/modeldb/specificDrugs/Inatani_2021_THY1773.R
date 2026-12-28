Inatani_2021_THY1773 <- function() {
  description <- paste(
    "Human oral one-compartment pharmacokinetic model of THY1773 (TS-121; a",
    "novel selective arginine-vasopressin V1B receptor antagonist developed",
    "for major depressive disorder) linked to a simple Emax pituitary V1B",
    "receptor-occupancy (RO%) observable (Inatani 2021). The disposition",
    "layer is a reduction of the phase-1 single-ascending-dose clinical PK:",
    "apparent oral clearance CL/F and apparent volume Vz/F are the observed",
    "non-compartmental estimates at 30 mg, with the Simcyp-predicted",
    "first-order absorption rate constant ka. The receptor-occupancy layer",
    "is the paper's Emax model RO = Emax * Cpu / (EC50 + Cpu), where Cpu is",
    "the free plasma concentration (fu = 0.017) and EC50 = 3.51 nmol/L was",
    "assumed equal to the in vitro Ki for human V1B receptor binding; Emax",
    "was fixed to 100%. The original paper developed a Simcyp full-PBPK/RO",
    "model (a platform model that is not reproduced here); this file packages",
    "the clinically validated reduced PK plus the RO Emax layer, which",
    "together reproduce the paper's effective-dose criterion (RO maintained",
    "above 50% over a 24 h interval at a 10 mg oral dose).",
    sep = " "
  )
  reference <- paste(
    "Inatani S, Mizuno-Yasuhira A, Kamiya M, Nishino I, Sabia HD, Endo H.",
    "Prediction of a clinically effective dose of THY1773, a novel V1B",
    "receptor antagonist, based on preclinical data.",
    "Biopharm Drug Dispos. 2021;42(5):204-217. doi:10.1002/bdd.2273.",
    sep = " "
  )
  vignette <- "Inatani_2021_THY1773"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "THY1773",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "THY1773",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 1L,
    age_range = "healthy adult volunteers (phase 1 single-ascending-dose study)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy male or female volunteers in a first-in-human, randomized,",
      "double-blind, placebo-controlled single-ascending-dose study of TS-121",
      "capsules (active ingredient THY1773) conducted in the United States.",
      "THY1773 is developed for major depressive disorder; the clinical PK",
      "characterised here is from healthy volunteers, not patients."
    ),
    dose_range = paste(
      "Single oral doses of 0.5, 2.5, 4, 8, 15, 30 or 50 mg as THY1773, or",
      "placebo, allocated 3:1 in a fasted state (Inatani 2021 Phase 1",
      "clinical study). PK was dose-linear over 0.5-50 mg."
    ),
    regions = "United States",
    notes = paste(
      "Sixty-eight healthy volunteers enrolled (active + placebo).",
      "Observed single-dose PK at 30 mg (Table 7): AUC0-inf 21340 h.ng/mL,",
      "Cmax 949 ng/mL, median tmax 1.27 h, t1/2 20.5 h, apparent oral",
      "clearance CL/F 1.52 L/h, apparent terminal volume Vz/F 43.6 L.",
      "Averaged over the 0.5-50 mg range the paper reports CL/F 1.32 L/h and",
      "Vz/F 40.6 L. The underlying Simcyp PBPK/RO simulations used the",
      "built-in Sim-Healthy Volunteers population (ages 20-50 years, 50/50",
      "male/female). A separately conducted phase-1 PET receptor-occupancy",
      "study estimated steady-state pituitary V1B RO of 55.3% at 10 mg and",
      "75.1% at 50 mg (unpublished data cited in the Discussion)."
    )
  )

  ini({
    # Structural PK parameters -- observed phase-1 single-dose NCA at 30 mg
    # (Inatani 2021 Table 7); CL/F and Vz/F are apparent (bioavailability
    # folded in; human F assumed 100% in the paper's prediction-accuracy
    # analysis). ka is the Simcyp-predicted first-order absorption rate.
    lka <- log(3.10)
    label("Absorption rate constant (1/h)") # Table 2, Simcyp-predicted ka = 3.10 /h
    lcl <- log(1.52)
    label("Apparent oral clearance CL/F (L/h)") # Table 7, 30 mg CLpo = 1.52 L/h
    lvc <- log(43.6)
    label("Apparent central volume Vz/F (L)") # Table 7, 30 mg Vdz/F = 43.6 L

    # Receptor-occupancy (Emax) layer -- Inatani 2021 Eq. (8), Table 2.
    # Both were assumptions held constant, so wrapped in fixed().
    emax <- fixed(100)
    label("Maximum V1B receptor occupancy (%)") # Table 2, Emax = 100% (assumption)
    lec50 <- fixed(log(3.51))
    label("Free-plasma EC50 for V1B occupancy (nmol/L)") # Table 2, EC50 = 3.51 nmol/L (Ki, assumption)
    fu <- fixed(0.017)
    label("Fraction unbound in human plasma (fraction)") # Table 2, fu = 0.017 (experimental)

    # IIV -- derived from the observed between-subject %CV of the 30 mg NCA
    # (Inatani 2021 Table 7: CL/F %CV 37, Vz/F %CV 27.3). These observed
    # coefficients of variation conflate true between-subject variability
    # with residual/NCA noise (no mixed-effects model was fitted); see the
    # vignette 'Assumptions and deviations'. var = log(1 + CV^2).
    etalcl ~ 0.1284 # Table 7, CL/F '% CV' 37 -> log(1 + 0.37^2)
    etalvc ~ 0.07192 # Table 7, Vz/F '% CV' 27.3 -> log(1 + 0.273^2)

    # Residual error -- not reported (no mixed-effects fit); placeholder
    # proportional error for simulation. See vignette 'Assumptions'.
    propSd <- 0.1
    label("Proportional residual error (fraction)") # assumed; not reported in source
  })

  model({
    # Individual PK parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # Disposition (oral one-compartment)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Plasma concentration (central in mg, vc in L -> mg/L; *1000 -> ng/mL)
    Cc <- central / vc * 1000

    # V1B receptor occupancy. Free plasma concentration converted from ng/mL
    # to nmol/L via MW 483.99 g/mol (Table 2): Cpu[nmol/L] = fu*Cc*1000/MW.
    # EC50 is on the same free nmol/L basis (Inatani 2021 Eq. 8).
    ec50 <- exp(lec50)
    Cpu <- fu * Cc * 1000 / 483.99
    RO <- emax * Cpu / (ec50 + Cpu)

    Cc ~ prop(propSd)
  })
}
