Azizi_2021_uchl1 <- function() {
  description <- paste(
    "One-compartment kinetic model for blood ubiquitin C-terminal",
    "hydrolase-L1 (UCH-L1) biomarker levels after mild traumatic brain",
    "injury (concussion) in humans (Azizi 2021). Analogy to first-order",
    "oral absorption: instantaneous release of biomarker D0 (pg) into brain",
    "interstitial fluid (depot) at impact t = 0 enters the blood compartment",
    "(central, nominal total blood volume Vd = 5,000 mL) with fraction",
    "F = 0.8 and first-order absorption rate constant ka = 0.09 1/h, and is",
    "eliminated first-order with rate constant ke = 0.0866 1/h.",
    "Deterministic literature-parameterized model (no estimated IIV or",
    "residual error); validated against NCAA-CARE concussed athlete data",
    "(n = 123 with date stamps) by per-subject least-squares estimation of",
    "D0. Models post-concussion elevation above baseline (normal plasma",
    "UCH-L1 is 10-40 pg/mL in Table 1). Nominal Figure 3 input is a bolus",
    "amt = 400,000 pg into depot at t = 0.",
    sep = " "
  )
  reference <- paste(
    "Azizi S, Hier DB, Allen B, Obafemi-Ajayi T, Olbricht GR, Thimgan MS,",
    "Wunsch DC II. A Kinetic Model for Blood Biomarker Levels After Mild",
    "Traumatic Brain Injury. Front Neurol. 2021;12:668606.",
    "doi:10.3389/fneur.2021.668606. PMID: 34295300. PMCID: PMC8289906.",
    sep = " "
  )
  vignette <- "Azizi_2021_mTBI_biomarkers"
  units <- list(
    time = "h",
    dosing = "pg",
    concentration = "pg/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "ubiquitin C-terminal hydrolase-L1 (UCH-L1)",
      units = "pg",
      specimen = "brain ISF",
      verified = TRUE
    ),
    central = list(
      analyte = "ubiquitin C-terminal hydrolase-L1 (UCH-L1)",
      units = "pg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 123L,
    n_studies = 1L,
    disease_state = "Mild traumatic brain injury (concussion) in collegiate athletes (NCAA-CARE study)",
    dose_range = "Endogenous release bolus D0 into brain ISF at impact t = 0 (nominal D0 = 400,000 pg in Table 2 and Figure 3)",
    regions = "United States (NCAA-CARE / FITBIR repository)",
    notes = paste(
      "Parameters ka and ke were derived from literature mid-range estimates",
      "of t1/2 (8 h) and Tmax (8 h) across cited studies (Table 1, refs 8,",
      "12, 14, 16-18); normal plasma UCH-L1 level is 10-40 pg/mL (Table 1).",
      "Validated on n = 123 concussed subjects with date-stamped UCH-L1",
      "measurements out of 356 concussed subjects in the NCAA-CARE dataset",
      "(sampled at <6 h, 24-48 h, asymptomatic, and 7 days post return to",
      "play; Results 'Kinetic Modeling on Actual Biomarker Data').",
      sep = " "
    )
  )

  ini({
    lka <- fixed(log(0.09))
    label("Brain-to-blood UCH-L1 absorption rate constant ka (1/h)") # Table 2 row 'UCH-L1' ka = 0.09 hr^-1 (from Table 1 Tmax = 8 h and Eq. 5)
    lkel <- fixed(log(0.0866))
    label("Blood UCH-L1 elimination rate constant ke (1/h)") # Table 2 row 'UCH-L1' ke = 0.0866 hr^-1 (from Table 1 t1/2 = 8 h and Eq. 4)
    lvc <- fixed(log(5000))
    label("Nominal blood volume of distribution Vd (mL)") # Table 2 row 'UCH-L1' Nominal Vd = 5,000 mL (Methods: approximated as total blood volume)
    lfdepot <- fixed(log(0.8))
    label("Fraction of brain-released UCH-L1 entering blood F; assumed (fraction)") # Table 2 row 'UCH-L1' F = 0.8 (stipulated; not available in literature)
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)

    # Eq. 2: dDbl/dt = F * ka * D0 * exp(-ka * t) - ke * Dbl; bolus D0 (pg)
    # enters depot at impact t = 0 with bioavailable fraction f(depot) = F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # Eq. 3: Cp = Dbl / Vd (pg/mL)
    Cc <- central / vc
  })
}
