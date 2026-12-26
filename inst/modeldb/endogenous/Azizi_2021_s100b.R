Azizi_2021_s100b <- function() {
  description <- paste(
    "One-compartment kinetic model for blood S100B protein biomarker levels",
    "after mild traumatic brain injury (concussion) in humans (Azizi 2021).",
    "Analogy to first-order oral absorption: instantaneous release of",
    "biomarker D0 (pg) into brain interstitial fluid (depot) at impact t = 0",
    "enters the blood compartment (central, nominal total blood volume",
    "Vd = 5,000 mL) with fraction F = 0.8 and first-order absorption rate",
    "constant ka = 0.5 1/h, and is eliminated first-order with rate constant",
    "ke = 0.462 1/h. Deterministic literature-parameterized model (no",
    "estimated IIV or residual error); models post-concussion elevation above",
    "baseline (baseline S100B is 45-80 pg/mL in Table 1). Nominal Figure 3",
    "input is a bolus amt = 400,000 pg into depot at t = 0.",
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
      analyte = "S100B",
      units = "pg",
      specimen = "brain ISF",
      verified = TRUE
    ),
    central = list(
      analyte = "S100B",
      units = "pg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 9L,
    disease_state = "Mild traumatic brain injury (concussion)",
    dose_range = "Endogenous release bolus D0 into brain ISF at impact t = 0 (nominal D0 = 400,000 pg in Table 2 and Figure 3)",
    notes = paste(
      "Parameters ka and ke were derived from literature mid-range estimates",
      "of t1/2 (1.5 h) and Tmax (2 h) across 9 cited studies (Table 1, refs",
      "8-16); normal plasma S100B level is 45-80 pg/mL (Table 1). S100B was",
      "not included in the NCAA-CARE concussion validation dataset (which",
      "measured GFAP, tau, NF-L, and UCH-L1). The authors note that S100B has",
      "extra-cerebral sources and may undergo redistribution prior to renal",
      "elimination, so a one-compartment assumption is approximate.",
      sep = " "
    )
  )

  ini({
    lka <- fixed(log(0.5))
    label("Brain-to-blood S100B absorption rate constant ka (1/h)") # Table 2 row 'S100B' ka = 0.5 hr^-1 (from Table 1 Tmax = 2 h and Eq. 5)
    lkel <- fixed(log(0.462))
    label("Blood S100B elimination rate constant ke (1/h)") # Table 2 row 'S100B' ke = 0.462 hr^-1 (from Table 1 t1/2 = 1.5 h and Eq. 4)
    lvc <- fixed(log(5000))
    label("Nominal blood volume of distribution Vd (mL)") # Table 2 row 'S100B' Nominal Vd = 5,000 mL (Methods: approximated as total blood volume)
    lfdepot <- fixed(log(0.8))
    label("Fraction of brain-released S100B entering blood F; assumed (fraction)") # Table 2 row 'S100B' F = 0.8 (stipulated; not available in literature)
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
