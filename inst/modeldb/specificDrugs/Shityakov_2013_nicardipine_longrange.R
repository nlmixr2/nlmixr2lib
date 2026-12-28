Shityakov_2013_nicardipine_longrange <- function() {
  description <- "Preclinical (rabbit). Illustrative simulation model, not fitted to data: Shityakov 2013 long-range two-compartment (GI tract -> plasma) linear-ODE model for oral nicardipine, with repeated dissolution-scaled dosing pulses. The first-order GI and plasma rate constants are set from half-lives (defaults are nicardipine alone; the hydroxypropyl-beta-cyclodextrin and triacetyl-beta-cyclodextrin complexes are reproduced by overriding ka and kel, see vignette)."
  reference <- "Shityakov S, Forster C. Pharmacokinetic delivery and metabolizing rate of nicardipine incorporated in hydrophilic and hydrophobic cyclodextrins using two-compartment mathematical model. ScientificWorldJournal. 2013;2013:131358. doi:10.1155/2013/131358"
  vignette <- "Shityakov_2013_nicardipine_cyclodextrin"
  units <- list(
    time = "h",
    dosing = "ng/mL",
    concentration = "ng/mL"
  )
  covariateData <- list()
  compartmentData <- list(
    depot = list(
      analyte = "nicardipine",
      units = "ng/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nicardipine",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )
  population <- list(
    species = "rabbit",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = "Repeated 0.5 h dissolution-scaled input pulses into the GI compartment: height 2 (signum pulse) / Fold, Fold = 12 for nicardipine and nicardipine/HPbetaCD, 32 for nicardipine/TAbetaCD; period 6 h for nicardipine, 24 h for the complexes (Shityakov 2013 Algorithm 1 / Figure 5 Maple code).",
    notes = "No data were fitted. The half-lives are the experimental values from the oral cyclodextrin-formulation bioavailability study of Marques Fernandes et al. 2003 (J Control Release 88:127-134; n = 6 rabbits) for the plasma phase, and author-chosen values for the GI phase, typed into the Maple code of Shityakov 2013 (Algorithm 1). Concentrations are nominal: Eq (1) states the dosage D(t) in ug/mL while Results reports the predicted peaks in ng/mL; the model is unit-agnostic and reproduces the reported peak magnitudes directly."
  )
  ini({
    lka <- fixed(log(2 * log(2)))
    label("GI-to-plasma first-order rate constant k_GI (1/h)") # Shityakov 2013 Algorithm 1 'variable1' = 2ln(2) for nicardipine; Results: GI t1/2 = 30 min
    lkel <- fixed(log(log(2) / 1.6))
    label("Plasma elimination (metabolism) rate constant k_Plasma (1/h)") # Shityakov 2013 Algorithm 1 'variable2' = ln(2)/1.6 for nicardipine; Results: plasma t1/2 = 1.6 h (Fernandes 2003)
  })
  model({
    ka <- exp(lka)
    kel <- exp(lkel)

    # Shityakov 2013 Eq (1): dx/dt = D(t)*DR - x / t1/2_GI (GI compartment x).
    # Shityakov 2013 Eq (2): dy/dt = x / t1/2_GI - y / t1/2_plasma (plasma compartment y).
    # Algorithm 1 enters the "t1/2" divisors as first-order rate constants
    # (a = variable1 = ka, b = variable2 = kel), so the as-run system is linear
    # first-order. The dissolution-scaled forcing D(t)*DR is supplied as repeated
    # zero-order dosing records into depot (the event table in the vignette). The
    # states x (depot) and y (central) are concentrations, so no volume term enters.
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    Cc <- central
  })
}
