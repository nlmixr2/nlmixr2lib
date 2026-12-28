Eydelman_2026_cannabidiol_intranasal_rat <- function() {
  description <- paste(
    "Preclinical (rat). Nose-to-brain PK model for intranasal cannabidiol (CBD)",
    "delivered in starch-based nanoparticles: a single nasal depot is absorbed by",
    "two parallel first-order routes, one into the systemic central compartment",
    "(ka) and one directly into a brain compartment (ka_brain), which also exchange",
    "bidirectionally (k_central_brain / k_brain_central); elimination is from the",
    "central compartment only (kel), with no loss from the brain. Plasma",
    "concentration (Cc = central / V1) is the fitted output. Identified by naive",
    "averaging of destructive single-timepoint mean plasma concentrations with",
    "PKSolver compartmental analysis; the central disposition constants kel and V1",
    "were carried from the companion intravenous fit (Eydelman 2026 Table 2,",
    "'IN Plasma' column).",
    sep = " "
  )
  reference <- paste(
    "Eydelman I, Ben-Shabat S, Sintov AC. Pharmacokinetic Modeling of the",
    "'Nose-to-Brain' Pathway as Demonstrated by Intranasal Administration of",
    "Cannabidiol-Loaded Nanoparticles. Pharmaceuticals (Basel). 2026;19(3):456.",
    "doi:10.3390/ph19030456",
    sep = " "
  )
  vignette <- "Eydelman_2026_cannabidiol"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "cannabidiol", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cannabidiol", units = "ng", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "cannabidiol", units = "ng", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "not reported",
    weight_range = "250-300 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "single intranasal dose of 100 ug CBD (0.39 +/- 0.04 mg/kg), 20 uL/nostril x 2",
    regions = "Israel",
    notes = paste(
      "Destructive design: each animal provides a single plasma (and brain)",
      "timepoint, 6-12 animals per timepoint per route (Section 2). The CBD was",
      "loaded in 5% divanillin-crosslinked starch nanoparticles (CBD-SNPs; mean",
      "size 241 nm). Parameters are a naive-pooled PKSolver compartmental fit to",
      "the per-timepoint MEAN plasma concentrations; no between-animal variability",
      "or residual-error magnitude is reported, so the model is a typical-value",
      "model (propSd fixed at 0). The companion intravenous arm (same 100 ug dose)",
      "supplied V1 and the elimination rate constant kel used here."
    )
  )

  ini({
    # Eydelman 2026 Table 2, 'IN Plasma' column (naive-pooled PKSolver fit).
    # All rate constants are 1/min; amounts in ng (dose 100 ug = 100000 ng),
    # V1 in mL, so Cc is in ng/mL (matching Figure 3).
    lfdepot <- log(0.479); label("Intranasal bioavailability, fraction of dose absorbed into the body, F (fraction)") # Table 2 IN 'F' 47.9% (plasma AUCin/AUCiv)
    lka <- log(0.0489); label("First-order absorption rate constant from the nasal depot into central, paper Ka1 (1/min)") # Table 2 IN 'Ka1' 0.0489 (44% of F*D)
    lka_brain <- log(0.0623); label("First-order direct nose-to-brain absorption rate constant from the nasal depot into brain, paper Ka2 (1/min)") # Table 2 IN 'Ka2' 0.0623 (56% of F*D); text prints 0.623 but Ka1 + Ka2 = Ka = 0.1112 pins 0.0623
    lk_central_brain <- log(0.0697); label("Central-to-brain distribution rate constant, paper K12(IN) (1/min)") # Table 2 IN 'K12(IN)' 0.0697
    lk_brain_central <- log(0.0107); label("Brain-to-central distribution rate constant, paper K21(IN) (1/min)") # Table 2 IN 'K21(IN)' 0.0107
    lkel <- fixed(log(0.0275)); label("Elimination rate constant from central, paper K10, from the intravenous fit (1/min)") # Table 2 IV 'K10' 0.0275 (derived from IV data, applied to the IN model; Section 2)
    lvc <- fixed(log(276)); label("Central volume of distribution, paper V1, from the intravenous fit (mL)") # Table 2 IV 'V1' 276 mL (IV-derived; no IN value reported)

    # No residual-error magnitude is reported (PKSolver fit to mean data).
    propSd <- fixed(0); label("Proportional residual error on plasma concentration; 0 -- not reported in the source (fraction)") # Section 3.10: compartmental analysis of mean data; no residual error reported
  })
  model({
    fdepot <- exp(lfdepot)
    ka <- exp(lka)
    ka_brain <- exp(lka_brain)
    k_central_brain <- exp(lk_central_brain)
    k_brain_central <- exp(lk_brain_central)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # Figure 1 / Equations 1, 5, 9: one nasal depot (XDose = F*Dose) absorbed in
    # parallel into central (ka) and brain (ka_brain); central and brain exchange
    # bidirectionally; elimination from central only (no brain elimination).
    d/dt(depot) <- -(ka + ka_brain) * depot
    d/dt(central) <- ka * depot + k_brain_central * brain - (kel + k_central_brain) * central
    d/dt(brain) <- ka_brain * depot + k_central_brain * central - k_brain_central * brain
    f(depot) <- fdepot

    # Plasma concentration is the fitted output (Figure 3). The brain amount is a
    # structural output: its disposition constants are identified from the plasma
    # profile, not fitted to the measured brain-tissue data (Figure 4), so it is
    # exposed as an amount rather than as a validated brain concentration.
    Cc <- central / vc
    Abrain <- brain
    Cc ~ prop(propSd)
  })
}
