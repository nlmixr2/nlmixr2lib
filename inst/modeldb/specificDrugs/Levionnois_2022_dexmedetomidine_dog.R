Levionnois_2022_dexmedetomidine_dog <- function() {
  description <- paste(
    "Preclinical (dog). Two-compartment population PK model with linear",
    "elimination for intravenous dexmedetomidine in healthy Beagle dogs given",
    "0.01 mg/kg dexmedetomidine as the pure enantiomer or as part of 0.02 mg/kg",
    "racemic medetomidine, in a crossover design (Levionnois 2022).",
    "Clearances and volumes are per kilogram of body weight; body weight only",
    "converts them to absolute values. Exponential inter-individual",
    "variability on clearance, central volume and peripheral volume; combined",
    "additive and proportional residual error. Formulation (pure enantiomer vs",
    "racemate), occasion and intramuscular atipamezole at 45 min were tested",
    "and had no effect."
  )
  reference <- paste(
    "Levionnois OL, Barbarossa A, Bardhi A, Siegenthaler J, Forss Pleyers T,",
    "Guidi M, Spadavecchia C, Raillard M. Enantiospecific pharmacokinetics of",
    "intravenous dexmedetomidine in beagles. J Vet Pharmacol Ther.",
    "2022;45(4):366-372. doi:10.1111/jvp.13063"
  )
  vignette <- "Levionnois_2022_dexmedetomidine_dog"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to convert the per-kilogram volumes and clearances to absolute",
        "values, so that a dose in ug gives a concentration in ng/mL. The model was",
        "fitted with every dog dosed with '10'000 ng over 1 minute' (Appendix S1,",
        "Non compartmental analysis), i.e. the 0.01 mg/kg dexmedetomidine dose",
        "normalised to 1 kg, so the estimates are per kilogram (Table 2 prints",
        "them as L/kg and L/h/kg). Body weight was not tested as a covariate and",
        "the dogs' weights are not reported in the paper."
      ),
      source_name = "body weight (dose normalisation)"
    )
  )

  covariatesDataExcluded <- list(
    FORM_MEDETOMIDINE_RACEMIC = list(
      description = "Racemic-formulation indicator (1 = dexmedetomidine given as part of racemic medetomidine 0.02 mg/kg, 0 = pure dexmedetomidine 0.01 mg/kg)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure dexmedetomidine)",
      notes = paste(
        "'Group' effect, coded 1 or 2 in the paper, tested on Cl1, V1 and V2 and",
        "not retained (p = 0.58, 0.68, 0.54; Appendix S1, Between Occasion",
        "Variability and covariate analyses)."
      ),
      source_name = "group (dexmedetomidine vs medetomidine)"
    ),
    OCC = list(
      description = "Occasion (first or second crossover session)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (first session)",
      notes = paste(
        "'Occurence' effect tested on Cl1, V1 and V2 and not retained (p = 0.49,",
        "0.57, 0.58; Appendix S1)."
      ),
      source_name = "occurence (first or second administration)"
    ),
    CONMED_ATIPAMEZOLE = list(
      description = "Intramuscular atipamezole 0.1 mg/kg at 45 min after dexmedetomidine (1 = atipamezole, 0 = saline)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (saline)",
      notes = paste(
        "Atipamezole effect tested on Cl1, V1 and V2 and not retained (p = 0.50,",
        "0.72, 0.52; Appendix S1)."
      ),
      source_name = "atipamezole (vs saline)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexmedetomidine", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "dog (Beagle)",
    n_subjects = 8L,
    n_studies = 1L,
    n_observations = "146 plasma dexmedetomidine concentrations from 16 dosing occasions (14 of 160 planned samples discarded or missing; Results)",
    sex_female_pct = 25,
    weight_range = "not reported",
    age_range = "not reported (adult purpose-bred Beagles)",
    disease_state = "healthy, unmedicated, intact purpose-bred Beagles (body condition score 5-6 of 9)",
    dose_range = paste(
      "dexmedetomidine 0.01 mg/kg IV (Dexdomitor) or racemic medetomidine",
      "0.02 mg/kg IV (Domitor; 0.01 mg/kg dexmedetomidine) diluted to 2 mL and",
      "given over 60 s, crossover with a 10-14 day wash-out; atipamezole",
      "0.1 mg/kg or saline IM at 45 min"
    ),
    regions = "Switzerland (Vetsuisse Faculty, University of Bern)",
    notes = paste(
      "Randomised crossover in 8 dogs (2 female, 6 male; Table 1). Venous",
      "samples at 2, 4, 8, 16, 30, 60, 80, 90 and 120 min after the start of",
      "the injection; chiral LC-MS/MS, LLOQ 0.1 ng/mL. Fitted in Phoenix NLME",
      "8.3 by QRPEM, with the dog as the subject and a reset between its two",
      "sessions (Appendix S1)."
    )
  )

  ini({
    # Final model estimates: Levionnois 2022 Appendix S1, final-model table
    # ('Final model' Estimate column). Phoenix reports volumes in mL and
    # clearances in mL/min for a dose of 10'000 ng, i.e. per kilogram of body
    # weight (Table 2 restates them as 1.03 L/kg, 0.41 L/kg, 1.16 L/h/kg and
    # 1.87 L/h/kg).
    lvc <- log(1032.03); label("Central volume of distribution V1 per kg body weight (mL/kg)") # Appendix S1 final-model table: tvV = 1032.03 mL (CV 5.58%)
    lvp <- log(413.26); label("Peripheral volume of distribution V2 per kg body weight (mL/kg)") # Appendix S1 final-model table: tvV2 = 413.26 mL (CV 34.97%)
    lcl <- log(19.26); label("Clearance Cl1 per kg body weight (mL/min/kg)") # Appendix S1 final-model table: tvCl = 19.26 mL/min (CV 9.15%)
    lq <- log(31.14); label("Intercompartmental clearance Cl2 per kg body weight (mL/min/kg)") # Appendix S1 final-model table: tvCl2 = 31.14 mL/min (CV 13.81%)

    # Inter-individual variability: Phoenix Omega (variance of the
    # exponential random effect), Appendix S1 final-model table, Omega column.
    etalcl ~ 0.0683 # Appendix S1 final-model table: Omega nCl = 0.0683 (CV 26.6%)
    etalvc ~ 0.0305 # Appendix S1 final-model table: Omega nV = 0.0305 (CV 17.7%)
    etalvp ~ 0.7989 # Appendix S1 final-model table: Omega nV2 = 0.7989 (CV 106.7%)

    # Residual error: Phoenix additive + multiplicative model, variance =
    # Epsilon^2 + (CMultStdev * C)^2.
    propSd <- 0.10; label("Proportional residual error (fraction)") # Appendix S1 final-model table: tvCMultStdev = 0.10 (CV 12.96%)
    addSd <- 0.10; label("Additive residual error (ng/mL)") # Appendix S1 final-model table: Epsilon = 0.10 (CV 85.42%)
  })

  model({
    # Per-kilogram volumes (mL/kg) and clearances (mL/min/kg) converted to L
    # and L/min, so a dose in ug gives a concentration in ng/mL.
    vc <- exp(lvc + etalvc) * WT / 1000
    vp <- exp(lvp + etalvp) * WT / 1000
    cl <- exp(lcl + etalcl) * WT / 1000
    q <- exp(lq) * WT / 1000

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
