McLeod_1996_rhizoxin <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous rhizoxin (5-min",
    "infusion) in adults with advanced cancer (7 phase I patients and 36",
    "EORTC phase II patients with melanoma, breast, head and neck or",
    "non-small-cell lung cancer; McLeod 1996). Clearance and volume are per",
    "m^2 of body surface area. The model describes the post-distribution",
    "phase only: concentrations up to and including 5 min after the end of",
    "the infusion were censored before fitting because a two-compartment",
    "model could not be estimated reliably."
  )
  reference <- paste(
    "McLeod HL, Murray LS, Wanders J, Setanoians A, Graham MA, Pavlidis N,",
    "Heinrich B, ten Bokkel Huinink WW, Wagener DJTh, Aamdal S, Verweij J",
    "on behalf of the EORTC Early Clinical Studies (ECSG)/Pharmacology and",
    "Molecular Mechanisms (PAMM) Groups.",
    "Multicentre phase II pharmacological evaluation of rhizoxin.",
    "Br J Cancer. 1996;74(12):1944-1948. doi:10.1038/bjc.1996.657."
  )
  vignette <- "McLeod_1996_rhizoxin"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "rhizoxin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NA,
      notes = paste(
        "Table I reports clearance in L/min/m^2 and the central volume in",
        "L/m^2, so both are linear in BSA (per-m^2 value times BSA). With a",
        "dose of mg/m^2 times BSA every concentration is independent of BSA.",
        "The paper does not report the cohort's BSA distribution or the BSA",
        "formula used (unspecified)."
      ),
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_studies = 5L,
    age_range = "adults; not reported",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported (14 centres in seven European countries)",
    disease_state = paste(
      "Advanced cancer: 36 phase II patients (breast 5, head and neck 9,",
      "melanoma 11, non-small-cell lung cancer 11; Table II) plus 7 patients",
      "from the Glasgow phase I trial (Bissett 1992)."
    ),
    dose_range = paste(
      "Phase II: 1.5-2.0 mg/m^2 IV over 5 min (actual administration time",
      "1-10 min), pharmacokinetics on the first dose. Phase I doses are not",
      "restated in this paper (rhizoxin was detectable only at 2 mg/m^2 in",
      "the phase I trial)."
    ),
    regions = "Europe (UK, Netherlands, Greece, Germany, Norway and others)",
    notes = paste(
      "Blood sampled before therapy and 5, 10, 20 and 30 min after the",
      "infusion in 69 of 103 eligible phase II patients; 36 evaluable for PK.",
      "HPLC-UV assay, limit of detection 1 ng/mL. NONMEM fit (version not",
      "stated) of a one-compartment model to the concentrations measured",
      "more than 5 min after the end of the infusion (Results)."
    )
  )

  ini({
    lcl <- log(7.6); label("Clearance per m^2 BSA (L/min/m^2)") # Table I, row 'Clearance (l min-1 m-2)' = 7.6 (SE 0.93)
    lvc <- log(128.0); label("Central volume per m^2 BSA (L/m^2)") # Table I, row 'Volume of central compartment (l m-2)' = 128.0 (SE 41.4)

    etalcl ~ 0.375 # Table I, row 'omega2 clearance (% CV)' = 0.375 (61%), exponential IIV
    etalvc ~ 0.395 # Table I, row 'omega2 volume (% CV)' = 0.395 (63%), exponential IIV

    propSd <- 0.18166; label("Proportional residual error (fraction)") # Table I, row 'sigma1^2 (% CV)' = 0.033 (18%); sqrt(0.033) = 0.1817
    addSd <- 0.62769; label("Additive residual error (ng/mL)") # Table I, row 'sigma2^2 (ng ml-1)' = 0.394; sqrt(0.394) = 0.6277
  })

  model({
    cl <- exp(lcl + etalcl) * BSA
    vc <- exp(lvc + etalvc) * BSA

    kel <- cl / vc

    d / dt(central) <- -kel * central

    # dose in mg and vc in L give mg/L; x 1000 converts to ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
