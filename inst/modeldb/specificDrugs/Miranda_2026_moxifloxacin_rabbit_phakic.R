Miranda_2026_moxifloxacin_rabbit_phakic <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White). One-compartment population PK",
    "model for moxifloxacin (as the hydrochloride) in the aqueous humour of",
    "PHAKIC (non-operated) eyes after intracameral placement of a",
    "biodegradable PLGA implant containing 1 mg moxifloxacin hydrochloride",
    "and 0.20 mg dexamethasone. First-order input from the implant (depot)",
    "into a central aqueous-humour compartment with linear clearance; no lag",
    "time. Between-eye variability on the transfer rate and the volume;",
    "constant (additive) residual error. Fitted with non-detectable samples",
    "as left-censored observations. Fitted separately from the aphakic-eye",
    "model of the same paper (Miranda_2026_moxifloxacin_rabbit_aphakic)."
  )
  reference <- paste(
    "Miranda P, Juarez-Ruiz L, Manlla L, Castro A, Palma SD, Mombru AW,",
    "Pardo H, Tartara LI. Exploratory Preclinical Evaluation and Model-Based",
    "Pharmacokinetics of a Dual-Drug Biodegradable Intracameral Implant in",
    "Rabbits. Pharmaceutics. 2026;18(11):1439.",
    "doi:10.3390/pharmaceutics18111439. PMCID: PMC13807777."
  )
  vignette <- "Miranda_2026_intracameral_implant_rabbit"
  # Dose and concentrations are both expressed as moxifloxacin hydrochloride:
  # the implant holds 1 mg MOX HCl (dataset AMOUNT = 1000) and the assay was
  # calibrated against a MOX HCl reference solution (Section 2.8).
  units <- list(time = "day", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "moxifloxacin", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "moxifloxacin", units = "ug", specimen = "aqueous humour", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_range = "2.50-3.00 kg (whole study)",
    sex_female_pct = 100,
    disease_state = "Phakic eyes: healthy, non-operated study eye receiving the implant in the anterior chamber",
    dose_range = paste(
      "One intracameral biodegradable implant per study eye (nominal 1 mg",
      "moxifloxacin hydrochloride and 0.20 mg dexamethasone in a 2 mg PLGA",
      "matrix)"
    ),
    regions = "Facultad de Ciencias Medicas, Universidad Nacional de Cordoba, Argentina",
    notes = paste(
      "One study eye per rabbit; four eyes in the phakic cohort (Section 2.7,",
      "Table 1). Serial aqueous-humour samples on days 1, 2, 3, 7, 10, 14, 17",
      "and 24. From day 7 every sample had no detectable moxifloxacin and was",
      "entered as left-censored at a sample-specific limit of",
      "0.05 ug/mL x 200 / (sample volume in uL), 0.20-1.00 ug/mL (Sections 2.9",
      "and 3.6). Fitted in Monolix 2024 separately per drug and ocular",
      "condition; the dataset is the supplementary file 'MOX healthy.txt'."
    )
  )

  ini({
    # Table 4, 'Phakic Eyes + BII' column. Monolix log-normal parameters;
    # the omega values are standard deviations of the log-scale random
    # effects, so the variances below are omega^2.
    lka <- log(2.19); label("Effective first-order transfer rate from the implant into the aqueous humour (1/day)") # Table 4 'ka (days-1)' = 2.19 (RSE 47.40%)
    lcl <- log(20.73); label("Apparent clearance from the aqueous-humour compartment (mL/day)") # Table 4 'CL (mL/day)' = 20.73 (RSE 1.05%)
    lvc <- log(29.16); label("Apparent aqueous-humour volume VD (mL)") # Table 4 'VD (mL)' = 29.16 (RSE 13.10%)

    etalka ~ 0.5184 # Table 4 'omega ka' = 0.72 (RSE 43%), variance 0.72^2
    etalvc ~ 0.0441 # Table 4 'omega VD' = 0.21 (RSE 56.60%), variance 0.21^2

    addSd <- 0.16; label("Constant (additive) residual error (ug/mL)") # Table 4 'Residual error' Constant: 0.16 (RSE 17.70%)
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
