Miranda_2026_moxifloxacin_rabbit_aphakic <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White). One-compartment population PK",
    "model for moxifloxacin (as the hydrochloride) in the aqueous humour of",
    "APHAKIC eyes (phacoemulsification) after intracameral placement of a",
    "biodegradable PLGA implant containing 1 mg moxifloxacin hydrochloride",
    "and 0.20 mg dexamethasone. First-order input from the implant (depot)",
    "into a central aqueous-humour compartment with linear clearance; no lag",
    "time. Between-eye variability on clearance; proportional residual error.",
    "Fitted with non-detectable samples as left-censored observations.",
    "Fitted separately from the phakic-eye model of the same paper",
    "(Miranda_2026_moxifloxacin_rabbit_phakic)."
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
    disease_state = paste(
      "Aphakic eyes: the study eye underwent phacoemulsification (lens",
      "removal, no intraocular lens) and received the implant in the",
      "anterior chamber"
    ),
    dose_range = paste(
      "One intracameral biodegradable implant per study eye (nominal 1 mg",
      "moxifloxacin hydrochloride and 0.20 mg dexamethasone in a 2 mg PLGA",
      "matrix)"
    ),
    regions = "Facultad de Ciencias Medicas, Universidad Nacional de Cordoba, Argentina",
    notes = paste(
      "One study eye per rabbit; four eyes in the aphakic cohort (Section 2.7,",
      "Table 1). Serial aqueous-humour samples on days 1, 2, 3, 7, 10, 14, 17",
      "and 24. From day 7 most samples had no detectable moxifloxacin and were",
      "entered as left-censored at a sample-specific limit of",
      "0.05 ug/mL x 200 / (sample volume in uL), 0.20-1.00 ug/mL (Sections 2.9",
      "and 3.6). Fitted in Monolix 2024 separately per drug and ocular",
      "condition; the dataset is the supplementary file 'MOX cataracts.txt'."
    )
  )

  ini({
    # Table 4, 'Aphakic Eyes + BII' column. Monolix log-normal parameters;
    # the omega value is the standard deviation of the log-scale random
    # effect, so the variance below is omega^2.
    lka <- log(1.29); label("Effective first-order transfer rate from the implant into the aqueous humour (1/day)") # Table 4 'ka (days-1)' = 1.29 (RSE 55.80%)
    lcl <- log(31.63); label("Apparent clearance from the aqueous-humour compartment (mL/day)") # Table 4 'CL (mL/day)' = 31.63 (RSE 20.10%)
    lvc <- log(43.61); label("Apparent aqueous-humour volume VD (mL)") # Table 4 'VD (mL)' = 43.61 (RSE 29.10%)

    etalcl ~ 0.1089 # Table 4 'omega CL' = 0.33 (RSE 33.85%), variance 0.33^2

    propSd <- 0.44; label("Proportional residual error (fraction)") # Table 4 'Residual error' Proportional: 0.44 (RSE 18.70%)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
