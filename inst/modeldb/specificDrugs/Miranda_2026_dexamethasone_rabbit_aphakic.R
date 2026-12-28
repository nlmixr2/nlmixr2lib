Miranda_2026_dexamethasone_rabbit_aphakic <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White). Two-compartment population PK",
    "model for dexamethasone in the aqueous humour of APHAKIC eyes",
    "(phacoemulsification) after intracameral placement of a biodegradable",
    "PLGA implant containing 0.20 mg dexamethasone and 1 mg moxifloxacin",
    "hydrochloride. First-order input from the implant (depot) into a central",
    "aqueous-humour compartment with linear clearance and one peripheral",
    "compartment; no lag time. Between-eye variability on the central volume",
    "and the intercompartmental clearance; proportional residual error. The",
    "volumes and clearances are apparent model parameters, not anatomical",
    "ocular spaces; clearance is estimated as practically zero. Fitted",
    "separately from the phakic-eye model of the same paper",
    "(Miranda_2026_dexamethasone_rabbit_phakic)."
  )
  reference <- paste(
    "Miranda P, Juarez-Ruiz L, Manlla L, Castro A, Palma SD, Mombru AW,",
    "Pardo H, Tartara LI. Exploratory Preclinical Evaluation and Model-Based",
    "Pharmacokinetics of a Dual-Drug Biodegradable Intracameral Implant in",
    "Rabbits. Pharmaceutics. 2026;18(11):1439.",
    "doi:10.3390/pharmaceutics18111439. PMCID: PMC13807777."
  )
  vignette <- "Miranda_2026_intracameral_implant_rabbit"
  units <- list(time = "day", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "dexamethasone", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dexamethasone", units = "ug", specimen = "aqueous humour", verified = TRUE),
    peripheral1 = list(analyte = "dexamethasone", units = "ug", specimen = "not applicable", verified = TRUE)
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
      "One intracameral biodegradable implant per study eye (nominal 0.20 mg",
      "dexamethasone and 1 mg moxifloxacin hydrochloride in a 2 mg PLGA",
      "matrix)"
    ),
    regions = "Facultad de Ciencias Medicas, Universidad Nacional de Cordoba, Argentina",
    notes = paste(
      "One study eye per rabbit; four eyes in the aphakic cohort (Section 2.7,",
      "Table 1). Serial aqueous-humour samples by anterior-chamber",
      "paracentesis on days 1, 2, 3, 7, 10, 14, 17 and 24; samples that could",
      "not be collected were treated as missing. Dexamethasone concentrations",
      "between the LOD and LOQ were kept as continuous observations. Fitted",
      "in Monolix 2024 separately per drug and ocular condition (Section 2.9);",
      "the dataset is the supplementary file 'DEX cataracts.txt'."
    )
  )

  ini({
    # Table 3, 'Aphakic Eyes + BII' column. Monolix log-normal parameters;
    # the omega values are standard deviations of the log-scale random
    # effects, so the variances below are omega^2.
    lka <- log(2.27); label("Effective first-order transfer rate from the implant into the aqueous humour (1/day)") # Table 3 'ka (days-1)' = 2.27 (RSE 69.3%)
    lcl <- log(4e-6); label("Apparent clearance from the aqueous-humour compartment (mL/day)") # Table 3 'CL (mL/day)' = 4 x 10^-6 (RSE not estimable)
    lvc <- log(66.17); label("Apparent central (aqueous-humour) volume VD1 (mL)") # Table 3 'VD1 (mL)' = 66.17 (RSE 15.4%)
    lq <- log(9.02); label("Apparent intercompartmental clearance (mL/day)") # Table 3 'Q (mL/day)' = 9.02 (RSE 12.5%)
    lvp <- log(446.48); label("Apparent peripheral volume VD2 (mL)") # Table 3 'VD2 (mL)' = 446.48 (RSE 17.4%)

    etalvc ~ 0.0784 # Table 3 'omega VD1' = 0.28 (RSE 48.9%), variance 0.28^2
    etalq ~ 0.0225 # Table 3 'omega Q' = 0.15 (RSE 53.9%), variance 0.15^2

    propSd <- 0.19; label("Proportional residual error (fraction)") # Table 3 'Residual error' Proportional: 0.19 (RSE 15.5%)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
