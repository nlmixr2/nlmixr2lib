NeriCastro_2020_crotalusSimusVenom_svsp_sheep <- function() {
  description <- paste(
    "Preclinical (sheep). Two-compartment linear intravenous bolus",
    "pharmacokinetic model for Neotropical rattlesnake (Crotalus simus)",
    "snake venom serine proteases (SVSPs) in serum of male Katadin sheep",
    "after a single sublethal 0.02 mg/kg IV bolus of whole venom (mean",
    "SVSP dose 0.38 mg, 36.6% of whole venom by ELISA; Neri-Castro 2020,",
    "Group 1). Parameters are the arithmetic means of individual",
    "two-compartment fits in PKSolver (n = 3 sheep); no between-animal",
    "variability or residual-error parameter is reported. Companion models",
    "from the same Group 1 sheep: NeriCastro_2020_crotalusSimusVenom_wv_sheep",
    "(whole venom) and NeriCastro_2020_crotalusSimusVenom_svmp_sheep",
    "(snake venom metalloproteases)."
  )
  reference <- paste(
    "Neri-Castro E, Benard-Valle M, Paniagua D, Boyer LV, Possani LD,",
    "Lopez-Casillas F, Olvera A, Romero C, Zamudio F, Alagon A.",
    "Neotropical Rattlesnake (Crotalus simus) Venom Pharmacokinetics in",
    "Lymph and Blood Using an Ovine Model. Toxins (Basel).",
    "2020;12(7):455. doi:10.3390/toxins12070455"
  )
  vignette <- "NeriCastro_2020_crotalusSimusVenom_sheep"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "Crotalus simus snake venom serine proteases (SVSPs)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Crotalus simus snake venom serine proteases (SVSPs)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "sheep (Katadin)",
    n_subjects = 3L,
    n_studies = 1L,
    sex_female_pct = 0,
    weight_range = "52-69 kg across all 9 sheep in G1-G3 (Section 5.2); mean implied G1 weight 52 kg (1.04 mg WV / 0.02 mg/kg)",
    disease_state = "healthy (experimentally envenomated with sublethal IV Crotalus simus venom)",
    dose_range = "0.02 mg/kg Crotalus simus whole venom containing 36.6% SVSPs by ELISA (mean SVSP IV bolus dose 0.38 mg; Section 5.19 and Table 3)",
    regions = "Mexico (IBt-UNAM; sheep from Venustiano Carranza, Puebla; pooled venom from 18 wild-caught adult Crotalus simus from Veracruz)",
    notes = paste(
      "Neri-Castro 2020 Group 1 (Table 2, Section 5.15, Section 5.19): n = 3",
      "male Katadin sheep (1A, 1B, 1C) sampled serially for 48 h (Table S3c).",
      "Serum SVSPs quantified by affinity-purified specific sandwich ELISA",
      "without cross-recognition of SVMPs or PLA2. Two-compartment IV bolus",
      "model fitted individually per sheep in PKSolver and summarised as",
      "mean +/- SD (Table 3). Groups 2 and 3 (0.15 mg/kg IM with or without",
      "thoracic duct lymph cannulation) were analysed by noncompartmental",
      "analysis only (Tables 4-6)."
    )
  )

  ini({
    # Means of the three individual two-compartment IV bolus PKSolver fits
    # (Table 3, SVSP column); no mixed-effects population model was fitted, so
    # no inter-individual variability (eta) terms are included.
    lcl <- log(11.24); label("Systemic clearance of SVSPs (L/h)") # Table 3, SVSP CL1 = 11.24 +/- 3.68 L/h (mean +/- SD, n = 3)
    lvc <- log(13.77); label("Central volume of distribution of SVSPs (L)") # Table 3, SVSP V1 = 13.77 +/- 2.93 L (mean +/- SD, n = 3)
    lq <- log(10.10); label("Intercompartmental clearance of SVSPs (L/h)") # Table 3, SVSP CL2 = 10.10 +/- 9.96 L/h (mean +/- SD, n = 3)
    lvp <- log(16.67); label("Peripheral volume of distribution of SVSPs (L)") # Table 3, SVSP V2 = 16.67 +/- 11.93 L (mean +/- SD, n = 3)

    # Not reported: individual PKSolver fits report no residual-error parameter.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Section 5.19: individual PKSolver fits; no residual-error parameter reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose is in mg and vc in L, so central / vc is mg/L (= ug/mL);
    # multiplying by 1000 gives ng/mL (serum ELISA units, Table 3 and Table S3c).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
