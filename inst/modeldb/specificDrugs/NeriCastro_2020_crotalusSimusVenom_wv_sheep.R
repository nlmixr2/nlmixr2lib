NeriCastro_2020_crotalusSimusVenom_wv_sheep <- function() {
  description <- paste(
    "Preclinical (sheep). Two-compartment linear intravenous bolus",
    "pharmacokinetic model for Neotropical rattlesnake (Crotalus simus)",
    "whole venom (WV) in serum of male Katadin sheep after a single",
    "sublethal 0.02 mg/kg (mean 1.04 mg) jugular-vein bolus (Neri-Castro",
    "2020, Group 1). Parameters are the arithmetic means of individual",
    "two-compartment fits in PKSolver (n = 3 sheep); no between-animal",
    "variability or residual-error parameter is reported. Companion models",
    "from the same Group 1 sheep: NeriCastro_2020_crotalusSimusVenom_svmp_sheep",
    "(snake venom metalloproteases) and",
    "NeriCastro_2020_crotalusSimusVenom_svsp_sheep (snake venom serine",
    "proteases)."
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
      analyte = "Crotalus simus whole venom",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Crotalus simus whole venom",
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
    weight_range = "52-69 kg across all 9 sheep in G1-G3 (Section 5.2); mean implied G1 weight 52 kg (1.04 mg / 0.02 mg/kg)",
    disease_state = "healthy (experimentally envenomated with sublethal IV Crotalus simus venom)",
    dose_range = "0.02 mg/kg Crotalus simus whole venom (mean total IV bolus dose 1.04 mg in 1 mL via jugular vein; Table 2 and Table 3)",
    regions = "Mexico (IBt-UNAM; sheep from Venustiano Carranza, Puebla; pooled venom from 18 wild-caught adult Crotalus simus from Veracruz)",
    notes = paste(
      "Neri-Castro 2020 Group 1 (Table 2, Section 5.15, Section 5.19): n = 3",
      "male Katadin sheep (1A, 1B, 1C) sampled serially for 48 h (0, 0.03,",
      "0.08, 0.17, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 9, 12, 18, 24, 36,",
      "48 h; Table S3a). Serum whole venom quantified by sandwich ELISA.",
      "Two-compartment IV bolus model fitted individually per sheep in",
      "PKSolver and summarised as mean +/- SD (Table 3). Groups 2 and 3",
      "(0.15 mg/kg IM with or without thoracic duct lymph cannulation) were",
      "analysed by noncompartmental analysis only (Tables 4-6)."
    )
  )

  ini({
    # Means of the three individual two-compartment IV bolus PKSolver fits
    # (Table 3, WV column); no mixed-effects population model was fitted, so
    # no inter-individual variability (eta) terms are included.
    lcl <- log(25.73); label("Systemic clearance of whole venom (L/h)") # Table 3, WV CL1 = 25.73 +/- 13.81 L/h (mean +/- SD, n = 3)
    lvc <- log(13.14); label("Central volume of distribution of whole venom (L)") # Table 3, WV V1 = 13.14 +/- 6.65 L (mean +/- SD, n = 3)
    lq <- log(43.11); label("Intercompartmental clearance of whole venom (L/h)") # Table 3, WV CL2 = 43.11 +/- 21.83 L/h (mean +/- SD, n = 3)
    lvp <- log(25.47); label("Peripheral volume of distribution of whole venom (L)") # Table 3, WV V2 = 25.47 +/- 7.70 L (mean +/- SD, n = 3)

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
    # multiplying by 1000 gives ng/mL (serum ELISA units, Table 3 and Table S3a).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
