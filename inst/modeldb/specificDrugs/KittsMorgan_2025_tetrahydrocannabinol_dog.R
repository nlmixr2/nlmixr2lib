KittsMorgan_2025_tetrahydrocannabinol_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment intravenous bolus",
    "pharmacokinetic model for serum (-)-trans-delta-9-tetrahydrocannabinol",
    "(delta-9-THC) in six adult intact beagle dogs given a single IV bolus of",
    "a full-spectrum CBD-dominant hemp extract in MCT oil diluted in 70%",
    "ethanol, delivering 2.2 mg/kg cannabidiol and 54 ug/kg delta-9-THC",
    "(Kitts-Morgan 2025, Phase 1). Table 2 reports the medians of six",
    "individual two-compartment fits; the packaged parameters are the Table 2",
    "medians of CL, V (central), CL2 and V2, which reproduce the printed",
    "median AUC0-inf (102 ng h/mL), C0 (51.4 ng/mL) and terminal half-life",
    "(169 min). The paper fitted a compartmental model only to the delta-9-THC",
    "IV data; cannabidiol, the delta-9-THC oral arm and all oxidative",
    "metabolites were analysed non-compartmentally, so no model is packaged",
    "for them. Volumes and clearances are per kg body weight, so the dose is",
    "given in ug/kg and central/vc is ug/L = ng/mL. The two-stage analysis",
    "estimated no between-animal variability and no residual-error model, so",
    "no etas are carried and propSd is held at 0.",
    sep = " "
  )
  reference <- paste(
    "Kitts-Morgan SE, Sams RA, Muir WW.",
    "Pharmacokinetics of cannabidiol, (-)-trans-delta-9-tetrahydrocannabinol,",
    "and their oxidative metabolites after intravenous and oral administration",
    "of a cannabidiol-dominant full-spectrum hemp product to beagle dogs.",
    "Front Vet Sci. 2025;12:1556975.",
    "doi:10.3389/fvets.2025.1556975. PMID: 40264990. PMCID: PMC12013723.",
    sep = " "
  )
  vignette <- "KittsMorgan_2025_tetrahydrocannabinol_dog"

  # Table 2 reports rate constants in 1/min and half-lives in min, so time is
  # carried in minutes. Volumes are converted from the printed mL/kg to L/kg
  # and clearances from mL/min/kg to L/min/kg so that a dose in ug/kg over a
  # volume in L/kg gives ug/L = ng/mL, the unit of the serum assay.
  units <- list(time = "min", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "delta-9-tetrahydrocannabinol",
      units = "ug/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "delta-9-tetrahydrocannabinol",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "dog (beagle)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "1-2 years",
    weight_range = "7.5-11.2 kg (mean 10.7 kg)",
    sex_female_pct = 100 * 2 / 6,
    disease_state = "Healthy purpose-bred intact beagle dogs",
    dose_range = paste(
      "Single intravenous bolus into a non-catheterised cephalic vein of the",
      "full-spectrum hemp extract dissolved in 70% ethanol and filtered",
      "through a 0.22 um nylon filter, delivering cannabidiol 2.2 mg/kg and",
      "delta-9-tetrahydrocannabinol 54 ug/kg (Phase 1)",
      sep = " "
    ),
    regions = "United States (East Tennessee Research Center)",
    notes = paste(
      "Six purpose-bred intact beagle dogs (4 males, 2 females) received the",
      "test article intravenously (Phase 1), orally once (Phase 2) and orally",
      "every 12 h for 21 days (Phase 3), with 7-day washouts between phases.",
      "After the IV dose, serum was collected at 0, 5, 15, 30 and 45 min and",
      "1, 2, 4, 8 and 12 h, with a further sample at 24 h, and assayed for",
      "cannabidiol, 7-OH-CBD, 7-COOH-CBD, delta-9-THC, 11-OH-THC and",
      "11-nor-9-COOH-THC by validated LC-MS/MS (LOQ 0.2 ng/mL for every",
      "analyte, linear 0.2-100 ng/mL). The test article assayed at",
      "cannabidiol 100 mg/mL and delta-9-THC 1.53 mg/mL; see the validation",
      "article for the resulting disagreement with the stated 54 ug/kg",
      "delta-9-THC dose.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 2, block 'Single IV dose of delta-9-THC in test
    # article diluted in ethanol'. Each value is the median of six individual
    # two-compartment fits of the IV bolus data, not a population estimate.
    #
    # Table 2 also prints the macro-constants (A, Alpha, B, Beta) and the
    # micro-constants (k10, k12, k21) of the same fits. Because every row is a
    # median taken separately across the six dogs, the three parameterisations
    # are not exactly interconvertible. The CL / V / CL2 / V2 set used here is
    # the one that reproduces the other printed medians: it gives
    # AUC0-inf = Dose/CL = 54 / 0.00885 = 6,102 ng min/mL = 102 ng h/mL
    # (printed 102), C0 = Dose/vc = 54 / 1.052 = 51.3 ng/mL (printed 51.4),
    # a terminal half-life of 170 min (printed 169; Discussion 170) and a
    # distribution half-life of 18.5 min (printed 17.4). Substituting the
    # printed median micro-constants instead would give AUC0-inf = 95 ng h/mL.
    # ------------------------------------------------------------------------
    lcl <- log(0.00885)
    label("Total clearance (L/min/kg)")
    # Table 2, row 'CL' = 8.85 (6.88-14.38) mL/min/kg = 0.00885 L/min/kg

    lvc <- log(1.052)
    label("Central volume of distribution (L/kg)")
    # Table 2, row 'V' = 1,052 (768-1,209) mL/kg = 1.052 L/kg; the Abbreviations list defines V as the volume of the central compartment

    lq <- log(0.0157)
    label("Inter-compartmental clearance (L/min/kg)")
    # Table 2, row 'CL2' = 15.7 (0.8132-40.0) mL/min/kg = 0.0157 L/min/kg

    lvp <- log(0.867)
    label("Peripheral volume of distribution (L/kg)")
    # Table 2, row 'V2' = 867 (488-1,197) mL/kg = 0.867 L/kg

    # ------------------------------------------------------------------------
    # Residual error. The individual curve fits are summarised by median and
    # range only; no residual-error model or magnitude is reported, so the
    # proportional SD is held at 0 for deterministic typical-value simulation.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
    # Kitts-Morgan 2025 Methods section 2.8 and Table 2: no residual-error model reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous bolus into central (Table 2, two-compartment model)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over L/kg gives ug/L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
