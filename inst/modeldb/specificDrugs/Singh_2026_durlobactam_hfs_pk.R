Singh_2026_durlobactam_hfs_pk <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium abscessus,",
    "HFS-MAB central compartment).",
    "One-compartment PK model for durlobactam (the durlobactam component of",
    "sulbactam-durlobactam 1:1) fitted to the drug concentrations measured",
    "in the HFS-MAB central compartment (Singh 2026, Supplementary",
    "Results): clearance 6.56e-3 L/h and volume 47.71e-3 L (implied",
    "half-life about 5.0 h in the HFS unit). Drug is given as a 3 h",
    "intravenous infusion into the central compartment. The reported PK was",
    "used to compute the durlobactam exposure indices (AUC0-24/MIC,",
    "Cmax/MIC and %T>MIC) that drive the exposure-response model",
    "Singh_2026_durlobactam_hfs_tmic. No between-unit variability or",
    "residual error was reported, so the residual SD is fixed at 0."
  )
  reference <- paste(
    "Singh S, Shrivastava A, Boorgula GD, Long MC, Robbins B, McShane PJ,",
    "Gumbo T, Srivastava S. Sulbactam-durlobactam plus ceftriaxone dosing",
    "and novel treatment regimens for Mycobacterium abscessus lung disease.",
    "Antimicrob Agents Chemother. 2026;70(5):e01437-25.",
    "doi:10.1128/aac.01437-25.",
    "Clearance and volume from Supplementary Results",
    "(Exposure-response HFS-MAB PKs)."
  )
  vignette <- "Singh_2026_sulbactam_durlobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "durlobactam", units = "mg", specimen = "culture medium", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber system, M. abscessus ATCC 19977)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium abscessus reference strain ATCC 19977",
    system = paste(
      "Hollow fiber system model of M. abscessus (HFS-MAB). Sulbactam-",
      "durlobactam (commercial 1:1 combination) was infused over 3 h via",
      "programmable syringe pumps to mimic the intrapulmonary PK of human-",
      "equivalent doses. Central-compartment samples for durlobactam",
      "concentration were drawn pre-dose and at 3, 5, 8, 11, 16, 19 and",
      "23.5 h post-dose and quantified by LC-MS/MS (LLOQ 100 ng/mL)."
    ),
    disease_state = "in vitro model of M. abscessus lung disease",
    dose_range = "Human-equivalent sulbactam-durlobactam doses from 1G to 6G at q8h, q12h and q24h (Supplementary Methods; Table S2)",
    regions = "USA (University of Texas at Tyler)",
    notes = paste(
      "This is the in vitro HFS-unit PK fit, not a clinical population PK",
      "model; the HFS central-compartment volume (about 48 mL) and clearance",
      "are apparatus-specific. The clinical popPK used for the Monte Carlo",
      "experiments was the two-compartment model of Cammarata et al.",
      "(packaged as Cammarata_2024_sulbactam_durlobactam), not this fit."
    )
  )

  ini({
    lcl <- log(6.56e-3)
    label("Clearance from the HFS central compartment (L/h)") # Supplementary Results: durlobactam clearance 6.56 x 10-3 L/h
    lvc <- log(47.71e-3)
    label("HFS central compartment volume (L)") # Supplementary Results: durlobactam volume 47.71 x 10-3 L

    # Supplementary Results reports point estimates only; no between-unit
    # variability or residual error, so the residual SD is held at zero for
    # deterministic typical-value simulation.
    propSd <- fixed(0)
    label("Proportional residual error; 0, not reported (fraction)") # Singh 2026 Supplementary Results gives CL and V only, no residual SD
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc
    d/dt(central) <- -kel * central
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
