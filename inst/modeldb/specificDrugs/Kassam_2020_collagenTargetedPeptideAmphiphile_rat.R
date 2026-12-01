Kassam_2020_collagenTargetedPeptideAmphiphile_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). Three-compartment mammillary",
    "PK model for a collagen-targeted peptide amphiphile (PA) nanofiber",
    "(KLVWLPKCKKAAVVK(C12), lauric-acid tail) after a single 2.5 mg",
    "internal-jugular-vein bolus. Central volume with a fast and a slow",
    "peripheral compartment and first-order elimination from the central",
    "compartment; plasma PA concentrations fall by more than two orders of",
    "magnitude within the first hour. Naive-pooled SAAM II fit: no",
    "between-animal variability and no reported residual-error magnitude.",
    sep = " "
  )
  reference <- paste(
    "Kassam HA, Bahnson EM, Cartaya A, Jiang W, Avram MJ, Tsihlis ND,",
    "Stupp SI, Kibbe MR. Pharmacokinetics and biodistribution of a",
    "collagen-targeted peptide amphiphile for cardiovascular applications.",
    "Pharmacol Res Perspect. 2020;8(6):e00672. doi:10.1002/prp2.672.",
    sep = " "
  )
  vignette <- "Kassam_2020_collagenTargetedPeptideAmphiphile_rat"

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "collagen-targeted peptide amphiphile",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "collagen-targeted peptide amphiphile",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "collagen-targeted peptide amphiphile",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 48,
    n_studies = 1,
    weight_range = "350-400 g",
    sex_female_pct = 0,
    disease_state = "healthy (no arterial injury)",
    dose_range = "2.5 mg single IV bolus into the left internal jugular vein (1.0 mL of a 1.3 mM solution in Hank's balanced salt solution)",
    regions = "United States (Northwestern University; University of North Carolina)",
    notes = paste(
      "Adult male Sprague-Dawley rats under isoflurane anaesthesia; one",
      "terminal cardiac-puncture blood sample per animal, N = 3 per time",
      "point (Methods, Animal experiments; Figure 1B). The PK fit covers",
      "0-72 h after dosing (Abstract; Figure 2A): 16 sampling times from",
      "5 min to 3 days, i.e. 48 animals; the day-6 group contributed only",
      "biodistribution histology. Plasma PA measured by LC-MS/MS (LLOQ",
      "1.0 ng/mL). Naive-pooled data fitted in SAAM II with extended",
      "least-squares weighting by the model-based variance.",
      sep = " "
    )
  )

  ini({
    # Table 1 'Pharmacokinetic parameters derived from a three-compartment
    # model fit'. Volumes in mL and clearances in mL/h, as printed. Estimated
    # values; the naive-pooled fit reports no precision (Results text).
    lcl <- log(172)
    label("Elimination clearance ClE (mL/h)") # Table 1 'Elimination, ClE' = 172 mL/hour
    lvc <- log(33)
    label("Central volume VC (mL)") # Table 1 'Central, VC' = 33 mL
    lq <- log(5)
    label("Fast intercompartmental clearance ClF (mL/h)") # Table 1 'Fast, ClF' = 5 mL/hour
    lvp <- log(12)
    label("Fast peripheral volume VF (mL)") # Table 1 'Fast, VF' = 12 mL
    lq2 <- log(5)
    label("Slow intercompartmental clearance ClS (mL/h)") # Table 1 'Slow, ClS' = 5 mL/hour
    lvp2 <- log(277)
    label("Slow peripheral volume VS (mL)") # Table 1 'Slow, VS' = 277 mL

    # The SAAM II fit used extended least squares with weights from the
    # model-based variance of the data (Methods), but the variance-model
    # coefficients are not reported. Held at zero so the model simulates the
    # published typical-value curve.
    propSd <- fixed(0)
    label("Proportional residual SD (fraction); magnitude not reported")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Figure 2B: dose into the central volume; elimination ClE from central;
    # fast (VF, ClF) and slow (VS, ClS) peripheral volumes in parallel.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # central is in mg and vc in mL, so central / vc is mg/mL; 1e6 converts
    # to the ng/mL of the LC-MS/MS assay and Figure 2A.
    Cc <- 1e6 * central / vc
    Cc ~ prop(propSd)
  })
}
