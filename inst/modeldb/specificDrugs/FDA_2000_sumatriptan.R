FDA_2000_sumatriptan <- function() {
  description <- paste(
    "One-compartment population PK model for intranasal sumatriptan (Imitrex",
    "nasal spray, 20 mg single dose) in adolescent migraineurs aged 12-17 years,",
    "fitted by the sponsor (Glaxo Wellcome) in NONMEM (study SUMB1006, n = 21)",
    "and reproduced in the FDA Clinical Pharmacology and Biopharmaceutics Review",
    "of NDA 20-626 S004 (2000). The dose is absorbed by two parallel routes: a",
    "fraction F1 by first-order absorption (ka) and the remainder by a zero-order",
    "input of duration D2 after a lag time ALAG2. CL/F rises linearly with body",
    "weight (reference 59.5 kg) and V/F is proportional to age. Interindividual",
    "variability on CL/F, V/F, the lag time and F1; proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology and Biopharmaceutics. Clinical",
    "Pharmacology and Biopharmaceutics Review (Pediatric, BPCA) of Imitrex",
    "(sumatriptan) Nasal Spray 5 mg and 20 mg, NDA 20-626 S004 (acute treatment",
    "of migraine in adolescents aged 12-17 years), sponsor Glaxo Wellcome;",
    "submission dates February 29, 2000 and June 28, 2000; reviewer Hong Zhao,",
    "signed November 28, 2000; posted with the October 13, 2004 pediatric",
    "action. Attachment: sponsor's study report GM1998/00376/01 (protocol",
    "SUMB1006), Table 7 'Population estimates for derived Sumatriptan",
    "Pharmacokinetic Parameters (NONMEM analysis: final model)', PDF page 8.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020626Orig1s004_sumatriptan_Imitrex-ClinPharmRev_BPCA.pdf .",
    sep = " "
  )
  vignette <- "FDA_2000_sumatriptan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  # One administration is entered as TWO dose records with the same amount:
  # one to `depot` (first-order arm, scaled by f(depot) = ffo) and one to
  # `central` with rate = -2 (zero-order arm, scaled by f(central) = 1 - ffo,
  # duration dur(central) = d2, lag alag(central) = tlag). This is the usual
  # NONMEM encoding of a parallel first-/zero-order input (dose into CMT 1 and
  # CMT 2, F1 / D2 / ALAG2 in $PK), which is what Table 7 prints.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "sumatriptan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sumatriptan",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear scaling of CL/F, CL/F = THETA(1) * WTKG / 59.5 (Table 7). 59.5 kg is the upper end of the study's weight range (45.0-59.5 kg).",
      source_name = "WTKG"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "V/F proportional to age, Vd/F = THETA(2) * AGE with THETA(2) in L per year (Table 7). Fitted to ages 12.3-17.5 years only; do not extrapolate to adults or children.",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "12.3-17.5 years",
    weight_range = "45.0-59.5 kg",
    sex_female_pct = 100 * 9 / 21,
    disease_state = "Adolescent migraineurs (at least 6 months of migraine, 2-8 moderate-to-severe attacks per month), dosed outside a migraine attack",
    dose_range = "Single 20 mg intranasal dose of sumatriptan nasal spray (batch 7B12)",
    regions = "United States (single centre, University of Tennessee College of Pharmacy, Memphis, TN)",
    notes = paste(
      "Study SUMB1006, open-label single-dose phase 1 study, July-October 1998;",
      "12 boys and 9 girls. Serum samples pre-dose and at 0.25, 0.5, 0.75, 1, 2,",
      "3, 4, 6 and 8 h, HPLC-ECD assay (LOQ 0.25 ng/mL). The population analysis",
      "used all 21 subjects; the NCA used the 16 with complete bioanalytical data."
    )
  )

  ini({
    # Structural parameters: Table 7 (sponsor report GM1998/00376/01, PDF
    # page 8), 'Estimate (Se)' column; the bracketed values are relative SEs.
    lcl <- log(330); label("Apparent clearance CL/F at 59.5 kg (L/h)") # Table 7: Cl/F = THETA(1)*WTKG/59.5, 330 (6%) L/h
    lvc <- log(70.8); label("Apparent volume of distribution V/F per year of age (L/year)") # Table 7: Vd/F = THETA(2)*AGE, 70.8 (10%) L/yr
    lka <- log(8.25); label("First-order absorption rate constant (1/h)") # Table 7: Ka = THETA(3), 8.25 (90%) h^-1
    ld2 <- log(1.22); label("Duration of the zero-order absorption arm D2 (h)") # Table 7: D2 = THETA(4), 1.22 (15%) h
    ltlag <- log(0.416); label("Lag time of the zero-order absorption arm ALAG2 (h)") # Table 7: ALAG2 = THETA(5), 0.416 (35%) h
    logitf_first_order <- log(0.423 / (1 - 0.423)); label("Logit of the fraction of the dose absorbed by first order F1 (unitless)") # Table 7: F1 = THETA(6), 0.423 (30%)

    # IIV: Table 7 prints one percentage per eta and no OMEGA values or CV
    # formula. The column also covers F1, a fraction, for which a log-normal
    # CV is undefined, so it is read as 100 * omega (the approximate CV of
    # the NONMEM era), giving variance = (CV/100)^2 for every eta. The eta on
    # F1 is placed on the logit scale (not printed in the review; see the
    # vignette for the reasoning).
    etalcl ~ 0.24^2 # Table 7: ETA(1) 'Between subject variability on Clearance' 24%
    etalvc ~ 0.43^2 # Table 7: ETA(2) 'Between subject variability on volume' 43%
    etaltlag ~ 0.61^2 # Table 7: ETA(3) 'Between subject variability on lag time' 61%
    etalogitf_first_order ~ 0.53^2 # Table 7: ETA(4) 'Between subject variability on fraction of dose absorbed by first order' 53%

    # Residual error: Table 7 'Residual error EPS 17%', read as a proportional
    # (constant-CV) error with SD 0.17.
    propSd <- 0.17; label("Proportional residual error (fraction)") # Table 7: EPS 17%
  })

  model({
    # CL/F linear in body weight, V/F proportional to age (Table 7).
    cl <- exp(lcl + etalcl) * WT / 59.5
    vc <- exp(lvc + etalvc) * AGE
    ka <- exp(lka)
    d2 <- exp(ld2)
    tlag <- exp(ltlag + etaltlag)
    f_first_order <- expit(logitf_first_order + etalogitf_first_order)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Parallel absorption: fraction ffo to the first-order arm (no lag), the
    # remainder as a zero-order input of duration d2 starting after tlag.
    f(depot) <- f_first_order
    f(central) <- 1 - f_first_order
    alag(central) <- tlag
    dur(central) <- d2

    # central in mg, vc in L: mg/L x 1000 = ng/mL (serum).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
