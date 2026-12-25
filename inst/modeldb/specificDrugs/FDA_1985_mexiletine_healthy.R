FDA_1985_mexiletine_healthy <- function() {
  description <- paste(
    "One-compartment PK model with first-order absorption and an absorption",
    "lag time for oral mexiletine in 24 healthy male volunteers (sponsor",
    "bioavailability study by Zinney, Boehringer Ingelheim), as tabulated",
    "in the FDA Summary Basis of Approval of NDA 18-873 (Mexitil, 1985).",
    "Apparent clearance and apparent volume are per kg of body weight;",
    "typical values only, because the review prints no between-subject or",
    "residual variability model."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA 18-873 ORIG-1 (Mexitil, mexiletine hydrochloride",
    "capsules; Boehringer Ingelheim Ltd.), Review package, approval date",
    "1985-12-30: Summary Basis of Approval, Table 3 'Pharmacokinetic",
    "Parameters of Mexiletine', row 'Normals [Zinney]', SBA page 13 (PDF",
    "p. 16); study design and Table 2 on SBA pages 11-12 (PDF pp. 14-15).",
    "URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/018873Orig1s000rev.pdf"
  )
  vignette <- "FDA_1985_mexiletine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SBA Table 3 reports Vd in L/kg and clearance in L/h/kg (the column",
        "printed 'Kel (1/hr/kg)' holds clearance; 6.8 L/kg x 0.067 1/h =",
        "0.46, matching the printed 0.45). Both scale linearly with body",
        "weight; the volunteers' weights are not printed in the review."
      ),
      source_name = "body weight (per-kg parameters)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "mexiletine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mexiletine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers",
    dose_range = paste(
      "Single oral doses of 400 mg mexiletine hydrochloride: oral solution,",
      "and 2 x 200 mg capsules fasted and with food, five-day washout"
    ),
    notes = paste(
      "SBA pages 11-12 (second Zinney study, the biopharmaceutics review's",
      "study E 82-94). Age and weight are not printed in the SBA. The",
      "review does not say which treatment period(s) the Table 3",
      "parameters were derived from."
    )
  )

  ini({
    lka <- log(0.9); label("Absorption rate constant ka (1/h)") # SBA Table 3, Normals [Zinney]: ka 0.9 +/- 0.3 hr-1
    lcl <- log(0.45); label("Apparent oral clearance CL/F per kg body weight (L/h/kg)") # SBA Table 3, Zinney row: 0.45 (column misprinted 'Kel (1/hr/kg)')
    lvc <- log(6.8); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # SBA Table 3, Zinney row: Vd 6.8 +/- 1.6 l/kg
    ltlag <- log(0.1); label("Absorption lag time (h)") # SBA Table 3, Zinney row: tlag 0.1 hr

    # The review prints no residual error model; fixed at zero, not invented.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
