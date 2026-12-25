FDA_1985_mexiletine_patients <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and an",
    "absorption lag time for oral mexiletine in 58 patients with ventricular",
    "arrhythmias, fitted in NONMEM by Vozeh et al. (1982) and tabulated by",
    "the FDA in the Summary Basis of Approval of NDA 18-873 (Mexitil, 1985).",
    "Apparent clearance and apparent volume are per kg of body weight;",
    "typical values only, because the review prints no between-subject or",
    "residual variability."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA 18-873 ORIG-1 (Mexitil, mexiletine hydrochloride",
    "capsules; Boehringer Ingelheim Ltd.), Review package, approval date",
    "1985-12-30: Summary Basis of Approval, section 1.b 'Dose linearity' and",
    "Table 3 'Pharmacokinetic Parameters of Mexiletine', SBA page 13 (PDF",
    "p. 16). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/018873Orig1s000rev.pdf.",
    "The fit is that of Vozeh S, et al. Population pharmacokinetic",
    "parameters in patients treated with oral mexiletine. Eur J Clin",
    "Pharmacol. 1982;23:445-451. doi:10.1007/BF00605996."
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
        "printed 'Kel (1/hr/kg)' holds clearance: 0.38 L/h/kg is quoted as",
        "'the Vozeh estimate' of oral clearance in the text below the",
        "table, and 5.3 L/kg x 0.072 1/h = 0.38). Both scale linearly with",
        "body weight; no other covariate is reported."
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
    n_subjects = 58L,
    n_studies = 1L,
    n_observations = 452L,
    disease_state = paste(
      "Patients with ventricular arrhythmias on oral mexiletine; 27 had",
      "congestive heart failure and 8 had abnormal liver function"
    ),
    dose_range = paste(
      "Oral mexiletine: loading dose, non-steady-state maintenance and",
      "steady-state phases (doses not printed in the review)"
    ),
    notes = paste(
      "SBA page 13: about 80% of the 452 plasma concentrations lay between",
      "0.5 and 2.0 ug/mL. Age, weight and sex distributions are not printed",
      "in the review. Neither congestive heart failure nor liver disease",
      "affected the parameters in the original analysis."
    )
  )

  ini({
    lka <- log(3.1); label("Absorption rate constant ka (1/h)") # SBA Table 3, Patients [Vozeh et al 1982]: ka 3.1 +/- 0.5 hr-1
    lcl <- log(0.38); label("Apparent oral clearance CL/F per kg body weight (L/h/kg)") # SBA Table 3, Vozeh row: 0.38 (column misprinted 'Kel (1/hr/kg)'); text: 'the Vozeh estimate of 0.38 l/h/kg'
    lvc <- log(5.3); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # SBA Table 3, Vozeh row: Vd 5.3 +/- 0.2 l/kg
    ltlag <- log(0.3); label("Absorption lag time (h)") # SBA Table 3, Vozeh row: tlag 0.3 hr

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
