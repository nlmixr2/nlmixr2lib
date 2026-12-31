Silva_2022_levetiracetam <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model with first-order absorption and",
    "elimination for oral levetiracetam in Portuguese adults with refractory",
    "epilepsy (Silva 2022). Silva 2022 fitted each of 115 patients",
    "individually by non-linear least squares in the Abbottbase",
    "Pharmacokinetic System using two supervised steady-state plasma samples",
    "(30 min pre-dose and 1 h post-dose) with the absorption rate constant",
    "fixed at 2.44 1/h (Rhee et al. 2017), and reported the whole-cohort",
    "medians, quartiles, and ranges of weight-normalized Vd/F (L/kg) and",
    "CL/F (L/h/kg). No population covariate model, between-subject",
    "variability, or residual-error magnitude was estimated, so every",
    "parameter is fixed at the published whole-cohort median (Table 2,",
    "n = 115), scaled linearly by body weight WT, and the residual SD is",
    "fixed at zero."
  )
  reference <- paste(
    "Silva R, Bicker J, Almeida A, Carona A, Silva A, Sales F, Santana I,",
    "Falcao A, Fortuna A (2022). Clinical Application of Pharmacokinetics",
    "to Appraise Adherence to Levetiracetam in Portuguese Epileptic",
    "Patients. Biomedicines 10(9):2127.",
    "doi:10.3390/biomedicines10092127"
  )
  vignette <- "Silva_2022_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "levetiracetam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levetiracetam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 2 reports weight-normalized Vd/F (L/kg) and CL/F (L/h/kg);",
        "multiplying by WT converts both to absolute L and L/h so doses in",
        "mg yield plasma concentrations in mg/L. Patient body weights are",
        "not tabulated in Silva 2022."
      ),
      source_name = "kg (weight-normalized Vd/F and CL/F in Table 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 115L,
    n_studies = 1L,
    n_observations = 230L,
    age_range = "18-76 years (Table S1); median 38.00 years (Q1-Q3 25.00-47.00, Table 1).",
    weight_range = "Not reported in Silva 2022.",
    sex_female_pct = 59.1,
    disease_state = paste(
      "Refractory epilepsy admitted for video-electroencephalography (VEEG)",
      "monitoring (focal epilepsy n = 88, 76.5%; generalized epilepsy n = 6,",
      "5.2%; unknown or not established n = 21, 18.3%; Table 1)."
    ),
    dose_range = paste(
      "Oral levetiracetam at steady state; daily dose 500-4500 mg (Table S1,",
      "Table S3), median 2000 mg (Q1-Q3 1500-3000, Table 1); QD n = 2",
      "(1.7%), BID n = 96 (83.5%), TID n = 17 (14.8%)."
    ),
    regions = paste(
      "Portugal (Refractory Epilepsy Centre, Centro Hospitalar e",
      "Universitario de Coimbra, EPE; January 2018 to December 2021)."
    ),
    renal_function = "eGFR (MDRD) mean 108.65 +/- 18.89 mL/min/1.73 m^2 (Table 1).",
    co_medication = paste(
      "Monotherapy n = 21 (18.3%); 2 antiseizure drugs n = 42 (36.5%);",
      "3 drugs n = 32 (27.8%); 4 drugs n = 16 (13.9%); 5 drugs n = 4 (3.5%).",
      "Antiseizure drug load median 2.83 (Q1-Q3 1.67-3.85). Concomitant",
      "drugs (n patients): carbamazepine 24, valproic acid 24, perampanel 23,",
      "eslicarbazepine acetate 22, clonazepam 16, clobazam 12, zonisamide 10,",
      "lacosamide 9, lamotrigine 8, topiramate 8, oxcarbazepine 4,",
      "phenobarbital 3, phenytoin 2 (Table 1)."
    ),
    notes = paste(
      "Retrospective observational therapeutic-drug-monitoring study",
      "(n = 115). Two steady-state plasma concentrations per patient (30 min",
      "pre-dosing and 1 h post-dosing on the final day of hospitalization",
      "under nurse supervision; 230 samples total) were used to estimate",
      "individual PK parameters; an additional admission-day pre-dose sample",
      "(115 samples) was compared with the individual PK prediction to",
      "classify adherence (adherent n = 66, 57.4%; non-adherent",
      "under-consumers n = 30, 26.1%; non-adherent over-consumers n = 19,",
      "16.5%). Study enrollment (January 2018 to December 2021) overlaps the",
      "same center's earlier Silva 2020 cohort (January 2018 to December",
      "2019, n = 48)."
    )
  )

  ini({
    # Methods 2.1: 'The absorption constant rate (ka) was fixed at 2.44 h-1 in
    # accordance with Rhee et al. [36]'.
    lka <- fixed(log(2.44)); label("Absorption rate constant ka, from Rhee et al. 2017 (1/h)") # Methods 2.1, ka = 2.44 1/h (Rhee et al. 2017)

    # Table 2 (n = 115): medians of the individual non-linear least-squares
    # estimates. Implied half-life ln(2) * 0.607 / 0.059 = 7.13 h sits within
    # Table 2 t1/2 quartiles (6.13-8.69 h; median 7.44 h).
    lcl <- fixed(log(0.059)); label("Weight-normalized apparent oral clearance CL/F (L/h/kg)") # Table 2, CL/F median = 0.059 L/h/kg (Q1-Q3 0.048-0.073)
    lvc <- fixed(log(0.607)); label("Weight-normalized apparent volume of distribution Vd/F (L/kg)") # Table 2, Vd/F median = 0.607 L/kg (Q1-Q3 0.508-0.783)

    # Methods 2.1: Abbottbase PKS weighting and residual-error magnitude are
    # not reported.
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # Methods 2.1, not reported, set to 0
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
