Sharma_2006_cefotaxime_buffalo <- function() {
  description <- paste(
    "Preclinical (buffalo calf, Bubalus bubalis).",
    "One-compartment open model with first-order subcutaneous absorption",
    "for cefotaxime in healthy male buffalo calves given a single",
    "10 mg/kg subcutaneous dose (Sharma 2006). The authors fitted each of",
    "the five calves separately by least-squares curve fitting of",
    "Cp = B exp(-beta t) - A exp(-Ka t) and published only the mean and SE",
    "of the individual estimates (Table 1). The packaged typical values are",
    "the Table 1 means of Ka and beta, with apparent clearance CL/F =",
    "Dose / AUC and apparent volume V/F = CL/F / beta taken from the same",
    "table (the printed Vd(area) and ClB do not satisfy those identities;",
    "see the vignette). Volumes and clearances are per kg body weight, so",
    "the dose is given in mg/kg and central/vc is ug/mL. No between-animal",
    "variability or residual-error magnitude was estimated by the two-stage",
    "analysis, so none is carried and the proportional residual SD is fixed",
    "at zero.",
    sep = " "
  )
  reference <- paste(
    "Sharma SK, Srivastava AK.",
    "Subcutaneous pharmacokinetics and dosage regimen of cefotaxime in",
    "buffalo calves (Bubalus bubalis).",
    "J Vet Sci. 2006;7(2):119-122.",
    "doi:10.4142/jvs.2006.7.2.119.",
    sep = " "
  )
  vignette <- "Sharma_2006_cefotaxime_buffalo"

  # Table 1 reports the volume in L/kg and the clearance in L/kg/h, so the
  # dose is carried per kg in mg/kg. central/vc is then mg/L = ug/mL, the unit
  # of the microbiological assay and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "cefotaxime",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "cefotaxime",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "buffalo (Bubalus bubalis), male calves",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "1-1.5 years",
    weight_median = "91 kg (mean; range not reported)",
    sex_female_pct = 0,
    disease_state = "Healthy",
    dose_range = paste(
      "Cefotaxime sodium (Claforan) 10 mg/kg single subcutaneous dose as a",
      "10% solution in sterile distilled water",
      sep = " "
    ),
    regions = "India (Punjab Agricultural University, Ludhiana)",
    notes = paste(
      "Plasma sampled before dosing and at 1, 2.5, 5, 7.5, 10, 15, 20, 30,",
      "45, 60 and 90 min and 2, 3, 4, 5, 6, 7, 8 and 10 h; urine collected",
      "over 0-4, 4-8, 8-12, 12-16, 16-20 and 20-24 h in metabolic stalls.",
      "Cefotaxime was assayed microbiologically with Escherichia coli",
      "ATCC 25922 (limit of detection 0.1 ug/mL). Materials and Methods.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Pharmacokinetic parameters of cefotaxime in buffalo calves
    # (n = 5) after a single subcutaneous dose of 10 mg/kg body weight'.
    # Each row is the mean of five individual one-compartment fits, not a
    # population estimate. Ka and beta are taken directly. The disposition
    # pair is taken from the table's AUC through the Gibaldi and Perrier
    # identities the paper cites (CL/F = Dose / AUC, Vd(area) = Dose /
    # (beta x AUC)); that pair reproduces the Table 1 AUC exactly, the B
    # intercept (6.13 vs 6.33 ug/mL), Vd(B) (1.63 vs 1.63 L/kg) and MRT
    # (1/Ka + 1/beta = 2.77 vs 2.83 h). The printed Vd(area) 1.17 L/kg and ClB 0.45 L/kg/h are
    # mutually consistent (ClB = beta x Vd(area)) but imply a dose of
    # 6.56 mg/kg against Table 1's own AUC, and overpredict Figure 1 by
    # 33-56% from 1 h onward; they are not used (vignette, Assumptions).
    # ------------------------------------------------------------------------
    lka <- log(4.61)
    label("First-order subcutaneous absorption rate constant Ka (1/h)")
    # Table 1, row 'Ka' = 4.61 +/- 0.93 /h (t1/2Ka 0.173 h)

    lcl <- log(0.6993)
    label("Apparent clearance CL/F; per kg body weight (L/h/kg)")
    # Derived: Dose / Table 1 'AUC' = 10 mg/kg / 14.3 ug.h/mL = 0.6993 L/h/kg (printed ClB 0.45)

    lvc <- log(1.7839)
    label("Apparent volume of distribution V/F; per kg body weight (L/kg)")
    # Derived: CL/F / Table 1 'beta' = 0.6993 / 0.392 = 1.7839 L/kg (printed Vd(area) 1.17)

    # ------------------------------------------------------------------------
    # Residual error. Materials and Methods: each calf was fitted by 'the
    # computed least squares regression technique'; no residual variance was
    # reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # One-compartment open model with first-order absorption from the
    # subcutaneous site (Discussion, Cp = B exp(-beta t) - A1 exp(-Ka t)).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
