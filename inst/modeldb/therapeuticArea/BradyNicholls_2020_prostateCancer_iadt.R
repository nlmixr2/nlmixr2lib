BradyNicholls_2020_prostateCancer_iadt <- function() {
  description <- paste(
    "QSP. Mechanistic prostate-cancer stem-like cell (PCaSC) model of serum",
    "PSA under intermittent androgen deprivation therapy (IADT) in men with",
    "biochemically recurrent prostate cancer (Brady-Nicholls 2020). Three",
    "ODEs: PCaSCs divide at rate lambda, self-renewing with probability",
    "ps * S/(S + D) (negative feedback from differentiated cells) and",
    "otherwise producing a differentiated (non-stem) cell; only",
    "differentiated cells die under ADT (rate alpha while TRT_ADT = 1) and",
    "only they secrete PSA (production rho per cell, first-order decay phi).",
    "Optional docetaxel (simulated only) kills both populations at rates",
    "betaS and betaD while TRT_DOCETAXEL = 1, and each dose, given as a",
    "multiply event (evid = 6, amt = 1) into both cell states, removes a",
    "further 2% of PCaSCs and 10% of differentiated cells, as in the",
    "authors' published simulation code. ps and",
    "alpha are patient-specific in the source (individual particle-swarm",
    "fits, no population variance model); the ini() values are the",
    "training-cohort medians. Deterministic: no IIV or residual error. Time",
    "in days, PSA in ug/L (= ng/mL), cell numbers dimensionless.",
    sep = " "
  )
  reference <- paste(
    "Brady-Nicholls R, Nagy JD, Gerke TA, Zhang T, Wang AZ, Zhang J,",
    "Gatenby RA, Enderling H (2020).",
    "Prostate-specific antigen dynamics predict individual responses to",
    "intermittent androgen deprivation.",
    "Nat Commun 11:1750. doi:10.1038/s41467-020-15424-4.",
    "Model code: https://github.com/reneebrady/IADT_PCaSC (MATLAB).",
    sep = " "
  )
  vignette <- "BradyNicholls_2020_prostateCancer_iadt"

  units <- list(
    time = "day",
    dosing = "n/a (ADT and docetaxel courses are on/off covariates; a docetaxel dose is a multiply event)",
    concentration = "ug/L"
  )

  # The two cell populations are this paper's own states; PSA is registered.
  paper_specific_compartments <- c("stem_cells", "differentiated_cells")

  # The stem-cell hierarchy's own constants: the self-renewal probability
  # ps, the stem division rate and the per-dose docetaxel surviving
  # fractions. The kill, production and decay rates use registered stems.
  paper_specific_parameters <- c(
    "self_renewal",
    "kprol_stem",
    "fsurv_docetaxel_stem",
    "fsurv_docetaxel_differentiated"
  )

  compartmentData <- list(
    stem_cells = list(
      analyte = "prostate cancer stem-like cells (PCaSC, S)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    differentiated_cells = list(
      analyte = "differentiated (non-stem) prostate cancer cells (D)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    PSA = list(
      analyte = "prostate-specific antigen (P)",
      units = "ug/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRT_ADT = list(
      description = "Androgen deprivation therapy on/off indicator (the paper's Tx): 1 while ADT is given, 0 during a treatment holiday.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off treatment)",
      source_name = "Tx",
      notes = paste(
        "Time-varying; supply one record per switch and rely on rxode2's",
        "default covsInterpolation = 'locf'. In the source trial ADT was",
        "cyproterone acetate (Androcur) for 4 weeks followed by leuprolide",
        "(Lupron) plus cyproterone acetate, 36 weeks per cycle (Methods,",
        "IADT clinical trial data). The model treats the combination as a",
        "single on/off switch that kills differentiated cells at rate",
        "kkill_adt (Methods Eq. 1); PCaSCs are androgen independent.",
        sep = " "
      )
    ),
    TRT_DOCETAXEL = list(
      description = "Docetaxel on/off indicator (the paper's TxD): 1 while a course of docetaxel is being given, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no docetaxel)",
      source_name = "TxD",
      notes = paste(
        "Time-varying and 0 throughout the calibration; docetaxel was",
        "simulated, not given in the trial. The authors' code (Chemo.m)",
        "keeps TxD = 1 and ADT on through every 21-day cycle of a six-cycle",
        "course, so TRT_DOCETAXEL = 1 for the whole 126 days; each cycle",
        "also starts with a dose, given as a multiply event (evid = 6, amt =",
        "1) into stem_cells and differentiated_cells. The paper text says",
        "TxD = 1 only on the dose day; the code, which produced the",
        "published docetaxel figures, is followed.",
        sep = " "
      )
    ),
    PSA_BL = list(
      description = "Serum PSA measured at the start of the first ADT cycle; the model's initial PSA.",
      units = "ug/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "PSAd(1)",
      notes = paste(
        "Per-subject initial condition, not an estimated parameter: the",
        "authors' code sets P(0) to each patient's first recorded PSA",
        "(Init(3) = PSAd(1) in the fitting and simulation drivers). Unit",
        "ug/L (= ng/mL), as in the paper. The paper does not tabulate the",
        "cohort's baseline PSA distribution.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = paste(
      "Biochemically recurrent prostate cancer, predominantly stage T2b and",
      "T3 with Gleason scores 2-9, treated with intermittent androgen",
      "deprivation in the Bruchovsky prospective Phase II trial.",
      sep = " "
    ),
    dose_range = paste(
      "Cyproterone acetate lead-in for 4 weeks, then leuprolide plus",
      "cyproterone acetate, 36 weeks per cycle; paused when PSA < 4 ug/L at",
      "both 24 and 32 weeks, resumed when PSA > 10 ug/L. Docetaxel was",
      "simulated only, not given in the trial.",
      sep = " "
    ),
    notes = paste(
      "Of 109 enrolled, 79 completed more than one IADT cycle and 70 were",
      "analysed after excluding 1 for inconsistent treatment, 7 for",
      "metastasis or local progression and 1 for multiple medications",
      "(Methods; Supplementary Figure 1). Training cohort n = 35 (27",
      "responsive, 8 resistant), testing cohort n = 35 (28 responsive, 7",
      "resistant). PSA measured every 4 weeks. rho and phi were estimated",
      "as population-uniform values on the training cohort; ps and alpha",
      "were fitted per patient by particle-swarm optimisation minimising",
      "least-squares error in PSA.",
      sep = " "
    )
  )

  ini({
    # Results paragraph 1 and Methods 'Mathematical model training and
    # validation'. lambda is set, not estimated; rho and phi are the
    # population-uniform training estimates; ps and alpha are the medians of
    # the per-patient training estimates. Rates per day.
    kprol_stem <- fixed(log(2))
    label("PCaSC division rate lambda (1/day)") # Results 'lambda (day-1) was set to ln(2)'; Methods 'divide once per day at lambda = ln(2)'
    self_renewal <- 0.0278
    label("PCaSC symmetric self-renewal probability ps, training median (unitless)") # Results 'median PCaSC self-renewal rate ps = 0.0278 (95% CI: [0.0265, 0.0611])'
    kkill_adt <- 0.0360
    label("ADT cytotoxicity rate on differentiated cells alpha, training median (1/day)") # Results 'ADT cytotoxicity rate alpha = 0.0360 (95% CI: [0.0258, 0.1379]) (day-1)'
    kin_psa <- 1.87e-4
    label("PSA production rate per differentiated cell rho (ug/L/day)") # Results 'PSA production rate rho = 1.87E-04 (ug/L day-1)'
    kdeg_psa <- 0.0856
    label("PSA decay rate phi (1/day)") # Results 'decay rate phi = 0.0856 (day-1)'

    # Initial cell numbers: not in the paper; the authors' code sets them for
    # every patient (load_global.m 'S_I = 10; D_I = 1000'; never optimised).
    bl_stem_cells <- fixed(10)
    label("Initial PCaSC number S(0) (cells)") # code load_global.m S_I = 10
    bl_differentiated_cells <- fixed(1000)
    label("Initial differentiated-cell number D(0) (cells)") # code load_global.m D_I = 1000

    # Docetaxel (Methods 'Modeling concurrent docetaxel', Eq. 2): continuous
    # kill while TRT_DOCETAXEL = 1, plus the per-dose kill of the authors'
    # simulation code, applied as a multiply event (evid = 6, amt = 1) into
    # each cell state and scaled by the surviving fraction f().
    kkill_docetaxel_stem <- fixed(0.0027)
    label("Docetaxel kill rate on PCaSCs betaS (1/day)") # Methods 'The parameters betaS = 0.0027 and betaD = 0.008 were chosen'
    kkill_docetaxel_differentiated <- fixed(0.008)
    label("Docetaxel kill rate on differentiated cells betaD (1/day)") # Methods 'betaS = 0.0027 and betaD = 0.008'
    fsurv_docetaxel_stem <- fixed(0.98)
    label("Fraction of PCaSCs surviving each docetaxel dose (fraction)") # code Chemo.m 'Init(1)*.98' (reduce CSC by 2%)
    fsurv_docetaxel_differentiated <- fixed(0.90)
    label("Fraction of differentiated cells surviving each docetaxel dose (fraction)") # code Chemo.m 'Init(2)*.90' (reduce CC by 10%)
  })
  model({
    # Methods Eq. 1 (and Eq. 2 for docetaxel). The self-renewal probability
    # is ps scaled by the stem fraction S/(S + D), the negative feedback from
    # differentiated cells.
    stem_fraction <- stem_cells / (stem_cells + differentiated_cells)

    d/dt(stem_cells) <- stem_fraction * self_renewal * kprol_stem * stem_cells -
      kkill_docetaxel_stem * TRT_DOCETAXEL * stem_cells
    d/dt(differentiated_cells) <- (1 - stem_fraction * self_renewal) * kprol_stem * stem_cells -
      kkill_adt * TRT_ADT * differentiated_cells -
      kkill_docetaxel_differentiated * TRT_DOCETAXEL * differentiated_cells
    d/dt(PSA) <- kin_psa * differentiated_cells - kdeg_psa * PSA

    stem_cells(0) <- bl_stem_cells
    differentiated_cells(0) <- bl_differentiated_cells
    PSA(0) <- PSA_BL

    # A docetaxel dose is a multiply event (evid = 6, amt = 1) into each
    # cell state; f() makes it keep the surviving fraction.
    f(stem_cells) <- fsurv_docetaxel_stem
    f(differentiated_cells) <- fsurv_docetaxel_differentiated
  })
}
