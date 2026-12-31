FDA_1995_saquinavir <- function() {
  description <- paste(
    "Exposure-response model of the change from baseline in CD4+ cell count",
    "during saquinavir (Ro 31-8959) plus zidovudine treatment in",
    "zidovudine-experienced adults with HIV infection (study V-13329,",
    "75/200/600 mg tid saquinavir, 16 weeks; n = 61). Algebraic model with",
    "no ODE: the CD4 change is linear in log10 of the steady-state",
    "saquinavir AUC over the 8 h dosing interval, with a time-dependent",
    "intercept A*(exp(-B*t) - 1) and a time-dependent slope",
    "C*(1 - exp(-K*t)), and an additive residual error. Fitted by the",
    "Applicant in NONMEM (FDA NDA 20-628 review, 1995).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Review of NDA 20-628 (Invirase / saquinavir mesylate",
    "capsules), submission ORIG-1, Clinical Pharmacology and",
    "Biopharmaceutics review section, study V-13329 (review pages 37-39,",
    "PDF pages 226-229); action date 1995-12-06. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020628Orig1s000rev.pdf",
    sep = " "
  )
  vignette <- "FDA_1995_saquinavir"
  paper_specific_parameters <- c("int_max", "lkslope_drug")
  units <- list(
    time = "day",
    dosing = "(none; saquinavir exposure enters through the AUC_SAQUINAVIR covariate)",
    concentration = "(observation cd4cfb is the change from baseline in CD4+ cell count, cells/uL)"
  )

  covariateData <- list(
    AUC_SAQUINAVIR = list(
      description = "Steady-state saquinavir plasma AUC over the 8 h tid dosing interval (AUC8).",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Enters as log10(AUC_SAQUINAVIR): the review",
        "(p. 39) writes 'logAUC', and the review's account of the companion",
        "study (p. 37) states the PK/PD analyses used 'log AUC8 (base10 log)';",
        "only log10 reproduces the review's stated maximum CD4 increase of",
        "32 cells/uL at AUC 700 ug*h/L. Day 28 arithmetic-mean AUC8 was",
        "47.95, 207.3 and about 667 ug*h/L for 75, 200 and 600 mg tid",
        "(p. 38); the review quotes a mean AUC of 719 ug*h/L for the 600 mg",
        "group alongside the model (p. 39)."
      ),
      source_name = "AUC (AUC8, logAUC)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 61,
    n_studies = 1,
    age_range = "19-64 years",
    sex_female_pct = 26.2,
    disease_state = "HIV-1 infection, previously treated with zidovudine (ZDV-experienced)",
    dose_range = "Saquinavir (Ro 31-8959) 75, 200 or 600 mg tid orally within 30 min after a meal, each with zidovudine 200 mg tid, for 16 weeks (n = 20, 21 and 20)",
    regions = "France (Table 1 lists V-13329 as a French study)",
    notes = paste(
      "Study V-13329, randomised double-blind parallel-group phase I/II",
      "(Vols. 233-239, December 1991 to September 1992). 45 men and 16",
      "women; 58 of 61 completed. PK sampled on Day 1 and Day 28 (0-8 h),",
      "single samples at weeks 8 and 12, and 0-6 h at week 16 (review p. 37)."
    )
  )

  paper_specific_compartments <- c("cd4cfb")

  ini({
    int_max <- 84.3
    label("Asymptotic magnitude A of the time-dependent intercept, Int = -A at t -> infinity (cells/uL)") # Review p. 39: 'A = 84.3'
    lkdecay_intercept <- log(0.264)
    label("Rate constant B of the intercept time course (1/day)") # Review p. 39: 'B = 0.264'
    slope_drug <- 38.6
    label("Asymptotic slope C of CD4 change per unit log10 AUC (cells/uL)") # Review p. 39: 'C = 38.6'
    lkslope_drug <- log(0.372)
    label("Onset rate constant K of the exposure slope (1/day)") # Review p. 39: 'K = 0.372'
    addSd <- 40
    label("Additive residual SD of the CD4 change (cells/uL)") # Review p. 39: 'error = 40' (additive intra-individual error)
  })

  model({
    # Time t is days since the start of saquinavir; the unit is not printed
    # and is inferred from the review's statement that the maximum change
    # occurs on day 7 (see the vignette).
    kdecay_intercept <- exp(lkdecay_intercept)
    kslope_drug <- exp(lkslope_drug)
    # Int = A * (exp(-B * t) - 1); Grad = C * (1 - exp(-K * t)) (review p. 39)
    intercept <- int_max * (exp(-kdecay_intercept * t) - 1)
    gradient <- slope_drug * (1 - exp(-kslope_drug * t))
    cd4cfb <- intercept + gradient * log10(AUC_SAQUINAVIR)
    cd4cfb ~ add(addSd)
  })
}
