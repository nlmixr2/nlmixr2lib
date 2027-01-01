FDA_1996_zileuton_ltb4_hv <- function() {
  description <- paste(
    "Direct sigmoid Imax model for percent inhibition of calcium-ionophore-",
    "stimulated ex vivo leukotriene B4 (LTB4) biosynthesis in whole blood as a",
    "function of the zileuton plasma concentration in healthy adult male",
    "volunteers (sponsor Abbott Laboratories NONMEM meta-analysis of five",
    "Phase I studies, summarised in the FDA NDA 020471 ORIG-1",
    "Biopharmaceutics / Pharmacokinetics Review, 1995). Imax is fixed at 100%,",
    "IC50 0.46 ug/mL and Hill coefficient 0.87 with exponential",
    "inter-individual variability. The residual error has SD proportional to",
    "(100 - f) * f, peaking at a predicted inhibition of 50%. PD-only model:",
    "the zileuton plasma concentration is supplied as the time-varying",
    "covariate CP_ZILEUTON_UGML."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Biopharmaceutics / Pharmacokinetics Review, NDA 020471 (NDA 20-471) ORIG-1,",
    "Zyflo (zileuton) tablets, Abbott Laboratories; reviewers Venkata Ramana K.",
    "Sista, Ph.D., Bradley Gillespie, Pharm.D., and Ene Ette, Ph.D.; review",
    "dated 1995-08-23; NDA approved 1996-12-09. Section 'Zileuton Population",
    "Analyses Reports', 1. Meta-Analysis, review pp. 150-151 (PDF pp. 428-429)",
    "text and Table 95 'Meta Analysis Results: NONMEM Estimates' (sponsor",
    "analysis).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/97/020471Orig1s000rev.pdf.",
    sep = " "
  )
  vignette <- "FDA_1996_zileuton"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by the zileuton plasma-concentration covariate CP_ZILEUTON_UGML)",
    concentration = "ug/mL (CP_ZILEUTON_UGML); the output ltb4_inhibition is in percent"
  )

  covariateData <- list(
    CP_ZILEUTON_UGML = list(
      description = "Zileuton (racemic, total) plasma concentration at the time of the LTB4 blood sample",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. The sponsor fitted the measured plasma",
        "concentration at the time of inhibition measurement (review p. 150:",
        "'C is the zileuton plasma concentration at the time of inhibition",
        "measurement'). To drive the model from a simulation, supply the",
        "concentration predicted by a zileuton PK model, e.g.",
        "FDA_1996_zileuton_hv."
      ),
      source_name = "C"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 5L,
    n_observations = 384L,
    age_range = "24.15 +/- 5.44 years (mean +/- SD)",
    weight_range = "75.02 +/- 10.28 kg (mean +/- SD)",
    height_range = "178.86 +/- 6.74 cm (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy adult male volunteers",
    dose_range = paste(
      "Oral zileuton 100 and 200 mg single doses (M87-046), 400 and 600 mg",
      "single doses (M88-172), 200 mg qid, 400 mg tid and 800 mg bid (M88-173),",
      "600 mg tid (M88-346) and 600 mg qid (M89-366), for up to 14 days."
    ),
    regions = "United States",
    notes = paste(
      "Sponsor's final analysis (review p. 150). LTB4 data from the 800 mg",
      "single doses of M87-046 and M88-172 were excluded by the sponsor because",
      "of possibly inadequate calcium-ionophore stimulation. No covariate",
      "explained the inter-individual variability in IC50 (review p. 151)."
    )
  )

  paper_specific_compartments <- c("ltb4_inhibition")

  ini({
    limax <- fixed(log(100))
    label("Maximum percent inhibition of LTB4 biosynthesis Imax (%)") # Table 95 (review p. 151, PDF p. 429): Imax = 100% (fixed)
    lic50 <- log(0.46)
    label("Zileuton plasma concentration giving half-maximal inhibition IC50 (ug/mL)") # Table 95: IC50 = 0.46 ug/mL (16.4% RSE)
    hill <- 0.87
    label("Sigmoidicity (Hill) coefficient gamma (unitless)") # Table 95: gamma = 0.87 (8.2% RSE)

    # Exponential IIV; printed %CV = sqrt(omega^2) x 100 (the 95% CIs are
    # symmetric on the omega^2 scale: IC50 0.464 -0.352/+0.346).
    etalic50 ~ 0.463761 # Table 95: IC50 IIV 68.1% (95% CI 33.5-90.0%); 0.681^2
    etahill ~ 0.076729 # Table 95: gamma IIV 27.7% (95% CI 0-41.5%); 0.277^2

    # Residual: I = f + H(f) * eps with H(f) = (100 - f) * f (review p. 151).
    # 'Residual CV' is read as the CV at f = 50%, where the variability peaks,
    # so SD(f) = 2 * propSd * f * (1 - f / 100).
    propSd <- 0.170
    label("Residual CV at a predicted inhibition of 50% (fraction)") # Table 95: Residual CV = 17.0%
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50)
    hill_i <- hill * exp(etahill)

    ltb4_inhibition <- imax * CP_ZILEUTON_UGML^hill_i /
      (ic50^hill_i + CP_ZILEUTON_UGML^hill_i)

    sd_ltb4 <- abs(2 * propSd * ltb4_inhibition * (1 - ltb4_inhibition / 100))
    ltb4_inhibition ~ add(sd_ltb4)
  })
}
