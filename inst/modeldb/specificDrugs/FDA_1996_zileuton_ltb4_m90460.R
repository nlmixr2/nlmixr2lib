FDA_1996_zileuton_ltb4_m90460 <- function() {
  description <- paste(
    "Direct sigmoid Imax model for percent inhibition of calcium-ionophore-",
    "stimulated ex vivo leukotriene B4 (LTB4) biosynthesis in whole blood as a",
    "function of the zileuton plasma concentration in adults with moderate",
    "asthma (Phase II Study M90-460, 600 mg qid or 800 mg bid; sponsor Abbott",
    "Laboratories NONMEM analysis summarised in the FDA NDA 020471 ORIG-1",
    "Biopharmaceutics / Pharmacokinetics Review, 1995). The typical Imax is",
    "fixed at 100%; IC50 0.43 ug/mL and Hill coefficient 0.82; exponential",
    "inter-individual variability on Imax, IC50 and the Hill coefficient. The residual error has SD proportional to",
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
    "Analyses Reports', Phase II Study (M90-460), review p. 152 (PDF p. 430)",
    "text and review p. 153 (PDF p. 431) Table 98 'PD Analysis Results -",
    "NONMEM Estimates' (sponsor analysis; model as in the meta-analysis,",
    "review pp. 150-151).",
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
        "FDA_1996_zileuton_m90460 (same study)."
      ),
      source_name = "C"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "20-64 years",
    weight_range = "60.8-115 kg (mean 79.2 +/- 13.2 kg)",
    height_range = "162.6-190.5 cm",
    sex_female_pct = 20.7,
    disease_state = "Adults with moderate asthma",
    dose_range = "Oral zileuton 600 mg qid (14 patients) or 800 mg bid (15 patients)",
    regions = "United States (multicenter)",
    notes = paste(
      "LTB4 inhibition was assayed on the blood samples of the 29-patient PK",
      "subset of Phase II Study M90-460 (review p. 152); the number of PD",
      "observations is not printed. The %I versus concentration plot showed",
      "no hysteresis (direct relationship). Fitted by the sponsor."
    )
  )

  paper_specific_compartments <- c("ltb4_inhibition")

  ini({
    limax <- fixed(log(100))
    label("Typical maximum percent inhibition of LTB4 biosynthesis Imax (%)") # Table 98 (review p. 153, PDF p. 431): Imax = 100% (fixed)
    lic50 <- log(0.43)
    label("Zileuton plasma concentration giving half-maximal inhibition IC50 (ug/mL)") # Table 98: IC50 = 0.43 ug/mL (16.2% RSE)
    hill <- 0.82
    label("Sigmoidicity (Hill) coefficient gamma (unitless)") # Table 98: gamma = 0.82 (11.0% RSE)

    # Exponential IIV; printed %CV = sqrt(omega^2) x 100, as in the meta-analysis.
    etalimax ~ 0.016641 # Table 98: Imax IIV 12.9 (95% CI 0-18.5%); 0.129^2
    etalic50 ~ 0.331776 # Table 98: IC50 IIV 57.6% (95% CI 0-107.7%); 0.576^2
    etahill ~ 0.190096 # Table 98: gamma IIV 43.6% (95% CI 0-65.3%); 0.436^2

    # Residual: I = f + H(f) * eps with H(f) = (100 - f) * f (review p. 151;
    # the M90-460 analysis followed the meta-analysis report, review p. 152).
    # 'Residual CV' is read as the CV at f = 50%, where the variability peaks,
    # so SD(f) = 2 * propSd * f * (1 - f / 100).
    propSd <- 0.250
    label("Residual CV at a predicted inhibition of 50% (fraction)") # Table 98: Residual CV = 25.0%
  })

  model({
    imax <- exp(limax + etalimax)
    ic50 <- exp(lic50 + etalic50)
    hill_i <- hill * exp(etahill)

    ltb4_inhibition <- imax * CP_ZILEUTON_UGML^hill_i /
      (ic50^hill_i + CP_ZILEUTON_UGML^hill_i)

    sd_ltb4 <- abs(2 * propSd * ltb4_inhibition * (1 - ltb4_inhibition / 100))
    ltb4_inhibition ~ add(sd_ltb4)
  })
}
