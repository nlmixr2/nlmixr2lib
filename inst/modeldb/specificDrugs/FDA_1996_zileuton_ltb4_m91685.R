FDA_1996_zileuton_ltb4_m91685 <- function() {
  description <- paste(
    "Direct sigmoid Imax model for percent inhibition of calcium-ionophore-",
    "stimulated ex vivo leukotriene B4 (LTB4) biosynthesis in whole blood as a",
    "function of the zileuton plasma concentration in adults with moderate",
    "asthma (Phase III Study M91-685, 400 or 600 mg qid; sponsor Abbott",
    "Laboratories NONMEM analysis summarised in the FDA NDA 020471 ORIG-1",
    "Biopharmaceutics / Pharmacokinetics Review, 1995). Imax is fixed at 100%,",
    "IC50 0.47 ug/mL and Hill coefficient 0.99 with exponential",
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
    "Analyses Reports', Phase III Study (M91-685), review pp. 153-154",
    "(PDF pp. 431-432) text and Table 99 'Study M91-685: PD Analysis Results -",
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
        "concentration predicted by a zileuton PK model of asthmatic",
        "patients, e.g. FDA_1996_zileuton_m90460."
      ),
      source_name = "C"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "18-53 years",
    weight_range = "54.4-107.0 kg",
    height_range = "154.9-185.4 cm",
    sex_female_pct = 38.1,
    race_ethnicity = c(White = 97.6, Black = 2.4),
    disease_state = "Adults with moderate asthma; nonsmokers or ex-smokers",
    dose_range = "Oral zileuton 400 mg qid or 600 mg qid (placebo arm also sampled)",
    regions = "United States",
    notes = paste(
      "PK/PD subset of Phase III Study M91-685 (401 patients: 132 on 400 mg qid,",
      "134 on 600 mg qid, 48 on placebo as printed). Of the 65 patients selected",
      "for PK/PD (20 on 600 mg qid, 24 on 400 mg qid, 21 on placebo), 42 were",
      "evaluable (16 female, 26 male; 1 black, 41 white; review pp. 153-154).",
      "Sex was suggested by generalized additive modelling but was not",
      "significant and was not selected by NONMEM. Fitted by the sponsor."
    )
  )

  paper_specific_compartments <- c("ltb4_inhibition")

  ini({
    limax <- fixed(log(100))
    label("Maximum percent inhibition of LTB4 biosynthesis Imax (%)") # Table 99 (review p. 154, PDF p. 432): Imax = 100% (fixed)
    lic50 <- log(0.47)
    label("Zileuton plasma concentration giving half-maximal inhibition IC50 (ug/mL)") # Table 99: IC50 = 0.47 ug/mL (12.6% RSE)
    hill <- 0.99
    label("Sigmoidicity (Hill) coefficient gamma (unitless)") # Table 99: gamma = 0.99 (8.2% RSE)

    # Exponential IIV; printed %CV = sqrt(omega^2) x 100, as in the meta-analysis
    # (IC50 0.360 -0.283/+0.285 on the omega^2 scale).
    etalic50 ~ 0.360000 # Table 99: IC50 IIV 60.0% (95% CI 27.7-80.3%); 0.600^2
    etahill ~ 0.160000 # Table 99: gamma IIV 40.0% (95% CI 26.0-50.2%); 0.400^2

    # Residual: I = f + H(f) * eps with H(f) = (100 - f) * f (review p. 151;
    # M91-685 was modelled 'as described under the Meta-Analysis', p. 154).
    # 'Residual CV' is read as the CV at f = 50%, where the variability peaks,
    # so SD(f) = 2 * propSd * f * (1 - f / 100).
    propSd <- 0.128
    label("Residual CV at a predicted inhibition of 50% (fraction)") # Table 99: Residual CV = 12.8%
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
