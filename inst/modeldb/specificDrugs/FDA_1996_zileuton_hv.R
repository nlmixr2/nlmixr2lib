FDA_1996_zileuton_hv <- function() {
  description <- paste(
    "One-compartment population PK model for oral zileuton with first-order",
    "absorption and first-order elimination in healthy adult male volunteers",
    "(FDA NDA 020471 ORIG-1 Biopharmaceutics / Pharmacokinetics Review, 1995;",
    "fitted by the FDA pharmacokineticist with NONMEM FOCE on plasma data from",
    "68 randomly selected subjects of the five Phase I studies pooled in the",
    "sponsor's LTB4 meta-analysis). Apparent clearance CL/F is proportional to",
    "body weight (0.52 L/h/kg); apparent volume Vd/F (30.20 L) and the",
    "absorption rate constant (0.21 1/h) carry no covariates. Exponential",
    "inter-individual variability on ka, Vd/F and CL/F; proportional residual",
    "error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Biopharmaceutics / Pharmacokinetics Review, NDA 020471 (NDA 20-471) ORIG-1,",
    "Zyflo (zileuton) tablets, Abbott Laboratories; reviewers Venkata Ramana K.",
    "Sista, Ph.D., Bradley Gillespie, Pharm.D., and Ene Ette, Ph.D.; review",
    "dated 1995-08-23; NDA approved 1996-12-09. Section 'Zileuton Population",
    "Analyses Reports', Meta-Analysis, review p. 151 (PDF p. 429) text and",
    "review p. 152 (PDF p. 430) Table 96 'Zileuton Population PK Parameters:",
    "NONMEM Estimates' (FDA reviewer analysis).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/97/020471Orig1s000rev.pdf.",
    sep = " "
  )
  vignette <- "FDA_1996_zileuton"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "zileuton", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "zileuton", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline, time-fixed. CL/F = P * WT with P = 0.52 L/h/kg, i.e. CL/F is",
        "strictly proportional to body weight with no reference weight (review",
        "p. 151: 'CL was proportional to body weight (i.e. CL = P*WT; where P is",
        "the typical population value for CL)'; weight explained 12% of the",
        "variability in CL). Analysis population weight 73.65 +/- 9.55 kg."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 5L,
    age_range = "25.6 +/- 5.2 years (mean +/- SD)",
    weight_range = "73.65 +/- 9.55 kg (mean +/- SD)",
    height_range = "176.84 +/- 7.89 cm (mean +/- SD)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 89.7, Black = 10.3),
    disease_state = "Healthy adult male volunteers",
    dose_range = paste(
      "Oral zileuton 100-800 mg single doses and 200 mg qid, 400 mg tid, 800 mg",
      "bid, 600 mg tid (q8h) and 600 mg qid (q6h) multiple doses for up to 14",
      "days (Studies M87-046, M88-172, M88-173, M89-346 and M89-366)."
    ),
    regions = "United States",
    notes = paste(
      "Fitted by the FDA pharmacokineticist (not the sponsor) with NONMEM FOCE",
      "on plasma concentrations from 68 subjects randomly selected from all five",
      "Phase I studies of the sponsor's LTB4 meta-analysis (review p. 151);",
      "7 black and 61 white, all male. No race effect; sex could not be tested;",
      "no covariate predicted Vd/F. Age range of the meta-analysis data set was",
      "18-45 years (review p. 154 comments)."
    )
  )

  ini({
    lka <- log(0.21)
    label("First-order absorption rate constant ka (1/h)") # Table 96 (review p. 152, PDF p. 430): Ka = 0.21 1/h (8.2% RSE)
    lvc <- log(30.20)
    label("Apparent volume of distribution Vd/F (L)") # Table 96: Vd/F = 30.20 L (15.2% RSE)
    lcl <- log(0.52)
    label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Table 96: CL/F = 0.52 L/h/kg (4.0% RSE); CL = P*WT (review p. 151)

    # IIV modelled exponentially; the printed %CV is sqrt(omega^2) x 100 (the
    # 95% CIs are symmetric on the omega^2 scale, e.g. ka 0.546 +/- 0.370).
    etalka ~ 0.546121 # Table 96: Ka IIV 73.9% (95% CI 42.0-95.7%); 0.739^2
    etalvc ~ 0.659344 # Table 96: Vd/F IIV 81.2% (95% CI 47.2-104.6%); 0.812^2
    etalcl ~ 0.058564 # Table 96: CL/F IIV 24.2% (95% CI 19.6-28.1%); 0.242^2

    propSd <- 0.530
    label("Proportional residual error (fraction)") # Table 96: Residual error 53.0% (95% CI 46.5-58.8%); proportional (review p. 151)
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * WT

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
