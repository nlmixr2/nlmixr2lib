FDA_1996_zileuton_m90460 <- function() {
  description <- paste(
    "One-compartment population PK model for oral zileuton with first-order",
    "absorption and first-order elimination in adults with moderate asthma",
    "(Phase II Study M90-460, 600 mg qid or 800 mg bid; sponsor Abbott",
    "Laboratories NONMEM analysis summarised in the FDA NDA 020471 ORIG-1",
    "Biopharmaceutics / Pharmacokinetics Review, 1995). Apparent clearance",
    "CL/F is proportional to body weight (0.43 L/h/kg); Vd/F 29.10 L; ka",
    "0.33 1/h. Exponential inter-individual variability on ka, Vd/F and CL/F.",
    "The review prints the residual error only as CVs at two concentrations",
    "(146.8% at 0.5 ug/mL, 75.5% at 5.0 ug/mL); it is encoded as a combined",
    "additive + proportional error that reproduces both values exactly."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Biopharmaceutics / Pharmacokinetics Review, NDA 020471 (NDA 20-471) ORIG-1,",
    "Zyflo (zileuton) tablets, Abbott Laboratories; reviewers Venkata Ramana K.",
    "Sista, Ph.D., Bradley Gillespie, Pharm.D., and Ene Ette, Ph.D.; review",
    "dated 1995-08-23; NDA approved 1996-12-09. Section 'Zileuton Population",
    "Analyses Reports', Phase II Study (M90-460), review p. 152 (PDF p. 430)",
    "text and review p. 153 (PDF p. 431) Table 97 'Zileuton Population PK",
    "Parameters: NONMEM Estimates' (sponsor analysis).",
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
        "Baseline, time-fixed. CL/F = P * WT with P = 0.43 L/h/kg (Table 97",
        "unit L/h/kg; review p. 152: 'Weight was a predictor of CL', analysis",
        "carried out 'as per the meta-analysis report', where CL = P*WT).",
        "Analysis population weight 60.8-115 kg (mean 79.2 +/- 13.2 kg)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    n_observations = 335L,
    age_range = "20-64 years",
    weight_range = "60.8-115 kg (mean 79.2 +/- 13.2 kg)",
    height_range = "162.6-190.5 cm",
    sex_female_pct = 20.7,
    disease_state = "Adults with moderate asthma",
    dose_range = "Oral zileuton 600 mg qid (14 patients) or 800 mg bid (15 patients)",
    regions = "United States (multicenter)",
    notes = paste(
      "PK subset of 29 of the 145 patients of multicenter Phase II safety and",
      "efficacy Study M90-460 (6 female, 23 male; review p. 152). The review",
      "also states that 12 black and 26 white patients took part in the PK/PD",
      "arm, which does not add up to 29; the race split is therefore not",
      "recorded here. Fitted by the sponsor (one of the population analysis",
      "reports submitted with the NDA, review p. 150)."
    )
  )

  ini({
    lka <- log(0.33)
    label("First-order absorption rate constant ka (1/h)") # Table 97 (review p. 153, PDF p. 431): Ka = 0.33 1/h (19.8% RSE)
    lvc <- log(29.10)
    label("Apparent volume of distribution Vd/F (L)") # Table 97: Vd/F = 29.10 L (40.5% RSE)
    lcl <- log(0.43)
    label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Table 97: CL/F = 0.43 L/h/kg (6.5% RSE)

    # Exponential IIV; printed %CV = sqrt(omega^2) x 100 as in the meta-analysis.
    etalka ~ 0.123904 # Table 97: Ka IIV 35.2% (95% CI 0-61.0%); 0.352^2
    etalvc ~ 0.123201 # Table 97: Vd/F IIV 35.1% (95% CI 0-86.0%); 0.351^2
    etalcl ~ 0.048400 # Table 97: CL/F IIV 22.0% (95% CI 0-31.2%); 0.220^2

    # Residual error printed only as CV(0.5 ug/mL) = 146.8% and
    # CV(5.0 ug/mL) = 75.5%. Solving CV(C)^2 = propSd^2 + (addSd / C)^2 through
    # both points gives addSd^2 = (1.468^2 - 0.755^2) / (1/0.25 - 1/25) and
    # propSd^2 = 0.755^2 - addSd^2 / 25.
    propSd <- 0.7443
    label("Proportional residual error (fraction)") # Table 97: Residual error 146.8% at 0.5 ug/mL and 75.5% at 5.0 ug/mL (back-solved)
    addSd <- 0.6327
    label("Additive residual error (ug/mL)") # Table 97: Residual error 146.8% at 0.5 ug/mL and 75.5% at 5.0 ug/mL (back-solved)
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
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
