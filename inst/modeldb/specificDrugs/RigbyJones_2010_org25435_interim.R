RigbyJones_2010_org25435_interim <- function() {
  description <- paste(
    "Interim three-compartment intravenous population PK model for the",
    "water-soluble amino-acid-ester anaesthetic Org 25435 in healthy male",
    "volunteers (Rigby-Jones 2010, Table 2). Fitted to the short (1 minute)",
    "infusion data only and used to drive the target-controlled infusion",
    "(TCI) stage of the study. All structural parameters (clearances and",
    "volumes) scale in direct proportion to body weight. This is a",
    "typical-value model: Table 2 reports only the typical values and their",
    "standard errors, with no inter-individual variance components and no",
    "residual-error model, so there are no etas and propSd is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Rigby-Jones AE, Sneyd JR, Vohra P, Bryan P, Cole M. (2010).",
    "First administration to man of Org 25435, an intravenous anaesthetic:",
    "A Phase 1 Clinical Trial. BMC Anesthesiol 10:10.",
    "doi:10.1186/1471-2253-10-10.",
    sep = " "
  )
  vignette <- "RigbyJones_2010_org25435"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All clearances and volumes scale in direct proportion to body",
        "weight (the ini values are weight-normalised, e.g. mL/kg/min); the",
        "model() applies the subject's weight linearly. Mean weight of the",
        "cohort was 75.2 kg (Results)."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "mean 27.7 years (SD 4.8)",
    weight_range = "mean 75.2 kg (SD 7.6)",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers.",
    dose_range = "0.25-4 mg/kg intravenously over 1 minute (short infusion study)",
    regions = "United Kingdom (single-centre Phase 1 unit, Plymouth)",
    notes = paste(
      "Interim model fitted to the short-infusion arm (18 subjects; subject",
      "10 was excluded for an interrupted infusion). Demographics from",
      "Results: age 27.7 +/- 4.8 years, weight 75.2 +/- 7.6 kg, BMI",
      "23.6 +/- 2.1 kg/m2 (means +/- SD, all 26 study participants)."
    )
  )

  ini({
    # Table 2 'CL mL kg-1 min-1' = 7.99 (SE 0.0241); weight-proportional.
    lcl <- log(7.99)
    label("Clearance, weight-normalised (mL/kg/min)")

    # Table 2 'Q2 mL kg-1 min-1' = 68.7 (SE 2.97); distribution clearance to
    # the rapidly equilibrating peripheral compartment (peripheral1).
    lq <- log(68.7)
    label("Inter-compartmental clearance to peripheral1, weight-normalised (mL/kg/min)")

    # Table 2 'Q3 mL kg-1 min-1' = 9.33 (SE 0.506); distribution clearance to
    # the slowly equilibrating peripheral compartment (peripheral2).
    lq2 <- log(9.33)
    label("Inter-compartmental clearance to peripheral2, weight-normalised (mL/kg/min)")

    # Table 2 'V1 mL/kg' = 57.7 (SE 3.46); central volume.
    lvc <- log(57.7)
    label("Central volume, weight-normalised (mL/kg)")

    # Table 2 'V2 mL/kg' = 335 (SE 9.90); rapid peripheral volume.
    lvp <- log(335)
    label("Rapid peripheral (peripheral1) volume, weight-normalised (mL/kg)")

    # Table 2 'V3 mL/kg' = 993 (SE 26.8); slow peripheral volume.
    lvp2 <- log(993)
    label("Slow peripheral (peripheral2) volume, weight-normalised (mL/kg)")

    # Table 2 reports no residual-error model for the interim fit. Rather
    # than invent a variance, the residual error is fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual error SD; not reported by the source (fraction)")
  })

  model({
    # Weight-proportional structural parameters. exp(l*) is the
    # weight-normalised value (mL/kg or mL/kg/min); multiply by body weight
    # and divide by 1000 to convert mL to L (clearances L/min, volumes L).
    cl <- exp(lcl) * WT / 1000
    q <- exp(lq) * WT / 1000
    q2 <- exp(lq2) * WT / 1000
    vc <- exp(lvc) * WT / 1000
    vp <- exp(lvp) * WT / 1000
    vp2 <- exp(lvp2) * WT / 1000

    # Micro-constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # ODE system (amounts in mg). Intravenous administration only; infusions
    # are supplied through the event table's rate or dur.
    d/dt(central) <- -(kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # central is in mg and vc in L, so central / vc is mg/L; multiply by
    # 1000 for ng/mL (the units of the assay and of Figure 4).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
