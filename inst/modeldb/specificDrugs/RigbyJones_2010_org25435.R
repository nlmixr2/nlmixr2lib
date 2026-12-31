RigbyJones_2010_org25435 <- function() {
  description <- paste(
    "Final four-compartment intravenous population PK model for the",
    "water-soluble amino-acid-ester anaesthetic Org 25435 in healthy male",
    "volunteers (Rigby-Jones 2010, Table 3). Fitted to the combined short",
    "(1 minute) infusion and 30-minute target-controlled infusion data. A",
    "four-compartment mamillary model described the data significantly",
    "better than a three-compartment model; all structural parameters",
    "(clearances and volumes) scale in direct proportion to body weight.",
    "Inter-individual variability was retained on CL, Q3, Q4, V3 and V4",
    "(reported as CV%), and residual error is proportional.",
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
        "model() applies the subject's weight linearly. A four-compartment",
        "model in which the structural parameters increased in proportion to",
        "body weight performed better than one in which CL was not",
        "weight-normalised (Results, Population modelling)."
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
    ),
    peripheral3 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "mean 27.7 years (SD 4.8)",
    weight_range = "mean 75.2 kg (SD 7.6)",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers.",
    dose_range = paste(
      "0.25-4 mg/kg intravenously over 1 minute (short infusion) and",
      "titrated 30-minute target-controlled infusions, total 5.8-20 mg/kg"
    ),
    regions = "United Kingdom (single-centre Phase 1 unit, Plymouth)",
    notes = paste(
      "Final model based on 18 short (1 minute) infusions and 7",
      "target-controlled (30 minute) infusions (Table 3 caption).",
      "Demographics from Results: age 27.7 +/- 4.8 years, weight",
      "75.2 +/- 7.6 kg, BMI 23.6 +/- 2.1 kg/m2 (means +/- SD)."
    )
  )

  ini({
    # Table 3 'CL mL kg-1 min-1' = 8.31 (95% CI 7.23-9.39); weight-proportional.
    lcl <- log(8.31)
    label("Clearance, weight-normalised (mL/kg/min)")

    # Table 3 'Q2 mL kg-1 min-1' = 13.7; distribution clearance to the rapidly
    # equilibrating peripheral compartment (peripheral1). No CV% reported.
    lq <- log(13.7)
    label("Inter-compartmental clearance to peripheral1, weight-normalised (mL/kg/min)")

    # Table 3 'Q3 mL kg-1 min-1' = 62.8 (95% CI 30.3-95.3); distribution
    # clearance to the slower equilibrating peripheral compartment (peripheral2).
    lq2 <- log(62.8)
    label("Inter-compartmental clearance to peripheral2, weight-normalised (mL/kg/min)")

    # Table 3 'Q4 mL kg-1 min-1' = 12.4 (95% CI 7.47-17.3); distribution
    # clearance to the slowest equilibrating peripheral compartment (peripheral3).
    lq3 <- log(12.4)
    label("Inter-compartmental clearance to peripheral3, weight-normalised (mL/kg/min)")

    # Table 3 'V1 mL kg-1' = 38.7 (95% CI 18.9-58.5); central volume. No CV%.
    lvc <- log(38.7)
    label("Central volume, weight-normalised (mL/kg)")

    # Table 3 'V2 mL kg-1' = 56.2; rapid peripheral volume. No CV% reported.
    lvp <- log(56.2)
    label("Rapid peripheral (peripheral1) volume, weight-normalised (mL/kg)")

    # Table 3 'V3 mL kg-1' = 642 (95% CI 393-891); slower peripheral volume.
    lvp2 <- log(642)
    label("Slower peripheral (peripheral2) volume, weight-normalised (mL/kg)")

    # Table 3 'V4 mL kg-1' = 1380 (95% CI 1137-1624); slowest peripheral volume.
    lvp3 <- log(1380)
    label("Slowest peripheral (peripheral3) volume, weight-normalised (mL/kg)")

    # IIV reported as CV% in Table 3; the paper defines CV% as the square root
    # of the variance of the eta variable, so variance = (CV%/100)^2.
    etalcl ~ 0.097969 # Table 3 'CL' CV% = 31.3; 0.313^2
    etalq2 ~ 0.376996 # Table 3 'Q3' CV% = 61.4; 0.614^2
    etalq3 ~ 0.125316 # Table 3 'Q4' CV% = 35.4; 0.354^2
    etalvp2 ~ 0.469225 # Table 3 'V3' CV% = 68.5; 0.685^2
    etalvp3 ~ 0.007225 # Table 3 'V4' CV% = 8.5; 0.085^2

    # Table 3 'Residual variability %' = 20.3 (95% CI 13.9-25.1); proportional.
    propSd <- 0.203
    label("Proportional residual error (fraction)")
  })

  model({
    # Weight-proportional structural parameters. exp(l*) is the
    # weight-normalised value (mL/kg or mL/kg/min); multiply by body weight
    # and divide by 1000 to convert mL to L (clearances L/min, volumes L).
    cl <- exp(lcl + etalcl) * WT / 1000
    q <- exp(lq) * WT / 1000
    q2 <- exp(lq2 + etalq2) * WT / 1000
    q3 <- exp(lq3 + etalq3) * WT / 1000
    vc <- exp(lvc) * WT / 1000
    vp <- exp(lvp) * WT / 1000
    vp2 <- exp(lvp2 + etalvp2) * WT / 1000
    vp3 <- exp(lvp3 + etalvp3) * WT / 1000

    # Micro-constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    k14 <- q3 / vc
    k41 <- q3 / vp3

    # ODE system (amounts in mg). Intravenous administration only; infusions
    # are supplied through the event table's rate or dur.
    d/dt(central) <- -(kel + k12 + k13 + k14) * central +
      k21 * peripheral1 + k31 * peripheral2 + k41 * peripheral3
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(peripheral3) <- k14 * central - k41 * peripheral3

    # central is in mg and vc in L, so central / vc is mg/L; multiply by
    # 1000 for ng/mL (the units of the assay and of Figure 4).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
