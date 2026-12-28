Straatmijer_2023_ustekinumab <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order subcutaneous ",
    "absorption for ustekinumab in adults with Crohn's disease starting ",
    "ustekinumab in routine care (Straatmijer 2023, Dutch ICC Registry). ",
    "No covariates; between-subject variability on CL and V; proportional ",
    "residual error. The paper used the model's individual predictions of ",
    "the week-8 and week-16 trough concentrations as the exposure driver ",
    "of the Straatmijer_2023_ustekinumab_biorem_* logistic ",
    "exposure-response models."
  )
  reference <- paste(
    "Straatmijer T, Biemans VBC, Moes DJAR, Hoentjen F, ter Heine R,",
    "Maljaars PWJ, Theeuwen R, Pierik M, Duijvestein M, van der Meulen-de",
    "Jong AE; Dutch Initiative on Crohn and Colitis (ICC). Ustekinumab Trough Concentrations Are Associated with",
    "Biochemical Outcomes in Patients with Crohn's Disease. Dig Dis Sci.",
    "2023;68(6):2647-2657. doi:10.1007/s10620-023-07822-7.",
    sep = " "
  )
  vignette <- "Straatmijer_2023_ustekinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "ustekinumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ustekinumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 90L,
    n_studies = 1L,
    n_observations = "265 ustekinumab serum concentrations (model-building cohort); 108 concentrations in 34 patients of the external validation cohort",
    age_range = "mean 41 years (SD 14), whole cohort of 124",
    sex_female_pct = 62.1,
    bmi = "mean 23.8 kg/m^2 (SD 5.5), whole cohort of 124",
    weight_range = "not reported",
    race_ethnicity = "not reported (Dutch cohort)",
    disease_state = "Active Crohn's disease (biochemical or endoscopic activity) starting ustekinumab; 96% previously exposed to at least one anti-TNF agent and 44% to vedolizumab",
    dose_range = "Weight-tiered IV induction (260 mg below 55 kg, 390 mg for 55-85 kg, 520 mg above 85 kg), 90 mg SC at week 8, then 90 mg SC every 8 weeks (84%) or every 12 weeks (13%); a few patients were intensified to every 4 or 6 weeks",
    regions = "Netherlands (four academic centres of the Initiative on Crohn and Colitis Registry)",
    notes = paste0(
      "Prospective observational registry. The PK model was built on ",
      "90 patients from three centres and externally validated by a ",
      "prediction-corrected VPC on 34 patients from two centres; ",
      "baseline characteristics are reported for all 124 patients only ",
      "(Straatmijer 2023 Table 1). Antidrug antibodies (radioimmunoassay) ",
      "were undetectable in all 113 tested patients. Serum ustekinumab ",
      "was measured by ELISA at Sanquin. The Methods state the model was ",
      "'based on' the registry concentrations and the FDA clinical ",
      "pharmacology review, without saying how the review entered the fit; ",
      "every Table 2 parameter carries an RSE and a bootstrap CI, so all ",
      "are treated as estimated."
    )
  )

  ini({
    # Straatmijer 2023 Table 2, 'Final model' column (bootstrap medians and
    # 95% CIs in the same table). Time unit is day: CL is printed in L/day.
    lka <- log(0.146); label("First-order SC absorption rate constant (1/day)") # Table 2 'Ka' = 0.146 (RSE 10%); unit not printed, 1/day from the L/day clearance
    lcl <- log(0.297); label("Clearance (L/day)") # Table 2 'CL (L/day)' = 0.297 (RSE 15%)
    lvc <- log(6.06); label("Volume of distribution (L)") # Table 2 'Vd (L)' = 6.06 (RSE 22%)
    lfdepot <- log(0.883); label("SC bioavailability (fraction)") # Table 2 'F1' = 0.883 (RSE 13%)

    etalcl ~ 0.050245 # Table 2 IIV 'CL (CV%)' = 22.7; variance = log(1 + 0.227^2); shrinkage 29%
    etalvc ~ 0.086178 # Table 2 IIV 'Vd (CV%)' = 30; variance = log(1 + 0.30^2); shrinkage 46%

    propSd <- 0.4648; label("Proportional residual error (fraction)") # Table 2 'Proportional (CV %)' = 46.48 (RSE 12%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- exp(lfdepot)

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
