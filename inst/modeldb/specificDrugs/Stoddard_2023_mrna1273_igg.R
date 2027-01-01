Stoddard_2023_mrna1273_igg <- function() {
  description <- "Two-stage (production then memory phase) population kinetic model of the anti-SARS-CoV-2 spike binding IgG titer after the second 100-ug dose of the mRNA-1273 (Moderna) COVID-19 vaccine in healthy adults (Stoddard 2023, supplementary IgG model). First-order (self-amplifying) antibody production for an individual duration Tin after the second dose, first-order elimination throughout, the titer at the second dose as the initial condition, and age-group and initial-titer effects on the elimination rate and the production duration."
  reference <- paste(
    "Stoddard M, Yuan L, Sarkar S, Mangalaganesh S, Nolan RP, Bottino D,",
    "Hather G, Hochberg NS, White LF, Chakravarty A. Heterogeneity in",
    "Vaccinal Immunity to SARS-CoV-2 Can Be Addressed by a Personalized",
    "Booster Strategy. Vaccines (Basel). 2023;11(4):806.",
    "doi:10.3390/vaccines11040806. Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Stoddard_2023_mrna1273"
  units <- list(
    time = "day",
    dosing = "none (no dosing records; the second vaccine dose is time zero)",
    concentration = "IgG binding titer (units of the source dataset; see covariate notes)"
  )

  paper_specific_compartments <- c("antibody")
  paper_specific_parameters <- c("ltprod")

  compartmentData <- list(
    antibody = list(
      analyte = "anti-SARS-CoV-2 spike binding IgG",
      units = "IgG binding titer",
      specimen = "serum",
      verified = FALSE
    )
  )

  covariateData <- list(
    SARS_IGG_TITER_BL = list(
      description = "Anti-SARS-CoV-2 spike binding IgG titer at the model's time zero (the day of the second vaccine dose)",
      units = "(reciprocal dilution)",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition of the antibody state and an uncentred linear covariate on the log-scale elimination rate and production duration (Monolix default form, log(p) = log(p_pop) + beta * initial + eta). Stoddard 2023 does not state the IgG assay or its units, and the supplementary IgG VPC (Figure S6) reproduces the nAb VPC of Figure 1, so the scale cannot be read from the paper. The coefficients (about -3e-6 per unit) are only meaningful on a scale of order 1e5 at the second dose, which is the ELISA end-point titer scale reported for the same participants (Jackson 2020; Anderson 2020). The covariate effects scale with the units, so supply the titer on that scale.",
      source_name = "initial"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the trial's age groups, derived in model(): 18-55 years (reference), 56-70 years (AGE >= 56 and AGE < 71) and > 70 years (AGE >= 71). Stoddard 2023 Table S1 rows 'age 56-70' and 'age >70'.",
      source_name = "age group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "Adults in three age groups: 18-55, 56-70 and > 70 years (Table S1)",
    disease_state = "Healthy, SARS-CoV-2-naive, immunocompetent adults (immunocompromised status was an exclusion criterion)",
    dose_range = "mRNA-1273 100 ug intramuscular, two doses 28 days apart; the model starts at the second dose",
    regions = "United States",
    notes = "Phase 1 mRNA-1273 trial, the same participants as the nAb model (Stoddard 2023 Section 2.1); IgG measured through day 90 after the second dose. The paper reports no further demographics."
  )

  ini({
    # Stoddard 2023 Supplementary Table S1 (Monolix, all parameters log-normal).
    lkpro <- log(0.57)
    label("First-order antibody production rate constant kp during the production phase (1/day)") # Table S1 'kp, pop' = 0.57 1/days
    lkel <- log(0.012)
    label("First-order antibody elimination rate constant kel, age 18-55 years at zero initial titer (1/day)") # Table S1 'kel, pop' = 0.012 1/days
    ltprod <- log(4.54)
    label("Duration of the antibody production phase Tin, age 18-55 years at zero initial titer (day)") # Table S1 'Tin, pop' = 4.54 days

    # Covariate coefficients, additive on the log scale of the parameter.
    cov_age_56_70_kel <- 0.95
    label("Log-scale effect of age 56-70 years on kel (unitless)") # Table S1 'beta kel, age 56-70' = 0.95
    cov_age_gt70_kel <- 0.54
    label("Log-scale effect of age > 70 years on kel (unitless)") # Table S1 'beta kel, age >70' = 0.54 (first of the two rows so labelled)
    cov_sars_igg_titer_bl_kel <- -0.0000026
    label("Log-scale effect of the initial IgG titer on kel; per unit of IgG titer (unitless)") # Table S1 'beta kel, initial' = -0.0000026
    cov_age_56_70_tprod <- 0.52
    label("Log-scale effect of age 56-70 years on Tin (unitless)") # Table S1 'beta Tin, age 56-70' = 0.52
    cov_age_gt70_tprod <- 0.29
    label("Log-scale effect of age > 70 years on Tin (unitless)") # Table S1 second row labelled 'beta kel, age >70' = 0.29, read as 'beta Tin, age >70' (see vignette)
    cov_sars_igg_titer_bl_tprod <- -0.0000038
    label("Log-scale effect of the initial IgG titer on Tin; per unit of IgG titer (unitless)") # Table S1 'beta Tin, initial' = -0.0000038

    # IIV: Table S1 reports the SD of the random effects (log scale).
    etalkpro ~ 0.0225 # Table S1 omega_kp 0.15 (0.15^2 = 0.0225)
    etalkel + etaltprod ~ c(0.0784, 0.0378, 0.0225) # Table S1 omega_kel 0.28 (0.0784), omega_Tin 0.15 (0.0225), 'corr kel,Tin' 0.9 (0.9 * 0.28 * 0.15 = 0.0378)

    propSd <- 0.3
    label("Proportional residual error (fraction)") # Table S1 'b' = 0.3, coefficient of proportional error
  })

  model({
    age_56_70 <- (AGE >= 56) * (AGE < 71)
    age_gt70 <- (AGE >= 71)

    kpro <- exp(lkpro + etalkpro)
    kel <- exp(lkel + cov_age_56_70_kel * age_56_70 + cov_age_gt70_kel * age_gt70 +
      cov_sars_igg_titer_bl_kel * SARS_IGG_TITER_BL + etalkel)
    tprod <- exp(ltprod + cov_age_56_70_tprod * age_56_70 + cov_age_gt70_tprod * age_gt70 +
      cov_sars_igg_titer_bl_tprod * SARS_IGG_TITER_BL + etaltprod)

    # Section 2.1, first-order production model: dA/dt = kp*A - kel*A for
    # t < T, dA/dt = -kel*A for t >= T, with A(0) the titer on the day of the
    # second dose.
    antibody(0) <- SARS_IGG_TITER_BL
    d/dt(antibody) <- kpro * antibody * (t < tprod) - kel * antibody

    thalf <- log(2) / kel

    Cc <- antibody
    Cc ~ prop(propSd)
  })
}
