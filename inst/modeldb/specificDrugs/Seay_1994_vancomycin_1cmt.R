Seay_1994_vancomycin_1cmt <- function() {
  description <- paste(
    "One-compartment IV-infusion population PK model for vancomycin in",
    "neonates (Seay 1994, clinical one-compartment alternative). Uses the",
    "same gestational-age and dopamine covariates identified during",
    "two-compartment model development (n = 192 NICU neonates, 520 serum",
    "concentrations) and showed equivalent prospective predictive",
    "performance in 30 validation neonates. Clearance scales linearly with",
    "body weight and is multiplied by 0.455 with concurrent dopamine",
    "exposure and by 0.656 for gestational age <= 32 weeks; central volume",
    "scales linearly with body weight (0.496 L/kg). Companion",
    "two-compartment model: Seay_1994_vancomycin_2cmt.",
    sep = " "
  )
  reference <- paste(
    "Seay RE, Brundage RC, Jensen PD, Schilling CG, Edgren BE.",
    "Population pharmacokinetics of vancomycin in neonates.",
    "Clin Pharmacol Ther. 1994;56(2):169-175.",
    "doi:10.1038/clpt.1994.120.",
    sep = " "
  )
  vignette <- "Seay_1994_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at initial vancomycin dosing",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Seay 1994 Table I: original group (n = 192) mean 1480 +/- 1050 g",
        "(range 390-4350 g; 0.39-4.35 kg); validation group (n = 30) mean",
        "1305 +/- 846 g (range 543-3738 g). Enters CL and Vd linearly in",
        "kg (Results p. 171)."
      ),
      source_name = "WT"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Seay 1994 Table I: original group (n = 192) mean 29.6 +/- 5.2 weeks",
        "(range 22-42; Table I header misprints unit as 'days', Abstract",
        "and text confirm weeks); validation group (n = 30) mean 27.6 +/-",
        "4.7 weeks (range 22-40). Dichotomised inside model() at GA <= 32",
        "weeks (Results p. 171: z2 = 1 if gestational age <= 32 weeks, else",
        "z2 = 0)."
      ),
      source_name = "GA"
    ),
    CONMED_DOPAMINE = list(
      description = "Concomitant dopamine exposure indicator (1 = exposed to dopamine, 0 = not exposed)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concurrent dopamine exposure)",
      notes = paste(
        "Seay 1994 Results p. 171: z1 = 1 if exposed to dopamine, else",
        "z1 = 0; multiplies CL by 0.455. 39 of 192 neonates in the original",
        "group and 4 of 30 in the validation group received concurrent",
        "low-dose dopamine (5-10 ug/kg/min, Discussion p. 173)."
      ),
      source_name = "z1"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age - screened but not retained",
      units = "days",
      type = "continuous",
      notes = "Screened during two-compartment model development (Methods p. 170); not retained."
    ),
    SEXF = list(
      description = "Biological sex (1 = female) - screened but not retained",
      units = "(binary)",
      type = "binary",
      notes = "111 of 192 neonates (57.8%) were female (Results p. 171); screened and not retained."
    ),
    WT_BIRTH = list(
      description = "Birth weight - screened but not retained",
      units = "kg",
      type = "continuous",
      notes = "Collected (Methods p. 170) and screened; not retained over dosing weight."
    ),
    HT_BIRTH = list(
      description = "Length - screened but not retained",
      units = "cm",
      type = "continuous",
      notes = "Collected (Methods p. 170) and screened; not significant."
    ),
    CREAT = list(
      description = "Serum creatinine - screened but not retained",
      units = "mg/dL",
      type = "continuous",
      notes = "Collected (Methods p. 170) and screened; not significant."
    ),
    BUN = list(
      description = "Blood urea nitrogen - screened but not retained",
      units = "mg/dL",
      type = "continuous",
      notes = "Collected (Methods p. 170) and screened; not significant."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 192L,
    n_studies = 2L,
    age_range = "postnatal age 1-73 days; gestational age 22-42 weeks",
    age_mean = "postnatal age 14.5 +/- 11.4 days; gestational age 29.6 +/- 5.2 weeks (Table I, n = 192)",
    weight_range = "0.39-4.35 kg (390-4350 g)",
    weight_mean = "1.48 +/- 1.05 kg (1480 +/- 1050 g, Table I, n = 192)",
    sex_female_pct = 57.8,
    race_ethnicity = c(White = 76.6, Other = 23.4),
    disease_state = paste(
      "Neonatal intensive care unit (NICU) patients, predominantly very low",
      "birth weight premature neonates, receiving intravenous vancomycin for",
      "suspected or confirmed Gram-positive infections"
    ),
    dose_range = paste(
      "7.5, 10, 12, or 15 mg/kg IV infused over 1 h by syringe pump every",
      "8 to 24 h (original cohort); 7 to 16 mg/kg IV every 8 to 24 h",
      "(prospective validation cohort)"
    ),
    regions = "United States (Minneapolis Children's Medical Center and Children's Hospital of St. Paul, Minnesota)",
    n_concentrations = 520L,
    validation_cohort = paste(
      "30 consecutive NICU neonates at MCMC (June-August 1991): GA 27.6",
      "+/- 4.7 weeks (range 22-40), PNA 16 +/- 13.7 days (range 1-53),",
      "dosing weight 1305 +/- 846 g (range 543-3738)"
    ),
    notes = paste(
      "Same patient cohort as Seay_1994_vancomycin_2cmt (Table I, n = 192",
      "original, n = 30 validation). Model building was conducted with the",
      "two-compartment model, and the significant covariates (GA <= 32",
      "weeks and concurrent dopamine) were applied to this one-compartment",
      "fit for clinical simplicity (Results p. 171). Standard errors and",
      "95% CIs were not tabulated for the one-compartment model. Assays:",
      "TDx, EMIT, ACA (CV < 7%). Fitted in NONMEM version III level 1.2."
    )
  )

  ini({
    # Structural parameters (Seay 1994 Abstract p. 169 and Results p. 171).
    # CL (L/h) = 0.0626 * WT * 0.455^z1 * 0.656^z2
    # Vd (L)   = 0.496 * WT
    # where z1 = CONMED_DOPAMINE and z2 = (GA <= 32).
    lcl <- log(0.0626); label("Clearance per kg in neonates with GA > 32 weeks and no dopamine (L/h/kg)") # Abstract p. 169 and Results p. 171: CL (L/hr) = 0.0626 * WT * 0.455^z1 * 0.656^z2
    cov_conmed_dopamine_cl <- 0.455; label("Multiplicative factor on CL for concurrent dopamine exposure (unitless)") # Abstract p. 169 and Results p. 171: z1 = 1 if exposed to dopamine, factor 0.455
    cov_ga_cl <- 0.656; label("Multiplicative factor on CL for gestational age <= 32 weeks (unitless)") # Abstract p. 169 and Results p. 171: z2 = 1 if GA <= 32 weeks, factor 0.656
    lvc <- log(0.496); label("Central volume of distribution per kg (L/kg)") # Abstract p. 169 and Results p. 171: Vd (L) = 0.496 * WT

    # Inter-individual variability (Seay 1994 Results p. 171).
    # Encoded as log-normal exp(eta) with omega^2 = log(1 + CV^2) matching
    # the reported %CV while guaranteeing positive individual CL and Vc.
    etalcl ~ log(1 + 0.362^2)  # Results p. 171: 'The variability (%CV) of clearance and volume of distribution was 36.2% and 19.3%, respectively'; omega^2 = 0.12314
    etalvc ~ log(1 + 0.193^2)  # Results p. 171: Vd variability 19.3% CV; omega^2 = 0.03657

    # Residual variability (Seay 1994 Results p. 171): additive Y = F + EPS.
    addSd <- 3.8; label("Additive residual error SD (ug/mL)") # Results p. 171: 'The standard deviation of residual variability was 3.8 ug/ml'
  })

  model({
    # 1. Derived covariate indicator (dichotomous GA breakpoint at 32 weeks)
    ga_le32 <- ifelse(GA <= 32, 1, 0)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * WT * (cov_conmed_dopamine_cl^CONMED_DOPAMINE) * (cov_ga_cl^ga_le32)
    vc <- exp(lvc + etalvc) * WT

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (IV infusion administered into central compartment)
    d/dt(central) <- -kel * central

    # 5. Observation and additive error (mg / L = ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
