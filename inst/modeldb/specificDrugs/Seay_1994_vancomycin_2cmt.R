Seay_1994_vancomycin_2cmt <- function() {
  description <- paste(
    "Two-compartment IV-infusion population PK model for vancomycin in",
    "neonates (Seay 1994, primary model). Developed from 520 routine serum",
    "concentrations in 192 NICU neonates (gestational age 22-42 weeks,",
    "dosing weight 390-4350 g) and prospectively validated in 30 additional",
    "neonates. Clearance scales linearly with body weight and is multiplied",
    "by 0.460 with concurrent dopamine exposure and by 0.643 for gestational",
    "age <= 32 weeks; central volume, intercompartmental clearance, and",
    "steady-state volume scale linearly with body weight, with peripheral",
    "volume derived as Vss - Vc. Companion one-compartment model:",
    "Seay_1994_vancomycin_1cmt.",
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
    ),
    peripheral1 = list(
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
        "1305 +/- 846 g (range 543-3738 g). Enters CL, Vc, Q, and Vss",
        "linearly in kg (Table IV)."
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
        "weeks (reference: GA > 32 weeks; n = 141 with GA <= 32 weeks and",
        "n = 51 with GA > 32 weeks in the original cohort)."
      ),
      source_name = "GA"
    ),
    CONMED_DOPAMINE = list(
      description = "Concomitant dopamine exposure indicator (1 = exposed to dopamine, 0 = not exposed)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concurrent dopamine exposure)",
      notes = paste(
        "Seay 1994 Results p. 171 and Table VI: 39 of 192 neonates in the",
        "original group (14 with GA > 32 weeks, 25 with GA <= 32 weeks) and",
        "4 of 30 in the validation group received concurrent low-dose",
        "dopamine (5-10 ug/kg/min, Discussion p. 173). Multiplies CL by",
        "0.460. Table IV footnote swaps z1 and z2 relative to Abstract",
        "p. 169, Results p. 171, and Table VI; arithmetic check against",
        "Table VI proves 0.460 applies to dopamine."
      ),
      source_name = "z1"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age - screened but not retained",
      units = "days",
      type = "continuous",
      notes = paste(
        "Seay 1994 Table I: original group mean 14.5 +/- 11.4 days (range",
        "1-73); validation group mean 16 +/- 13.7 days (range 1-53).",
        "Collected (Methods p. 170) and screened during forward inclusion;",
        "did not achieve delta-OFV > 6.6."
      )
    ),
    SEXF = list(
      description = "Biological sex (1 = female) - screened but not retained",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Seay 1994 Results p. 171: 111 of 192 neonates (57.8%) were female.",
        "Collected (Methods p. 170) and screened; not significant."
      )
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
      notes = "Collected (Methods p. 170) and screened; not significant in forward inclusion."
    ),
    BUN = list(
      description = "Blood urea nitrogen - screened but not retained",
      units = "mg/dL",
      type = "continuous",
      notes = "Collected (Methods p. 170) and screened; not significant in forward inclusion."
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
      "Demographics from Seay 1994 Table I (n = 192 evaluable of 210",
      "sequentially identified neonates: 153 at MCMC Jan 1988-Oct 1989,",
      "57 at CHSP Sep 1987-May 1989; 111 female, 147 white). Abstract",
      "reports slightly different means (GA 29.5 +/- 5.1 wk, PNA 16.5 +/-",
      "19.6 d, WT 1492 +/- 1053 g). Four clearance subgroups in original",
      "group (Results p. 171): Group 1 (GA > 32, no dopamine) n = 37;",
      "Group 2 (GA > 32, dopamine) n = 14; Group 3 (GA <= 32, no dopamine)",
      "n = 116; Group 4 (GA <= 32, dopamine) n = 25. Five additional",
      "covariates met forward inclusion (delta-OFV > 6.6, Table III) but",
      "were eliminated on backward elimination (delta-OFV > 7.9): Apgar 1",
      "< 5, Apgar 5 < 7, ventilator exposure, dobutamine exposure, and",
      "sodium bicarbonate exposure. Assays: TDx, EMIT, ACA (CV < 7%).",
      "Fitted in NONMEM version III level 1.2 on a Cray-XMP supercomputer."
    )
  )

  ini({
    # Structural parameters (Seay 1994 Table IV, p. 173).
    # CL (L/h)  = 0.0590 * WT * 0.460^z1 * 0.643^z2
    # Vc (L)    = 0.440 * WT
    # Q  (L/h)  = 0.0313 * WT
    # Vss (L)   = 0.764 * WT
    # where z1 = CONMED_DOPAMINE and z2 = (GA <= 32).
    lcl <- log(0.0590); label("Clearance per kg in neonates with GA > 32 weeks and no dopamine (L/h/kg)") # Table IV, theta1 = 0.0590 L/hr/kg (RSE 7.5%, 95% CI 0.0503-0.0677)
    cov_conmed_dopamine_cl <- 0.460; label("Multiplicative factor on CL for concurrent dopamine exposure (unitless)") # Table IV, theta2 = 0.460 (RSE 13.5%, 95% CI 0.338-0.582); Abstract p. 169 and Table VI confirm dopamine (Table IV footnote transposed z1/z2)
    cov_ga_cl <- 0.643; label("Multiplicative factor on CL for gestational age <= 32 weeks (unitless)") # Table IV, theta3 = 0.643 (RSE 8.7%, 95% CI 0.553-0.753); Abstract p. 169 and Table VI confirm GA <= 32 weeks
    lvc <- log(0.440); label("Central volume of distribution per kg (L/kg)") # Table IV, theta4 = 0.440 L/kg (RSE 4.2%, 95% CI 0.404-0.476)
    lq <- log(0.0313); label("Intercompartmental clearance per kg (L/h/kg)") # Table IV, theta5 = 0.0313 L/hr/kg (RSE 39.0%, 95% CI 0.00739-0.0552)
    lvss <- log(0.764); label("Steady-state volume of distribution per kg (L/kg)") # Table IV, theta6 = 0.764 L/kg (RSE 7.4%, 95% CI 0.654-0.874)

    # Inter-individual variability (Seay 1994 Methods p. 170 and Table IV).
    # Paper wrote proportional NONMEM III FO form TV * (1 + ETA) with
    # omega reported as %CV; encoded as log-normal exp(eta) with
    # omega^2 = log(1 + CV^2) to preserve positivity during simulation
    # while matching the published %CV exactly. No IIV estimated on Q.
    etalcl  ~ log(1 + 0.406^2)  # Table IV, 'Variability in CL (%CV)' omega1 = 40.6% (RSE 17.7%, 95% CI 32.8%-47.1%); omega^2 = 0.15258
    etalvc  ~ log(1 + 0.168^2)  # Table IV, 'Variability in Vc (%CV)' omega2 = 16.8% (RSE 37.5%, 95% CI 8.7%-22.2%); omega^2 = 0.02783
    etalvss ~ log(1 + 0.541^2)  # Table IV, 'Variability in Vss (%CV)' omega3 = 54.1% (RSE 47.1%, 95% CI 15.0%-75.1%); omega^2 = 0.25672

    # Residual variability (Seay 1994 Methods p. 170 and Table IV): Y = F + EPS.
    addSd <- 3.3; label("Additive residual error SD (ug/mL)") # Table IV, 'Variability in Y (ug/ml); eps = SD' = 3.3 (RSE 18.2%, 95% CI 2.68-3.90)
  })

  model({
    # 1. Derived covariate indicator (dichotomous GA breakpoint at 32 weeks)
    ga_le32 <- ifelse(GA <= 32, 1, 0)

    # 2. Individual PK parameters
    cl  <- exp(lcl + etalcl) * WT * (cov_conmed_dopamine_cl^CONMED_DOPAMINE) * (cov_ga_cl^ga_le32)
    vc  <- exp(lvc + etalvc) * WT
    q   <- exp(lq) * WT
    vss <- exp(lvss + etalvss) * WT

    # Peripheral volume Vp = Vss - Vc (typical Vp = 0.324 * WT L). Floor at
    # 0.01 * WT L (0.01 L/kg) so k21 remains positive and finite under
    # extreme stochastic IIV draws where vss <= vc.
    vp  <- max(vss - vc, 0.01 * WT)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (IV infusion administered into central compartment)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Observation and additive error (mg / L = ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
