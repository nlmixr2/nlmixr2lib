Yim_2005_etanercept <- function() {
  description <- paste(
    "One-compartment population PK model for etanercept with first-order",
    "subcutaneous absorption and linear elimination in pediatric patients",
    "(aged 4-17 years) with polyarticular juvenile rheumatoid arthritis",
    "(Yim 2005). Apparent (CL/F, V/F) parameterisation fitted to 353 serum",
    "concentrations from 69 patients (43 female, 26 male) receiving 0.4 mg/kg",
    "(up to 25 mg) SC twice weekly. Apparent clearance scales with body",
    "surface area (Haycock formula, reference 1.071 m^2, power exponent 1.41)",
    "and sex (male reference 0.0772 L/h, female 0.0576 L/h); apparent volume",
    "scales proportionally with body weight (reference 30.8 kg). Combined",
    "additive and proportional residual error. The authors estimated a full",
    "OMEGA covariance block on CL/F, V/F, and Ka but published only diagonal",
    "CV% values, so the packaged model encodes independent diagonal IIVs."
  )
  reference <- paste(
    "Yim DS, Zhou H, Buckwalter M, Nestorov I, Peck CC, Lee H.",
    "Population Pharmacokinetic Analysis and Simulation of the",
    "Time-Concentration Profile of Etanercept in Pediatric Patients With",
    "Juvenile Rheumatoid Arthritis. Journal of Clinical Pharmacology.",
    "2005;45(3):246-256. doi:10.1177/0091270004271945"
  )
  vignette <- "Yim_2005_etanercept"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "etanercept",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "etanercept",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body surface area computed via the Haycock et al. (1978)",
        "formula: BSA (m^2) = 0.024265 * WT(kg)^0.5378 * HT(cm)^0.3964",
        "(Yim 2005 Results p. 250-251; Discussion p. 255). Standardized to",
        "the cohort median 1.071 m^2 in Eq. 3 and Table II footnote b",
        "(Table I reports rounded median 1.1 m^2, mean 1.1 m^2, range",
        "0.6-2.4 m^2)."
      ),
      source_name = "BSA"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; CL/F = 0.0772 L/h at BSA = 1.071 m^2)",
      notes = paste(
        "Yim 2005 Table II and Eq. 3 report separate population CL/F means",
        "for females (0.0576 L/h) and males (0.0772 L/h) at median BSA",
        "1.071 m^2 without publishing a 0/1 source indicator code. Using",
        "canonical SEXF (1 = female, 0 = male) with male as the reference",
        "applies cov_sexf_cl = 0.0576 / 0.0772 when SEXF = 1, recovering",
        "0.0576 L/h for females and 0.0772 L/h for males exactly."
      ),
      source_name = "SEX"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight standardized to the cohort median 30.8 kg",
        "(Yim 2005 Table I: mean 36.3 kg, median 30.8 kg, range",
        "13.5-124.7 kg). Enters V/F proportionally as (WT / 30.8) in Eq. 4."
      ),
      source_name = "WTKG"
    )
  )

  # Covariates screened during stepwise forward addition / backward deletion
  # (Methods p. 247, Table I p. 248, Results p. 249, Figure 1 p. 250) but
  # not retained in the final model (Model 12).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained; Table I mean 10.5 y, median 11.0 y, range 4.0-17.0 y.",
      source_name = "Age"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened directly and not retained; enters indirectly through Haycock BSA. Table I mean 135.1 cm, median 132.5 cm, range 88.0-178.5 cm.",
      source_name = "HTCM"
    ),
    RACE = list(
      description = "Race / ethnicity category",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened and not retained; Table I: Caucasian 52 (75%), Hispanic 9 (13%), Black 6 (9%), Other 2 (3%).",
      source_name = "RACE"
    ),
    ERYTHROCYTE_SEDIMENTATION_RATE = list(
      description = "Baseline erythrocyte sedimentation rate",
      units = "mm/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained; Table I mean 42.9, median 35.0, range 4.0-113.0.",
      source_name = "BESR"
    ),
    BMDG = list(
      description = "Baseline global assessment by physician (0 = best to 10 = worst)",
      units = "score",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained; Table I mean 6.4, median 7.0, range 1.0-10.0.",
      source_name = "BMDG"
    ),
    BPTG = list(
      description = "Baseline global assessment by patient (0 = best to 10 = worst)",
      units = "score",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained; Table I mean 4.9, median 5.0, range 0.0-10.0.",
      source_name = "BPTG"
    ),
    BTLO = list(
      description = "Baseline total number of joints with limitation of motion",
      units = "count",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (labelled BLTG on p. 247, BTLO in Table I) and not retained; Table I mean 13.5, median 10.0, range 0.0-47.0.",
      source_name = "BTLO"
    ),
    BCHA = list(
      description = "Baseline Childhood Health Assessment Questionnaire score",
      units = "score",
      type = "continuous",
      reference_category = NULL,
      notes = "Added to CL during forward addition (-11.6 OFV) and removed during backward deletion (+3.6 OFV, Figure 1 Model 10); Table I mean 1.5, median 1.4, range 0.0-2.9.",
      source_name = "BCHA"
    ),
    BVAS = list(
      description = "Baseline visual analog-scaled pain score (0 to 10)",
      units = "score",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained; Table I mean 3.9, median 3.6, range 0.0-10.0.",
      source_name = "BVAS"
    ),
    BTSW = list(
      description = "Baseline total number of swollen joints",
      units = "count",
      type = "continuous",
      reference_category = NULL,
      notes = "Added to V during forward addition (-23.1 OFV text / -24.6 OFV Fig. 1) and removed after individual diagnostic plot inspection (Results p. 249, Figure 1 Model 12); Table I mean 25.0, median 25.0, range 6.0-57.0.",
      source_name = "BTSW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 69L, # Yim 2005 Methods p. 247 & Table I p. 248: 69 pediatric JRA patients
    n_observations = 353L, # Yim 2005 Methods p. 247: 353 serum concentrations
    n_studies = 1L, # Study A (Lovell et al. 2000 NEJM)
    age_range = "4.0-17.0 years", # Yim 2005 Table I
    age_median = "11.0 years (mean 10.5 years)", # Yim 2005 Table I
    weight_range = "13.5-124.7 kg", # Yim 2005 Table I
    weight_median = "30.8 kg (mean 36.3 kg)", # Yim 2005 Table I
    height_range = "88.0-178.5 cm", # Yim 2005 Table I
    height_median = "132.5 cm (mean 135.1 cm)", # Yim 2005 Table I
    bsa_range = "0.6-2.4 m^2", # Yim 2005 Table I
    bsa_median = "1.071 m^2 (Table I rounded median 1.1 m^2, mean 1.1 m^2)", # Yim 2005 Table I, Eq. 3, Table II footnote b
    sex_female_pct = 62.3, # Yim 2005 Table I: Female 43 (62.3%), Male 26 (37.7%)
    race_ethnicity = c(Caucasian = 75, Hispanic = 13, Black = 9, Other = 3), # Yim 2005 Table I
    disease_state = "Severe polyarticular juvenile rheumatoid arthritis (JRA) in pediatric patients intolerant of or with inadequate response to methotrexate.",
    dose_range = "0.4 mg/kg (up to 25 mg) SC twice weekly for 90 days (Part 1 open-label); 51/69 responders continued etanercept or placebo in months 4-7 (Part 2 double-blind).",
    regions = "Multicenter (United States / Pediatric Rheumatology Collaborative Study Group)",
    notes = "Baseline demographics in Yim 2005 Table I (p. 248). Blood samples drawn on days 1 and 15, end of months 1, 2, and 3, and 30 days after discontinuation (or end of month 4 in Part 2) at random times post-dose. Population PK fitted in NONMEM 5.1 (FO method; FOCE-I confirmed similar estimates); 95% CIs from 1102 successfully minimized Wings for NONMEM bootstrap resamples."
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters (Yim 2005 Table II p. 252, Eqs. 3-4 p. 250).
    # Apparent (CL/F, V/F) parameterisation for SC administration.
    # Typical values are anchored at Male (SEXF = 0), BSA = 1.071 m^2,
    # and WT = 30.8 kg.
    # ------------------------------------------------------------------
    lka <- log(0.05);   label("First-order SC absorption rate ka (1/h)")                     # Yim 2005 Table II: Ka = 0.05 1/h (95% CI 0.01-0.99 1/h)
    lcl <- log(0.0772); label("Apparent clearance CL/F for males at BSA 1.071 m^2 (L/h)")    # Yim 2005 Table II & Eq. 3: Male CL/F = 0.0772 L/h (95% CI 0.066-0.0870 L/h)
    lvc <- log(7.88);   label("Apparent central volume V/F at WT 30.8 kg (L)")               # Yim 2005 Table II & Eq. 4: V/F = 7.88 L (95% CI 3.03-8.69 L)

    # ------------------------------------------------------------------
    # Covariate effects (Yim 2005 Abstract p. 246, Eqs. 3-4 p. 250, Table II p. 252).
    # ------------------------------------------------------------------
    cov_sexf_cl <- 0.0576 / 0.0772; label("Multiplicative female-to-male ratio on CL/F (unitless)") # Yim 2005 Table II & Eq. 3: Female CL/F = 0.0576 L/h (95% CI 0.0525-0.0657 L/h) / Male CL/F = 0.0772 L/h
    cov_bsa_cl  <- 1.41;            label("Power exponent of BSA on CL/F (unitless)")               # Yim 2005 Abstract (p. 246) & Eq. 3 (p. 250): (BSA / 1.071)^1.41
    cov_wt_vc   <- fixed(1);        label("Power exponent of WT on V/F (unitless)")                 # Yim 2005 Abstract (p. 246) & Eq. 4 (p. 250): proportional scaling V/F = 7.88 * (WT / 30.8)

    # ------------------------------------------------------------------
    # Inter-individual variability (Yim 2005 Table II p. 252).
    # Table II reports IIV as %CV for log-normal parameters (Eq. 2 p. 248);
    # translated via exact log-normal variance omega^2 = log(1 + CV^2)
    # (consistent with the bootstrap upper 95% CIs of 2020% and 1977%,
    # which correspond to omega^2 ~= 6.0).
    # Note: the authors estimated an OMEGA block on CL/V/Ka (Results p. 249,
    # Figure 1 Model 2) but did not publish the off-diagonal covariances or
    # correlations, so diagonal independent IIVs are encoded here.
    # ------------------------------------------------------------------
    etalcl ~ log(1 + 0.29^2) # Yim 2005 Table II: 'CL/F' IIV 29% CV (95% CI 22%-35%); omega^2 = 0.08075
    etalvc ~ log(1 + 0.87^2) # Yim 2005 Table II: 'V/F' IIV 87% CV (95% CI 25%-2020%); omega^2 = 0.56355
    etalka ~ log(1 + 2.15^2) # Yim 2005 Table II: 'Ka' IIV 215% CV (95% CI 29%-1977%); omega^2 = 1.72678

    # ------------------------------------------------------------------
    # Residual unexplained variability (Yim 2005 Table II p. 252).
    # Combined additive + proportional error model.
    # ------------------------------------------------------------------
    addSd  <- 0.00103; label("Additive residual error SD (mg/L)")      # Yim 2005 Table II: Additive Error = 0.00103 mg/L (95% CI 0.00052-0.025 mg/L)
    propSd <- 0.30;    label("Proportional residual error (fraction)") # Yim 2005 Table II: Proportional Error = 30% CV (95% CI 27%-36%)
  })

  model({
    # Individual PK parameters (Yim 2005 Eqs. 2, 3, and 4)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * cov_sexf_cl^SEXF * (BSA / 1.071)^cov_bsa_cl
    vc <- exp(lvc + etalvc) * (WT / 30.8)^cov_wt_vc

    # Elimination rate constant
    kel <- cl / vc

    # One-compartment ODE system with first-order SC absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Serum etanercept concentration (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
