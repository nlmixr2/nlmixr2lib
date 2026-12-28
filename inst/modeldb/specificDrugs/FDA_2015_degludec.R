FDA_2015_degludec <- function() {
  description <- paste(
    "One-compartment population PK model for subcutaneous insulin degludec",
    "(Tresiba) in pediatric and adult patients with type 1 diabetes mellitus",
    "(FDA BLA 203314 / NDA 203314/S-03 Pediatric Clinical Pharmacology Review;",
    "sponsor model by Novo Nordisk Inc., independently confirmed by FDA).",
    "First-order absorption through a single transit compartment, first-order",
    "elimination, allometric body-weight scaling on CL/F and V/F (reference 75 kg),",
    "log-normal IIV on CL/F and V/F, and combined additive plus proportional",
    "residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Clinical Pharmacology Review:",
    "NDA 203314/S-03 Serial 0075 (BLA 203314 ORIG-1; original approval",
    "2015-09-25; pediatric supplement submitted 2016-02-16, signed 2016-11-13).",
    "Tresiba (insulin degludec injection), Novo Nordisk Inc. Reviewers:",
    "Renu Singh, Nitin Mehrotra, Manoj Khurana. Reference ID: 4012821.",
    "Table 5 (page 18) and Appendix 4.1-4.2 (pages 15-22).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/203314-Insulin-degludec-clinpharm-prea.pdf"
  )
  vignette <- "FDA_2015_degludec"
  units <- list(
    time = "h",
    dosing = "U",
    concentration = "pmol/L"
  )

  compartmentData <- list(
    depot = list(
      analyte = "insulin degludec",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "insulin degludec",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "insulin degludec",
      units = "U",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling (WT / 75)^exponent on CL/F and V/F.",
        "Reference weight 75 kg is not printed explicitly in Table 5 prose or",
        "footnotes, but is verified to <0.4% MAPE against the steady-state AUC",
        "and Cmax curves in Figure 9 (page 19) and concentration-time profiles",
        "in Figure 4 (page 10). Cohort mean 42.0 kg (SD 20.2, range 11.2-102.0 kg;",
        "Table 4, page 17)."
      ),
      source_name = "Body Weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F as categorical age group (1-5, 6-11, 12-17, 18-65 years);",
        "highly correlated with body weight (r > 0.5) and not retained after body",
        "weight was included (Section 4.1, page 15)."
      ),
      source_name = "Age"
    ),
    BMIZ = list(
      description = "BMI z-score",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F as categorical BMI z-score (< -1, -1 to +1, > +1);",
        "not significant during forward inclusion (Section 4.1, page 15)."
      ),
      source_name = "BMI z-score"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened on CL/F as gender; not significant during forward inclusion",
        "(Section 4.1, page 15)."
      ),
      source_name = "Gender"
    ),
    RACE_ASIAN = list(
      description = "Asian Non-Indian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White)",
      notes = paste(
        "Screened on CL/F as Asian Non-Indian vs White; entered during forward",
        "inclusion and excluded during backward elimination (Section 4.1, page 15)."
      ),
      source_name = "Race (Asian Non-Indian)"
    ),
    RACE_OTHER = list(
      description = "Other race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White)",
      notes = paste(
        "Screened on CL/F as Other vs White; entered during forward inclusion",
        "and excluded during backward elimination (Section 4.1, page 15)."
      ),
      source_name = "Race (Other)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 205L,
    n_studies = 2L,
    age_range = "1.5-57.0 years",
    age_mean = "11.2 years (SD 6.1)",
    weight_range = "11.2-102.0 kg",
    weight_mean = "42.0 kg (SD 20.2)",
    bmi_range = "12.9-34.5 kg/m^2",
    bmi_zscore_range = "-2.97 to 3.51",
    sex_female_pct = 93 / 205 * 100,
    race_ethnicity = c(
      White = 81,
      AsianNonIndian = 11,
      Other = 4,
      Black = 2,
      Missing = 1,
      NativeHawaiianPacificIslander = 0
    ),
    disease_state = "Type 1 diabetes mellitus (T1DM)",
    dose_range = paste(
      "Trial 1995: single SC dose 0.4 U/kg; Trial 3561: once-daily SC titrated",
      "(week-26 mean 0.25 U/kg in 1-5 y, 0.37 U/kg in 6-11 y, 0.46 U/kg in 12-17 y)"
    ),
    regions = paste(
      "Multinational: USA (27%), Germany (20%), Russia (11%), Japan (11%),",
      "Bulgaria (7%), Netherlands (5%), Finland (4%), Great Britain (4%),",
      "Macedonia (4%), Italy (3%), South Africa (2%), France (1%)"
    ),
    notes = paste(
      "Pooled Trials NN1250-1995 (N = 36 rich single-dose PK in children 6-11 y,",
      "adolescents 12-17 y, adults 18-65 y) and NN1250-3561 (N = 169 sparse",
      "steady-state PK at weeks 2, 12, 26 in children and adolescents 1-17 y).",
      "Demographics from Tables 3 and 4 (pages 16-17). Ethnicity: 3% Hispanic",
      "or Latino, 97% Not Hispanic or Latino. Note: Executive Summary (page 4)",
      "cites 37 and 174 enrolled subjects, whereas the final popPK dataset",
      "tabulated in Tables 3-4 comprises 36 and 169 subjects (total N = 205)."
    )
  )

  ini({
    # Structural PK parameters (Table 5, page 18; typical 75 kg subject)
    lka <- log(0.0386)
    label("First-order absorption rate constant from transit compartment (1/h)") # Table 5, page 18: KA = 0.0386 1/h (RSE 8.86%, 95% CI [0.0319; 0.0453])
    lktr <- log(0.923)
    label("First-order transit rate constant from depot to transit compartment (1/h)") # Table 5, page 18: KT = 0.923 1/h (RSE 20.2%, 95% CI [0.557; 1.29])
    lcl <- log(1.77)
    label("Apparent clearance at 75 kg reference weight (L/h)") # Table 5, page 18: CL/F = 1.77 L/h (RSE 5.56%, 95% CI [1.58; 1.96])
    lvc <- log(10.4)
    label("Apparent volume of distribution at 75 kg reference weight (L)") # Table 5, page 18: V/F = 10.4 L (RSE 16%, 95% CI [7.16; 13.7])

    # Allometric body-weight exponents (Table 5, page 18; estimated)
    cov_wt_cl <- 0.977
    label("Allometric exponent of body weight (WT/75) on CL/F (unitless)") # Table 5, page 18: theta_wt,CL = 0.977 (RSE 8.44%, 95% CI [0.815; 1.14])
    cov_wt_vc <- 1.01
    label("Allometric exponent of body weight (WT/75) on V/F (unitless)") # Table 5, page 18: theta_wt,V = 1.01 (RSE 26%, 95% CI [0.493; 1.52])

    # Inter-individual variability (Table 5, page 18; log-normal variance = log(CV^2 + 1))
    etalcl ~ 0.2660 # Table 5, page 18: 'IIV - CL/F' = 55.2% CV (shrinkage 2.79%); omega^2 = log(0.552^2 + 1) = 0.2660
    etalvc ~ 0.1369 # Table 5, page 18: 'IIV - V/F' = 38.3% CV (shrinkage 60%); omega^2 = log(0.383^2 + 1) = 0.1369

    # Residual error (Table 5, page 18; combined proportional + additive)
    propSd <- 0.21
    label("Proportional residual error (fraction)") # Table 5, page 18: Sigma1 = 21% CV (shrinkage 13.1%)
    addSd <- 108
    label("Additive residual error SD (pmol/L)") # Table 5, page 18: Sigma2 = 108 pmol/L (shrinkage 12.5%)
  })

  model({
    # 1 U of insulin degludec = 6 nmol = 6000 pmol; amounts are in U, volumes in L
    u_to_pmol <- 6000

    # Individual PK parameters (Section 4.1, pages 15-16; reference weight 75 kg verified vs Figures 4 and 9)
    ka <- exp(lka)
    ktr <- exp(lktr)
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment model with first-order absorption through a single transit compartment
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    # Serum insulin degludec concentration (pmol/L) and combined residual error
    Cc <- u_to_pmol * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
