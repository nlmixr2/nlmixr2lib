Stockmann_2013_vancomycin <- function() {
  description <- paste(
    "One-compartment IV population PK model for intermittent vancomycin in children with",
    "cystic fibrosis, with fixed allometric body-weight scaling on clearance (exponent 0.75)",
    "and central volume of distribution (exponent 1) standardized to a 70-kg adult.",
    sep = " "
  )
  reference <- paste(
    "Stockmann C, Sherwin CMT, Zobell JT, Lubsch L, Young DC, Olson J, Noyes BE,",
    "Ampofo K, Spigarelli MG. Population Pharmacokinetics of Intermittent Vancomycin",
    "in Children with Cystic Fibrosis. Pharmacotherapy. 2013;33(12):1288-1296.",
    "doi:10.1002/phar.1320",
    sep = " "
  )
  vignette <- "Stockmann_2013_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric body-weight scaling standardized to a 70-kg adult with fixed",
        "exponents of 0.75 on clearance (Equation 4, p. 1290) and 1 on central volume",
        "of distribution (Methods, Covariate Analysis, p. 1290). Combined cohort",
        "median 41.2 kg (IQR 25.5-56.8 kg; Table 1) and mean 40.6 +/- 19.5 kg",
        "(Results, p. 1291).",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in GAM and stepwise covariate analysis (Methods, p. 1290) but not",
        "retained in the final model. Combined cohort median 13.9 years (IQR 8-17;",
        "Table 1) and mean 12.1 +/- 5.3 years (Abstract, p. 1288).",
        sep = " "
      ),
      source_name = "Age"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in GAM and stepwise covariate analysis (Methods, p. 1290) but not",
        "retained in the final model. Combined cohort median 150 cm (IQR 118.5-159.5;",
        "Table 1).",
        sep = " "
      ),
      source_name = "Height"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = paste(
        "Screened in GAM and stepwise covariate analysis (Methods, p. 1290) but not",
        "retained in the final model. Combined cohort: 40/67 (60%) female, 27/67 (40%)",
        "male (Table 1).",
        sep = " "
      ),
      source_name = "Sex"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in GAM and stepwise covariate analysis (Methods, p. 1290). Significant",
        "in univariate analysis (p < 0.05) but not retained in multivariate analysis",
        "after accounting for body weight (Results, p. 1291). Summary statistics not",
        "tabulated in Table 1.",
        sep = " "
      ),
      source_name = "Serum creatinine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 2L,
    age_range = "< 18 years (IQR 8-17 years; mean 12.1 +/- 5.3 years)",
    age_median = "13.9 years",
    weight_range = "IQR 25.5-56.8 kg (mean 40.6 +/- 19.5 kg)",
    weight_median = "41.2 kg",
    height_median = "150 cm (IQR 118.5-159.5 cm)",
    sex_female_pct = 60.0,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Children (< 18 years) with cystic fibrosis receiving intermittent IV vancomycin",
      "for an acute pulmonary exacerbation",
      sep = " "
    ),
    dose_range = paste(
      "15-20 mg/kg as a 60-minute IV infusion administered 2, 3, or 4 times/day",
      "(mean 17.4 +/- 4.4 mg/kg; typical duration 10-14 days)",
      sep = " "
    ),
    regions = "United States (Salt Lake City, UT and St. Louis, MO)",
    n_hospitalizations = 227L,
    n_observations = 486L,
    notes = paste(
      "Retrospective therapeutic drug monitoring cohort (2005-2010) pooled across two",
      "pediatric CF centers: Cardinal Glennon Children's Medical Center (n = 43,",
      "337 concentrations; mean dose 17.9 +/- 4.5 mg/kg) and Intermountain Primary",
      "Children's Medical Center (n = 24, 149 concentrations; mean dose 16.5 +/- 4.2 mg/kg).",
      "Demographics from Table 1 (p. 1291), Abstract (p. 1288), and Results (p. 1291).",
      "Observed mean peak 25.4 +/- 11.0 mg/L, mean trough 10.1 +/- 3.8 mg/L",
      "(10.3 +/- 3.8 mg/L in Abstract), and mean AUC24 282.5 +/- 816.9 mg*h/L.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters standardized to a 70-kg adult (Table 2, p. 1292)
    lcl <- log(5.57); label("Clearance at WT = 70 kg (L/h)")  # Table 2, p. 1292: Cl = 5.57 L/hr/70 kg (RSE 4.24%, 95% CI 5.11-6.03)
    lvc <- log(44.1); label("Central volume of distribution at WT = 70 kg (L)")  # Table 2, p. 1292: Vd = 44.1 L/70 kg (RSE 6.53%, 95% CI 38.5-49.7)

    # Allometric body-weight exponents (Methods, Covariate Analysis, p. 1290)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)")  # Methods, p. 1290 & Eq. 4: allometric exponent 0.75 on Cl
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on central volume (unitless)")  # Methods, p. 1290: allometric exponent 1 on Vd

    # Between-subject variability (Table 2, p. 1292; Eq. 1, p. 1290)
    # Diagonal log-normal OMEGA variances directly from Table 2 Parameter Estimates.
    # Source-trace comments are on their own lines so rxode2 does not promote them into labels.
    # Table 2, p. 1292: BSV (omega) - clearance (Cl) variance = 0.07 (RSE 35.5%, CV 26.9%, 95% CI 0.02-0.12)
    etalcl ~ 0.07
    # Table 2, p. 1292: BSV (omega) - volume of distribution (Vd) variance = 0.16 (RSE 47.5%, CV 39.9%, 95% CI 0.01-0.31)
    etalvc ~ 0.16

    # Combined proportional + additive residual unexplained variability (Table 2, p. 1292; Eq. 2, p. 1290)
    # Table 2 reports NONMEM $SIGMA variances: sigma^2_prop = 0.08 (RSE 18.2%, %CV column 0.29)
    # and sigma^2_add = 12.3 (mg/L)^2 (RSE 30.8%, %CV column 351 = 100 * sqrt(12.3)).
    # Converted to standard deviations for nlmixr2: propSd = sqrt(0.08) = 0.2828, addSd = sqrt(12.3) = 3.507 mg/L.
    propSd <- 0.2828; label("Proportional residual error (fraction)")  # Table 2, p. 1292: sigma^2_prop = 0.08 -> SD = sqrt(0.08) = 0.2828
    addSd  <- 3.507;  label("Additive residual error (mg/L)")          # Table 2, p. 1292: sigma^2_add = 12.3 (mg/L)^2 -> SD = sqrt(12.3) = 3.507 mg/L
  })

  model({
    # 1. Individual PK parameters with allometric scaling to 70 kg (Eq. 1 & Eq. 4, p. 1290)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system: one-compartment IV infusion with first-order elimination (Methods, p. 1290)
    #    The 60-minute (1 h) IV infusion duration is supplied via the dosing event table.
    d/dt(central) <- -kel * central

    # 4. Observation and combined residual error (Eq. 2, p. 1290)
    #    Dose in mg divided by volume in L gives serum concentration Cc in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
