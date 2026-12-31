Zhang_2023_vancomycin_separate <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous vancomycin in",
    "overweight and obese adolescents (10-18 years) and adults (29-88 years)",
    "with population-specific covariate models (Zhang 2023 'final separate",
    "model'). In adolescents clearance and central volume scale linearly with",
    "standard weight (BMI-method ideal body weight, IBW: weight for height at",
    "the BMI-for-age 50th percentile; reference 47 kg) and males have 21%",
    "higher clearance; in adults clearance scales with standard weight (IBW",
    "at BMI 22 kg/m^2; reference 67 kg) by an estimated",
    "power exponent and declines linearly with age (reference 68 years), and",
    "the central volume has no covariate. Typical clearance, volumes,",
    "variability and residual error are shared by both populations."
  )
  reference <- paste(
    "Zhang T, Smit C, Sherwin CMT, Knibbe CAJ, Krekels EHJ. Vancomycin",
    "Clearance in Obese Adults is not Predictive of Clearance in Obese",
    "Adolescents. Clin Pharmacokinet. 2023;62(5):749-759.",
    "doi:10.1007/s40262-023-01227-5."
  )
  vignette <- "Zhang_2023_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight by the BMI method (the paper's 'standard weight': weight for the subject's height at a reference BMI)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "BMI-method IBW, which the paper calls standard weight. Adolescents:",
        "IBW = BMI_P50 * (HT/100)^2, where BMI_P50 is the CDC 2000",
        "BMI-for-age 50th percentile for the subject's age and sex (Eq. 1).",
        "Adults: IBW = 22 * (HT/100)^2 (Eq. 2; the Lemmens 2005 formula).",
        "HT in cm. Not the Devine-family IBW: supply the BMI-method value.",
        "Computed outside the model. Reference 47 kg (adolescents, linear on CL and Vc)",
        "and 67 kg (adults, power exponent 0.842 on CL); study ranges",
        "21.3-81.6 kg (adolescents) and 49.5-83.7 kg (adults) (Table 1)."
      ),
      source_name = "WTstandard_adol / WTstandard_adu"
    ),
    ADOLESCENT = list(
      description = "Adolescent population indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult)",
      notes = paste(
        "1 = adolescent (10-18 years, Utah paediatric dataset), 0 = adult",
        "(29-88 years, St. Antonius Hospital). Selects the population-specific",
        "covariate equations for CL and Vc (Table 2, separate model). No",
        "subject was aged between 19 and 28 years."
      ),
      source_name = "population (adolescents / adults)"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = paste(
        "Table 2 writes the adolescent sex effect as theta4^sex with",
        "theta4 = 1.21 and the text states males have 21% higher CL, so the",
        "source 'sex' is 1 for males; encoded here as cov_sexm_cl^(1 - SEXF).",
        "Applies to adolescents only."
      ),
      source_name = "sex (1 = male)"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate on adult CL, 1 + theta5 * (AGE - 68), theta5 =",
        "-0.00990 per year (Table 2, separate model). Not used for adolescents."
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Correlated with adult CL (dOFV -13.0) about as strongly as standard",
        "weight (dOFV -11.3); standard weight was retained so the adolescent",
        "and adult covariate models could be compared. Adding excess weight",
        "(TBW - standard weight) to standard weight did not improve the fit in",
        "either population (Results)."
      ),
      source_name = "TBW"
    ),
    CRCL = list(
      description = "Renal function estimates (bedside Schwartz, CKD-EPI, Cockcroft-Gault, MDRD) and serum creatinine",
      units = "mL/min or mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Excluded from the covariate analysis for the reasons given for the",
        "simultaneous model (Results, 'Covariates in the Separate Models')."
      ),
      source_name = "eGFR / Scr"
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 206,
    n_studies = 2,
    age_range = "10-88 years (adolescents 10-18, adults 29-88)",
    age_median = "40 years overall; adolescents 13, adults 68",
    weight_range = "28.3-188 kg",
    weight_median = "83.8 kg overall; adolescents 70.4, adults 90.3",
    sex_female_pct = 42.7,
    race_ethnicity = NULL,
    disease_state = paste(
      "Overweight and obese hospitalised patients receiving vancomycin with",
      "eGFR >= 60 mL/min/1.73 m^2: 125 adolescents with BMI-for-age above the",
      "CDC 85th percentile (BMI 20.2-60.0 kg/m^2) and 81 general-ward adults",
      "with BMI > 25 kg/m^2 (BMI 25.1-40.8 kg/m^2)."
    ),
    dose_range = paste(
      "Adolescents: 15-20 mg/kg two to four times daily as 60-min infusions",
      "(median dose 1000 mg, range 300-2500 mg). Adults: loading dose 1000",
      "or 1500 mg, then 500-1500 mg twice or three times daily, or continuous",
      "infusion of 1000-3500 mg/day (median dose 1250 mg, range 500-4000 mg)."
    ),
    regions = "USA (21 Utah hospitals, adolescents); the Netherlands (St. Antonius Hospital, Nieuwegein, adults)",
    notes = paste(
      "Demographics from Zhang 2023 Table 1. 757 therapeutic-drug-monitoring",
      "concentrations (364 adolescent, 393 adult). NONMEM 7.4, FOCE. Standard",
      "weight median 47.3 kg (adolescents) and 66.6 kg (adults)."
    )
  )

  ini({
    # Structural parameters: Zhang 2023 Table 2, 'Separate model' block.
    # TVCL2 is the CL of a female adolescent at IBW 47 kg and of an
    # adult aged 68 years at IBW 67 kg; TVVc2 is the Vc of an
    # adolescent at IBW 47 kg and of every adult.
    lcl <- log(3.99); label("Clearance at the population reference values (L/h)") # Table 2: TVCL2 = 3.99 L/h (RSE 3%)
    lvc <- log(22.7); label("Central volume at the population reference values (L)") # Table 2: TVVc2 = 22.7 L (RSE 4%)
    lq <- log(2.43); label("Intercompartmental clearance (L/h)") # Table 2: Q = 2.43 L/h (RSE 6%)
    lvp <- log(52.8); label("Peripheral volume (L)") # Table 2: Vp = 52.8 L (RSE 12%)

    # Covariate effects
    cov_sexm_cl <- 1.21; label("CL multiplier for male vs female adolescents (unitless)") # Table 2: theta4 = 1.21 (RSE 4%)
    cov_age_cl <- -0.00990; label("Linear slope of (AGE - 68) on adult CL (1/year)") # Table 2: theta5 = -0.00990 (RSE 32%)
    cov_ibw_cl <- 0.842; label("Power exponent of (IBW/67) on adult CL (unitless)") # Table 2: theta6 = 0.842 (RSE 39%)

    # Between-subject variability printed as CV%; omega^2 = log(1 + CV^2).
    etalcl ~ 0.0388 # Table 2: IIV CL 19.9% (RSE 8%); log(1 + 0.199^2) = 0.0388
    etalvp ~ 0.6188 # Table 2: IIV Vp 92.7% (RSE 12%); log(1 + 0.927^2) = 0.6188

    # Residual error: Table 2 prints the proportional error as 0.0381 with no
    # scale; read as the NONMEM SIGMA variance (SD = sqrt(0.0381) = 0.195).
    propSd <- 0.1952; label("Proportional residual error (fraction)") # Table 2: proportional error 0.0381 (RSE 3%) = sigma^2; sqrt(0.0381) = 0.1952
  })

  model({
    # Individual parameters (Table 2, separate-model equations):
    #   CL_adolescents = TVCL2 * (WTstandard_adol/47) * theta4^sex
    #   CL_adults      = TVCL2 * (1 + theta5 * (AGE - 68)) * (WTstandard_adu/67)^theta6
    #   Vc_adolescents = TVVc2 * (WTstandard_adol/47)
    #   Vc_adults      = TVVc2
    # The adolescent standard-weight exponents were estimated at 1.09 (CL)
    # and 1.10 (Vc) and then fixed to 1 (Results), giving the linear terms.
    cl_adol <- (IBW / 47) * cov_sexm_cl^(1 - SEXF)
    cl_adult <- (1 + cov_age_cl * (AGE - 68)) * (IBW / 67)^cov_ibw_cl
    cl <- exp(lcl + etalcl) * (ADOLESCENT * cl_adol + (1 - ADOLESCENT) * cl_adult)
    vc <- exp(lvc) * (ADOLESCENT * (IBW / 47) + (1 - ADOLESCENT))
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
