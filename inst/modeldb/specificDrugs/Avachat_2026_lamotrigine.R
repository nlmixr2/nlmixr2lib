Avachat_2026_lamotrigine <- function() {
  description <- paste0(
    "Steady-state apparent-clearance model for lamotrigine in adults with ",
    "epilepsy from routine therapeutic drug monitoring (Avachat 2026, ",
    "University of Minnesota / Fairview electronic health records, ",
    "2015-2021; n = 1227). Css = daily dose / (CL/F); no volume or ",
    "absorption term. log(CL/F) is linear in an age-group indicator (18 to ",
    "< 60 vs >= 60 years), sex, their interaction, concomitant valproic ",
    "acid, concomitant enzyme-inducing antiepileptic drugs, smoking and ",
    "body weight (per 10 lb). The paper fitted a participant random ",
    "intercept and a log-scale residual but does not print either ",
    "variance, so both are fixed to zero here (typical-value model)."
  )
  reference <- paste(
    "Avachat C, Long Y, Petersen A, Birnbaum AK, Patel SI.",
    "Age- and sex-associated variability in lamotrigine prescription",
    "patterns and clearance. Epilepsia. 2026;67(11):1256-1266.",
    "doi:10.1111/epi.70028. Parameter estimates from Supplementary",
    "Table S3 (linear mixed model).",
    sep = " "
  )
  vignette <- "Avachat_2026_lamotrigine"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    DOSE_LTG_MGD = list(
      description = "Total daily lamotrigine dose at steady state (the drug whose concentration is modelled).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Css = DOSE_LTG_MGD / (CL/F), the inverse of the paper's outcome definition CL/F = total daily dose (mg/day) / plasma concentration (mg/L). Table 1 median daily dose 350-400 mg (Q1-Q3 200-600 mg) across the four age-sex groups.",
      source_name = "LTG total daily dose"
    ),
    AGE_GE60 = list(
      description = "Age-group indicator; 1 = aged 60 years or older, 0 = aged 18 to < 60 years.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (18 to < 60 years)",
      notes = "The paper's age-group indicator runs the other way (1 = '>18 but <60', 0 = '>=60'), so model() uses younger = 1 - AGE_GE60. Methods: women 60 and older were categorized as postmenopausal. In the paper's parameterization the >= 60 group is the reference of the intercept.",
      source_name = "Age group (younger = 1)"
    ),
    SEXF = list(
      description = "Biological sex; 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the reference of the paper's intercept",
      notes = "The paper codes sex as 1 = male, 0 = female; model() uses male = 1 - SEXF.",
      source_name = "Sex (male = 1)"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproic acid indicator; 1 = co-administered, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproic acid)",
      notes = "The paper's 'enzyme inhibitor' indicator, defined in Methods as receiving valproic acid along with lamotrigine.",
      source_name = "Inhibitor"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug indicator; 1 = co-administered, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant inducer)",
      notes = "The paper's 'UGT1A4 enzyme inducer' indicator: phenytoin, carbamazepine, eslicarbazepine, primidone, phenobarbital or oxcarbazepine (Methods).",
      source_name = "Inducer"
    ),
    SMOKE = list(
      description = "Current tobacco smoker; 1 = smoker, 0 = non-smoker.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Methods: classified as a smoker when the EHR tobacco-usage field was 'yes'.",
      source_name = "Smoking Status"
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper's weight effect is per 10 lb and enters the linear predictor uncentred (no centring value is given); model() converts kg to lb (1 kg = 2.20462 lb).",
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1227L,
    n_observations = 2917L,
    n_studies = 1L,
    age_range = ">= 18 years",
    age_median = "Median 67.1 (older women), 38.1 (younger women), 65.8 (older men), 40.2 (younger men) years",
    weight_median = "not reported",
    sex_female_pct = 59.1,
    race_ethnicity = c(
      White = 84.6,
      Black = 6.4,
      Asian = 1.5,
      AmericanIndianAlaskaNative = 1.6,
      NativeHawaiianPacificIslander = 0.2,
      Multiracial = 1.1,
      Unknown = 4.6
    ),
    disease_state = "Epilepsy (ICD-9/ICD-10 codes 345, 649, G40, 780.33, Z81.0, R56.1, F44.5) on steady-state lamotrigine (constant dose >= 2 weeks before sampling).",
    dose_range = "Median daily dose 350-400 mg (Q1-Q3 200-600 mg) across age-sex groups.",
    regions = "United States (Fairview and University of Minnesota Physicians clinics, Minnesota).",
    co_medication = "Enzyme inducer 18.6% (228/1227); valproic acid 11.4% (140/1227).",
    smoking = "Smoker 18.4% (226/1227); missing 7.",
    notes = "Avachat 2026 Table 1. Retrospective EHR cohort, 2015-2021; median 2 (range 1-21) concentrations per patient. Older = >= 60 years."
  )

  ini({
    # Avachat 2026 Supplementary Table S3. Estimates are printed on the
    # back-transformed (exponentiated) scale; they enter here as logs.
    lcl <- log(30.77); label("Typical lamotrigine CL/F at the intercept: >= 60 y, female, no inhibitor, no inducer, non-smoker, 0 lb (L/day)") # Table S3 'Intercept (beta0)' 30.77 (95% CI 26.670-35.490)
    cov_age_lt60_cl <- log(1.22); label("Log-scale effect of age 18 to < 60 years (vs >= 60) on CL/F (unitless)") # Table S3 'Age group: Younger (beta1)' 1.22 (1.100-1.352)
    cov_male_cl <- log(1.09); label("Log-scale effect of male sex (vs female) on CL/F (unitless)") # Table S3 'Sex: Male (beta2)' 1.09 (0.945-1.264)
    cov_conmed_vpa_cl <- log(0.49); label("Log-scale effect of concomitant valproic acid on CL/F (unitless)") # Table S3 'Inhibitor (beta3)' 0.49 (0.445-0.537)
    cov_conmed_eiaed_cl <- log(1.49); label("Log-scale effect of a concomitant enzyme-inducing AED on CL/F (unitless)") # Table S3 'Inducer (beta4)' 1.49 (1.393-1.614)
    cov_smoke_cl <- log(1.11); label("Log-scale effect of smoking on CL/F (unitless)") # Table S3 'Smoking Status (beta5)' 1.11 (1.023-1.199)
    cov_wt_cl <- log(1.026); label("Log-scale effect of body weight on CL/F per 10 lb (unitless)") # Table S3 'Weight:10lb increase (beta6)' 1.026 (1.020-1.033)
    cov_age_lt60_male_cl <- log(0.87); label("Log-scale age-group x sex interaction on CL/F (younger men) (unitless)") # Table S3 'Age group * Sex (beta7)' 0.87 (0.745-1.024)

    # The participant random intercept b_i and the residual epsilon_ij are
    # on log(CL/F); neither variance is printed in the paper or supplement.
    expSd <- fixed(0); label("Log-scale residual error on Css; variance not reported (unitless)") # not reported (Methods equation epsilon_ij)
  })

  model({
    younger <- 1 - AGE_GE60
    male <- 1 - SEXF
    # Weight enters per 10 lb, uncentred.
    wt10lb <- WT * 2.20462 / 10

    cl <- exp(lcl + cov_age_lt60_cl * younger + cov_male_cl * male +
      cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED +
      cov_smoke_cl * SMOKE + cov_wt_cl * wt10lb +
      cov_age_lt60_male_cl * younger * male)

    # Css (mg/L) = daily dose (mg/day) / CL/F (L/day).
    Cc <- DOSE_LTG_MGD / cl
    Cc ~ lnorm(expSd)
  })
}
