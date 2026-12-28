Huang_2024_risperidone_panss <- function() {
  description <- paste(
    "Population pharmacodynamic time-course model of the PANSS total score in",
    "Chinese adult inpatients with schizophrenia treated with oral risperidone",
    "3-6 mg/day for 8 weeks (Huang 2024). A proportionally parameterised",
    "sigmoid Emax model in time since the start of treatment, with no drug",
    "concentration or dose input: the score falls from its baseline E0 by a",
    "maximal fraction Emax, half of which is reached at ET50. Covariates are",
    "plasma calcium on the Hill coefficient, course of the disease and sex on",
    "ET50, and lactate dehydrogenase on Emax; E0 and the Hill coefficient",
    "carry correlated exponential IIV."
  )
  reference <- paste(
    "Huang Z, Zhang L, Li Y, Yu Y, Shen Y, Sun X, Lou K, Luo H, Meng Z, Li H,",
    "Wei Y. Population Pharmacodynamic",
    "Models of Risperidone on PANSS Total Scores and Prolactin Levels in",
    "Schizophrenia. Pharmaceuticals (Basel). 2024;17(2):148.",
    "doi:10.3390/ph17020148"
  )
  vignette <- "Huang_2024_risperidone"
  units <- list(
    time = "week",
    dosing = "n/a (no dosing; time is weeks since the start of oral risperidone)",
    concentration = "PANSS total score (points, 30-210)"
  )

  covariateData <- list(
    CALCIUM = list(
      description = "Plasma (serum) total calcium",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the Hill coefficient centred at 2.3 mmol/L, the",
        "cohort median (Results Eq. 2; Figure 2A reference patient). The",
        "Figure 2 legend prints the reference as '2.3 umol/L'; the 10th and",
        "90th percentiles in the same figure are printed as 2.10 and 2.43",
        "mmol/L, which is the physiological range of total calcium, so",
        "mmol/L is the unit. The paper calls it 'plasma calcium ions';",
        "a 2.3 mmol/L median is total, not ionised, calcium. Time-fixed",
        "baseline value assumed (the paper does not say)."
      ),
      source_name = "Ca"
    ),
    T_DIAG_SCZ = list(
      description = "Course of the disease: duration of schizophrenia at study entry",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on ET50 centred at 5 years, the cohort median (Results",
        "Eq. 3; Table 1 median 5.00, IQR 1.00-8.00, range 0.5-38.0). A",
        "longer illness gives a later onset of the PANSS reduction.",
        "Time-fixed."
      ),
      source_name = "CD"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "ET50 is multiplied by 0.726^SEXF (Results Eq. 3, printed as",
        "0.726^Female): women reach half of the maximal reduction 27.4%",
        "sooner. Figure 2A labels the row 'Female on ET50' against a male",
        "reference patient."
      ),
      source_name = "Female"
    ),
    LDH = list(
      description = "Serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on Emax centred at 155 U/L, the cohort median",
        "(Results Eq. 4; Figure 2A reference patient). Time-fixed baseline",
        "value assumed."
      ),
      source_name = "LDH"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "year",
      type = "continuous",
      notes = "Screened by stepwise forward inclusion (p < 0.05) and backward elimination (p < 0.01); not retained (Methods 4.3)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened; not retained in the PANSS model (it is retained in the prolactin model)."
    ),
    RBC = list(
      description = "Red blood cell count",
      units = "10^12 cells/L",
      type = "continuous",
      notes = "Screened; not retained in the PANSS model (it is retained in the prolactin model)."
    ),
    TRIG = list(
      description = "Serum triglycerides",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened; not retained in the PANSS model (it is retained in the prolactin model)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 144L,
    n_studies = 1L,
    age_range = "18.3-63.4 years",
    age_median = "33.3 years",
    weight_range = "37.0-106.0 kg",
    weight_median = "59.3 kg",
    sex_female_pct = 50.7,
    race_ethnicity = "Chinese (12 sites in China)",
    disease_state = paste(
      "Inpatients with schizophrenia (DSM-IV) and baseline PANSS total score",
      ">= 70 with at least two PANSS positive items >= 4; median baseline PANSS",
      "90 (IQR 84-97, range 70-116); median course of the disease 5 years"
    ),
    dose_range = "Oral risperidone 3-6 mg/day, adjusted for efficacy and tolerance, for 8 weeks",
    regions = "China",
    notes = paste(
      "Risperidone arm of an 8-week randomised, double-blind, double-dummy,",
      "multicentre trial of risperidone versus iloperidone (Shanghai Mental",
      "Health Center ethics approval 2013-42). 144 patients (123 completed)",
      "and 807 PANSS total scores, measured at screening and at the end of",
      "weeks 1, 2, 4, 6 and 8. Plasma risperidone was not measured. NONMEM",
      "7.5, FOCE with interaction (Table 1; Methods 4.1-4.3)."
    )
  )

  ini({
    # Fixed effects; time in weeks since the start of risperidone
    le0 <- log(90.1); label("Typical baseline PANSS total score E0; PANSS points (unitless)") # Table 2 'E0' = 90.1 (95% CI 88.5, 91.7); Eq. 1
    hill <- 1.31; label("Typical Hill coefficient gamma at CALCIUM = 2.3 mmol/L (unitless)") # Table 2 'gamma' = 1.31 (1.18, 1.44); Eq. 2
    lt50max <- log(5.37); label("Typical time to half of the maximal fractional reduction ET50, male, course of disease 5 years (week)") # Table 2 'ET50' = 5.37 (4.43, 6.31); Eq. 3
    limax <- log(0.661); label("Typical maximal fractional reduction of PANSS from baseline Emax at LDH = 155 U/L (fraction)") # Table 2 'Emax' = 0.661 (0.631, 0.691); Eq. 4

    # Covariate effects
    cov_calcium_hill <- 2.56; label("Power exponent of (CALCIUM / 2.3) on the Hill coefficient (unitless)") # Table 2 'Plasma Calcium on gamma' = 2.56 (1.12, 4.00); Eq. 2
    cov_t_diag_scz_t50max <- 0.267; label("Power exponent of (T_DIAG_SCZ / 5) on ET50 (unitless)") # Table 2 'Course of Disease on ET50' = 0.267 (0.180, 0.354); Eq. 3
    cov_sexf_t50max <- 0.726; label("Multiplicative factor on ET50 for women vs men (unitless)") # Table 2 'Sex on ET50' = 0.726 (0.569, 0.883); Eq. 3 '0.726^Female'
    cov_ldh_imax <- 0.191; label("Power exponent of (LDH / 155) on Emax (unitless)") # Table 2 'Lactate Dehydrogenase on Emax' = 0.191 (0.0689, 0.313); Eq. 4

    # IIV: exponential (Eq. 10). Table 2 prints IIV as percentages whose 95% CIs
    # are symmetric on the printed scale, so the percentage is the SD of eta
    # (omega x 100): variance = (CV / 100)^2. Covariance = rho * SD1 * SD2.
    etale0 + etahill ~ c(
      0.010201,
      0.0159906, 0.165649
    ) # Table 2 IIV 'E0 (%)' 10.1 -> 0.101^2; 'gamma (%)' 40.7 -> 0.407^2; 'rho(E0, gamma)' 0.389 -> 0.389 * 0.101 * 0.407
    etalt50max ~ 0.386884 # Table 2 IIV 'ET50 (%)' 62.2 -> 0.622^2

    addSd <- 3.78; label("Additive residual error on the PANSS total score; PANSS points (unitless)") # Table 2 'Additive Error' = 3.78 (3.43, 4.13); Eq. 11
  })

  model({
    # Individual parameters (Results Eqs. 1-4)
    e0 <- exp(le0 + etale0)
    hill_i <- hill * (CALCIUM / 2.3)^cov_calcium_hill * exp(etahill)
    t50max <- exp(lt50max + etalt50max) *
      (T_DIAG_SCZ / 5)^cov_t_diag_scz_t50max *
      cov_sexf_t50max^SEXF
    imax <- exp(limax) * (LDH / 155)^cov_ldh_imax

    # Proportionally parameterised sigmoid Emax model in time (Methods Eq. 8);
    # t is weeks since the start of risperidone
    panss <- e0 * (1 - imax * t^hill_i / (t50max^hill_i + t^hill_i))

    panss ~ add(addSd)
  })
}
