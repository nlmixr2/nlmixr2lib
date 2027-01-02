Soenen_2022_secukinumab <- function() {
  description <- paste(
    "Empirical longitudinal linear mixed-effects pharmacokinetic model for",
    "steady-state secukinumab serum trough concentrations (mg/L) during",
    "maintenance therapy (Weeks 24 onwards on standard 300 mg SC every",
    "4 weeks or monthly dosing) in 64 adults with moderate to severe chronic",
    "plaque psoriasis (Soenen 2022, BIOLOPTIM-SEC, NCT04080661, 121 trough",
    "samples). No ODE and no dosing events: time is treatment duration in",
    "weeks (valid for time >= 24 weeks), with a linear time decline of",
    "-0.034 mg/L per week from a Week-24 reference trough of 39.1 mg/L",
    "scaled by a power function of body mass index (BMI/27.1)^(-0.785),",
    "log-normal inter-individual variability on the Week-24 intercept",
    "(26.5% CV), and proportional residual error (24.4%). Fitted in NONMEM",
    "7.4.4 with FOCE-I. Companion exposure-response models from the same",
    "paper: Soenen_2022_secukinumab_pasi_le2, Soenen_2022_secukinumab_pasi90,",
    "and Soenen_2022_secukinumab_pasi_le2_or_pasi90.",
    sep = " "
  )
  reference <- paste(
    "Soenen R, Wang Z, Grine L, Dreesen E, Schots L, Brouwers E,",
    "Declerck P, Thomas D, Lambert J. Therapeutic drug monitoring in",
    "dermatology: the way towards dose optimization of secukinumab in",
    "chronic plaque psoriasis. Clin Exp Dermatol. 2022;47(7):1324-1336.",
    "doi:10.1111/ced.15157. PMID: 35245966. PMCID: PMC9320967.",
    sep = " "
  )
  vignette <- "Soenen_2022_secukinumab"
  units <- list(
    time = "week (treatment duration on secukinumab maintenance therapy; model valid for time >= 24 weeks)",
    dosing = "n/a (empirical maintenance-phase trough concentration model for standard 300 mg SC q4w/monthly dosing; no dose events)",
    concentration = "mg/L"
  )

  covariateData <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying BMI_i,j in Equation 1. Enters as a power function",
        "(BMI / 27.1)^(-0.785) on the Week-24 trough concentration intercept,",
        "where 27.1 kg/m^2 is the median BMI of the 64-patient PK analysis",
        "subset (Table 1 reports median 27.3, IQR 24.9-31.5 kg/m^2 for all",
        "78 enrolled patients). Increasing BMI from 27.1 to 37.1 kg/m^2",
        "reduces the typical Week-24 trough from 39.1 to 30.6 mg/L."
      ),
      source_name = "BMI"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate covariate analysis (Supplementary Table S1: dOFV = -7.5, df = 1, P < 0.01); not retained in the final model because BMI produced a larger drop in OFV (dOFV = -9.9).",
      source_name = "Body weight"
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in Supplementary Table S1 (dOFV = -2.0, df = 1, P > 0.1); not retained.",
      source_name = "Lean body mass"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in Supplementary Table S1 (dOFV = -1.1, df = 1, P > 0.1); not retained.",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in Supplementary Table S1 (dOFV = -0.3, df = 1, P > 0.1); not retained.",
      source_name = "Sex"
    ),
    PRIOR_BIO = list(
      description = "Prior exposure to biologic therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (biologic-naive)",
      notes = "Screened in Supplementary Table S1 (dOFV = +1.2, df = 1, P > 0.1); not retained.",
      source_name = "Prior exposure to biologics"
    ),
    SMOKE = list(
      description = "Smoking status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Screened as smoking behavior (df = 2) in Supplementary Table S1 (P > 0.1); not retained.",
      source_name = "Smoking behavior"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64L,
    n_studies = 1L,
    n_observations = 121L,
    age_median = "47.5 years (IQR 37.0-60; Table 1, n = 78; Results text states 48.5 years)",
    weight_median = "83.5 kg (IQR 74.4-94.2; Table 1, n = 78)",
    bmi_median = "27.3 kg/m^2 (IQR 24.9-31.5; Table 1, n = 78; Results text states 28.4 kg/m^2; Equation 1 reference BMI 27.1 kg/m^2 for the n = 64 PK subset)",
    sex_female_pct = 37.2,
    race_ethnicity = c(White = 97.4, Hispanic_Latino = 2.6),
    disease_state = "Moderate to severe chronic plaque psoriasis (median baseline PASI 11.0, IQR 8.4-15.0; median disease duration 17.0 years, IQR 10.0-28.0; 44.9% biologic-experienced; Table 1)",
    dose_range = "Secukinumab 300 mg SC maintenance dosing (every 4 weeks or every month, administered as two 150 mg 1 mL prefilled syringes/pens)",
    regions = "Belgium (three dermatology centres, including University Hospital of Ghent)",
    notes = paste(
      "Prospective multicentre BIOLOPTIM-SEC study (NCT04080661). Table 1",
      "reports demographics for all 78 enrolled adults; 14 patients lacked",
      "steady-state samples (Week 24 onwards), leaving 64 patients and 121",
      "steady-state serum trough samples (observed from Week 24 to Week 308",
      "in Figure 1) for the PK and exposure-response models. Additional",
      "covariates screened in Supplementary Table S1 and not retained:",
      "clinical responder status (dOFV = -4.9, P < 0.05), baseline PASI",
      "(dOFV = -2.7), disease duration, and dosing regimen (q4w vs monthly).",
      "Secukinumab quantified by in-house ELISA (LOD 0.16 mg/L, LOQ 0.5 mg/L).",
      "Fitted in NONMEM 7.4.4 (FOCE-I); final OFV = 736.1 (base OFV = 746.2)."
    )
  )

  paper_specific_parameters <- c("lctrough_week24")

  ini({
    # Equation 1 and Supplementary Table S2, Pharmacokinetic model (Final model, OFV = 736.1)
    lctrough_week24 <- log(39.1); label("Typical secukinumab trough concentration at Week 24 for BMI 27.1 kg/m^2 (mg/L)") # Equation 1 and Table S2, Final model Intercept = 39.1 mg/L (6.6% RSE; bootstrap median 39.4, 95% CI 34.4-44.9)
    cov_bmi_ctrough_week24 <- -0.785; label("Power exponent of BMI/27.1 on Week-24 secukinumab trough concentration (unitless)") # Equation 1 and Table S2, Final model 'BMI on intercept' = -0.785 (32.7% RSE; bootstrap median -0.780, 95% CI -1.33 to -0.330)
    slope <- -0.034; label("Linear rate of change of steady-state secukinumab trough concentration over treatment duration (mg/(L*week))") # Equation 1 and Table S2, Final model Slope = -0.034 mg/L per week (53.5% RSE; bootstrap median -0.034, 95% CI -0.07 to -0.0005)

    # Log-normal IIV on the Week-24 intercept: CV = 26.5%, omega^2 = log(0.265^2 + 1) = 0.06787
    etalctrough_week24 ~ 0.06787 # Table S2, Final model 'IIV of intercept (%)' = 26.5% CV (24.9% RSE, 15.0% shrinkage; bootstrap median 25.3%, 95% CI 11.8-36.7%); omega^2 = log(0.265^2 + 1)

    # Proportional residual error
    propSd <- 0.244; label("Proportional residual error SD on secukinumab trough concentration (fraction)") # Table S2, Final model 'Proportional residual error (%)' = 24.4% (15.6% RSE, 18.5% shrinkage; bootstrap median 24.4%, 95% CI 17.7-32.1%)
  })

  model({
    # Equation 1: TC_{i,j} = -0.034 * (time - 24) + 39.1 * (BMI / 27.1)^(-0.785) * exp(eta_i)
    # Valid during maintenance therapy from Week 24 onwards (time in weeks).
    ctrough_week24 <- exp(lctrough_week24 + etalctrough_week24) * (BMI / 27.1)^cov_bmi_ctrough_week24
    Cc <- slope * (time - 24) + ctrough_week24
    Cc ~ prop(propSd)
  })
}
