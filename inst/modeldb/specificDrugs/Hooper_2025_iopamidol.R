Hooper_2025_iopamidol <- function() {
  description <- "Two-compartment intravenous population PK model (final model, Model 16) for low-dose iopamidol (1530 mg IV bolus) in adults with normal, mild, or moderate kidney impairment for measured GFR assessment, incorporating 2021 CKD-EPI combined creatinine-cystatin C eGFR and BSA on CL, BSA on Vc, and sex on Vp, with diagonal IIV and proportional residual error."
  reference <- "Hooper L, Heung M, Wang L, Matvekas A, Alikhani R, Kenes MT, Stringer KA, Mueller BA, Pai MP. Pharmacokinetic Characterization of Iopamidol and Iohexol for Optimizing Measured Glomerular Filtration Rate Assessment in Clinical Practice and Drug Development. J Clin Pharmacol. 2025;65(11):1350-1361. doi:10.1002/jcph.70046."
  vignette <- "Hooper_2025_iohexol_iopamidol"
  units <- list(time = "min", dosing = "mg", concentration = "mg/mL")

  # Blood was collected in red-cap serum separator tubes (clotted 1 h,
  # centrifuged to serum; Methods 'Drug Administration and Pharmacokinetic
  # Sampling' and 'Quantification of Iohexol and Iopamidol Serum
  # Concentrations'), though the text and Figure 1 also refer to plasma
  # concentrations and calibration curves used pooled blank human plasma.
  compartmentData <- list(
    central = list(
      analyte = "iopamidol",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "iopamidol",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate from the 2021 CKD-EPI combined serum creatinine and cystatin C equation normalized to individual body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed using the 2021 CKD-EPI combined SCr-CysC equation without race and de-indexed to individual BSA (Supplement Table S2; mL/min). Enters CL as a power function normalized to 80 mL/min: (CRCL / 80)^cov_crcl_cl (Table 3 footnote; Supplement Tables S9 and S15).",
      source_name = "eGFR_comb"
    ),
    BSA = list(
      description = "Body surface area (Mosteller formula)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed via Mosteller adaptation sqrt(height_cm * weight_kg / 3600) in m^2 (Supplement Table S2). Enters CL as (BSA / 2)^cov_bsa_cl and central volume Vc as (BSA / 2)^cov_bsa_vc (Table 3 footnote; Supplement Tables S9 and S15; main Table 3 mislabelled the V1 BSA row as CL_beta_BSA under V1_pop).",
      source_name = "bsa_mosteller"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the published reference category; canonical SEXF uses 1 = female, 0 = male",
      notes = "Hooper 2025 codes Sex as 0 = female (reference) and 1 = male (Table 3 footnote; Supplement Table S2). To use canonical SEXF (1 = female, 0 = male) while preserving the published female-reference V2_pop and positive male-vs-female beta coefficient verbatim, the effect is applied to the male indicator (1 - SEXF) as exp(cov_sexf_vp * (1 - SEXF)).",
      source_name = "Sex"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at study visit",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate and stepwise covariate analyses (Supplement Tables S2, S6, S9) and not retained in the final iopamidol model.",
      source_name = "age"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate and stepwise covariate analyses (Supplement Tables S2, S6, S9) and not retained in the final iopamidol model.",
      source_name = "ht"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate and stepwise covariate analyses (Supplement Tables S2, S6, S9) and superseded by Mosteller BSA in the final iopamidol model.",
      source_name = "wt"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate and stepwise covariate analyses (Supplement Tables S2, S6, S9) and not retained in the final iopamidol model.",
      source_name = "bmi"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline serum creatinine (mean 1.03 +/- 0.30 mg/dL, Table 1); superseded by eGFR_comb in the final iopamidol model (Supplement Table S16).",
      source_name = "scr"
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline serum cystatin C (mean 1.03 +/- 0.31 mg/L, Table 1); superseded by eGFR_comb in the final iopamidol model (Supplement Table S16).",
      source_name = "cysc"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "22-71 years (mean 50, SD 18 years; eligibility 18-70 years)",
    bmi_mean_sd = "26.7 (4.4) kg/m^2 (eligibility 18.5-35 kg/m^2)",
    sex_female_pct = 75,
    race_ethnicity = c(White = 75, Black = 12.5, Asian = 12.5),
    disease_state = "Adult volunteers with normal kidney function (n = 8), mild kidney impairment (n = 8), or moderate kidney impairment (n = 8)",
    renal_function = "2021 CKD-EPI eGFRcr range 35-140 mL/min (median 72 mL/min, mean 83 +/- 29 mL/min): normal >= 90 mL/min (109 +/- 26), mild 60-89 mL/min (81 +/- 18), moderate 30-59 mL/min (58 +/- 12); SCr 1.03 +/- 0.30 mg/dL, CysC 1.03 +/- 0.31 mg/L",
    dose_range = "Single IV bolus of 1530 mg iopamidol (2.5 mL of 612 mg/mL Isovue-300) co-administered in randomized order with 1618 mg iohexol (2.5 mL of 647 mg/mL Omnipaque-300)",
    regions = "United States (Michigan Medicine, Ann Arbor, MI)",
    sampling = "Pre-dose (0 min), 10 min, 30 min, 1, 2, 5, and 6 h post-dose; LC-MS/MS calibration range 0.1-500 ug/mL",
    notes = "Table 1 of Hooper et al. (2025). Open-label, parallel-group, single-dose 7-h PK study (IRB HUM00242505). Ethnicity: 22 of 24 participants Not Hispanic or Latino."
  )

  ini({
    # Structural PK parameters (female reference, eGFR_comb = 80 mL/min, BSA = 2 m^2)
    lcl <- log(61.731)
    label("Iopamidol clearance at eGFRcr-cys = 80 mL/min and BSA = 2 m^2 (mL/min)") # Table 3 & Supplement Table S15: Cl_pop = 61.731 mL/min (RSE 2.655%)

    lvc <- log(6034.139)
    label("Iopamidol central volume of distribution at BSA = 2 m^2 (mL)") # Table 3 & Supplement Table S15: V1_pop = 6034.139 mL (RSE 6.617%)

    lq <- log(118.57)
    label("Iopamidol intercompartmental clearance (mL/min)") # Table 3 & Supplement Table S15: Q_pop = 118.57 mL/min (RSE 12.882%)

    lvp <- log(4154.603)
    label("Iopamidol peripheral volume of distribution in a female (mL)") # Table 3 & Supplement Table S15: V2_pop = 4154.603 mL (RSE 6.915%)

    # Covariate effects
    cov_crcl_cl <- 0.732
    label("Power exponent of eGFRcr-cys/80 on iopamidol CL (unitless)") # Table 3 & Supplement Table S15: beta_Cl_logtEGFR_comb = 0.732 (RSE 7.613%)

    cov_bsa_cl <- 0.589
    label("Power exponent of BSA/2 on iopamidol CL (unitless)") # Table 3 & Supplement Table S15: beta_Cl_logtBSA_mosteller = 0.589 (RSE 35.502%)

    cov_bsa_vc <- 1.86
    label("Power exponent of BSA/2 on iopamidol Vc (unitless)") # Table 3 (row under V1_pop) & Supplement Table S15: beta_V1_logtBSA_mosteller = 1.86 (RSE 26.104%)

    cov_sexf_vp <- 0.325
    label("Log-scale effect of male sex (1 - SEXF) on iopamidol Vp (unitless)") # Table 3 & Supplement Table S15: beta_V2_Sex_1 = 0.325 (RSE 37.428%); V2_Sex_1 = 5751.292 mL

    # Inter-individual variability (Monolix omega SD squared to variance; diagonal)
    etalcl ~ 0.00659344 # Supplement Table S15: omega_Cl = 0.0812 (8.134% CV; var = 0.0812^2)
    etalvc ~ 0.028561 # Supplement Table S15: omega_V1 = 0.169 (16.998% CV; var = 0.169^2)
    etalq ~ 0.061009 # Supplement Table S15: omega_Q = 0.247 (25.102% CV; var = 0.247^2)
    etalvp ~ 0.040804 # Supplement Table S15: omega_V2 = 0.202 (20.427% CV; var = 0.202^2)

    # Residual variability (Monolix Proportional: conc = Cc + b*Cc * e)
    propSd <- 0.086
    label("Proportional residual error SD for iopamidol (fraction)") # Supplement Table S15: b = 0.086 (RSE 9.248%)
  })

  model({
    # 1. Derived covariate terms
    sex_male <- 1 - SEXF

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * (CRCL / 80)^cov_crcl_cl * (BSA / 2)^cov_bsa_cl
    vc <- exp(lvc + etalvc) * (BSA / 2)^cov_bsa_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * exp(cov_sexf_vp * sex_male)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (two-compartment IV bolus)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (Proportional)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
