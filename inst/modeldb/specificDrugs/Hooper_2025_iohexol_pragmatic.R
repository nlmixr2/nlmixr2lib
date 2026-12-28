Hooper_2025_iohexol_pragmatic <- function() {
  description <- "Two-compartment intravenous population PK model (pragmatic model, Model 20) for low-dose iohexol (1618 mg IV bolus) in adults with normal, mild, or moderate kidney impairment for measured GFR assessment when cystatin C is unavailable, incorporating 2021 CKD-EPI creatinine-only eGFR on CL, sex on Vc, and body weight on Vp, with correlated CL-Vp IIV and combined additive-proportional residual error."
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
      analyte = "iohexol",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "iohexol",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate from the 2021 CKD-EPI creatinine-only equation normalized to individual body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed using the 2021 CKD-EPI SCr-only equation without race and de-indexed to individual BSA (Supplement Table S2; mL/min). Pragmatic model excludes cystatin C and cystatin C-derived eGFR equations. Enters CL as a power function normalized to 80 mL/min: (CRCL / 80)^cov_crcl_cl (Table 2 footnote; Supplement Tables S11 and S14).",
      source_name = "eGFR_Scr"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the published reference category; canonical SEXF uses 1 = female, 0 = male",
      notes = "Hooper 2025 codes Sex as 0 = female (reference) and 1 = male (Table 2 footnote; Supplement Table S2). To use canonical SEXF (1 = female, 0 = male) while preserving the published female-reference V1_pop and positive male-vs-female beta coefficient verbatim, the effect is applied to the male indicator (1 - SEXF) as exp(cov_sexf_vc * (1 - SEXF)).",
      source_name = "Sex"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline total body weight in kg (Supplement Table S2). Enters peripheral volume Vp as a power function normalized to 72 kg: (WT / 72)^cov_wt_vp (Table 2 footnote; Supplement Tables S11 and S14).",
      source_name = "wt"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at study visit",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate and pragmatic covariate analyses (Supplement Tables S2, S5, S11) and not retained in the pragmatic iohexol model.",
      source_name = "age"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL alongside eGFR_Scr in pragmatic Model 17 (Supplement Table S11) and rejected due to high RSE.",
      source_name = "ht"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in univariate covariate analysis (Supplement Tables S2, S5) and not retained in the pragmatic iohexol model.",
      source_name = "bmi"
    ),
    BSA = list(
      description = "Body surface area (Mosteller formula)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on V2 in pragmatic Model 19 (Supplement Table S11) and rejected in favor of body weight due to high RSE for V2_pop.",
      source_name = "bsa_mosteller"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline serum creatinine (mean 1.03 +/- 0.30 mg/dL, Table 1); superseded by 2021 CKD-EPI eGFR_Scr in the pragmatic iohexol model.",
      source_name = "scr"
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Intentionally excluded (along with eGFR_Cysc and eGFR_comb) from pragmatic model selection to support clinical settings where only SCr is available (Methods).",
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
    dose_range = "Single IV bolus of 1618 mg iohexol (2.5 mL of 647 mg/mL Omnipaque-300) co-administered in randomized order with 1530 mg iopamidol (2.5 mL of 612 mg/mL Isovue-300)",
    regions = "United States (Michigan Medicine, Ann Arbor, MI)",
    sampling = "Pre-dose (0 min), 10 min, 30 min, 1, 2, 5, and 6 h post-dose; LC-MS/MS calibration range 0.1-500 ug/mL",
    notes = "Table 1 of Hooper et al. (2025). Open-label, parallel-group, single-dose 7-h PK study (IRB HUM00242505). Ethnicity: 22 of 24 participants Not Hispanic or Latino."
  )

  ini({
    # Structural PK parameters (female reference, eGFR_Scr = 80 mL/min, WT = 72 kg)
    lcl <- log(75.057)
    label("Iohexol clearance at eGFRcr = 80 mL/min (mL/min)") # Table 2 & Supplement Table S14: Cl_pop = 75.057 mL/min (RSE 4.071%)

    lvc <- log(6083.555)
    label("Iohexol central volume of distribution in a female (mL)") # Table 2 & Supplement Table S14: V1_pop = 6083.555 mL (RSE 7.132%)

    lq <- log(158.796)
    label("Iohexol intercompartmental clearance (mL/min)") # Table 2 & Supplement Table S14: Q_pop = 158.796 mL/min (RSE 15.326%)

    lvp <- log(5937.716)
    label("Iohexol peripheral volume of distribution at WT = 72 kg (mL)") # Table 2 & Supplement Table S14: V2_pop = 5937.716 mL (RSE 5.888%)

    # Covariate effects
    cov_crcl_cl <- 0.705
    label("Power exponent of eGFRcr/80 on iohexol CL (unitless)") # Table 2 & Supplement Table S14: beta_Cl_logtEGFR_Scr = 0.705 (RSE 15.021%)

    cov_sexf_vc <- 0.393
    label("Log-scale effect of male sex (1 - SEXF) on iohexol Vc (unitless)") # Table 2 & Supplement Table S14: beta_V1_Sex_1 = 0.393 (RSE 35.431%); V1_Sex_1 = 9009.627 mL

    cov_wt_vp <- 0.865
    label("Power exponent of WT/72 on iohexol Vp (unitless)") # Table 2 & Supplement Table S14: beta_V2_logtWeight = 0.865 (RSE 35.97%)

    # Inter-individual variability (Monolix omega SD squared to variance)
    # Supplement Table S14: omega_Cl = 0.195 (19.711% CV), omega_V2 = 0.233 (23.569% CV),
    # corr_V2_Cl = 0.65 (SE 0.223, RSE 34.243%; main Table 2 misprinted SE 0.22 as value).
    # var_cl = 0.195^2 = 0.038025; var_vp = 0.233^2 = 0.054289; cov = 0.65 * 0.195 * 0.233 = 0.02953275.
    etalcl + etalvp ~ c(0.038025, 0.02953275, 0.054289) # Supplement Table S14: omega_Cl, corr_V2_Cl, omega_V2
    etalvc ~ 0.064009 # Supplement Table S14: omega_V1 = 0.253 (25.709% CV; var = 0.253^2)
    etalq ~ 0.25 # Supplement Table S14: omega_Q = 0.5 (53.341% CV; var = 0.5^2)

    # Residual variability (Monolix Combined2: conc = Cc + sqrt(a^2 + (b*Cc)^2) * e)
    addSd <- 0.0011
    label("Additive residual error SD for iohexol (mg/mL)") # Supplement Table S14: a = 0.0011 mg/mL (RSE 32.388%)

    propSd <- 0.055
    label("Proportional residual error SD for iohexol (fraction)") # Supplement Table S14: b = 0.055 (RSE 14.39%)
  })

  model({
    # 1. Derived covariate terms
    sex_male <- 1 - SEXF

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * (CRCL / 80)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * exp(cov_sexf_vc * sex_male)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (two-compartment IV bolus)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (Combined2: sqrt(addSd^2 + (propSd * Cc)^2))
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
