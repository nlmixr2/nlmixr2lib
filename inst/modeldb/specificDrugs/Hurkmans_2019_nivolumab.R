Hurkmans_2019_nivolumab <- function() {
  description <- "Two-compartment population PK model for intravenous nivolumab in adult patients with metastatic non-small cell lung cancer, melanoma, or renal cell cancer, with sex, body surface area, and baseline serum albumin effects on clearance (Hurkmans 2019)"
  reference <- paste(
    "Hurkmans DP, Basak EA, van Dijk T, Mercieca D, Schreurs MWJ, Wijkhuijs AJM,",
    "Bins S, Oomen-de Hoop E, Debets R, Joerger M, Odink A, van der Veldt AAM,",
    "van der Leest CH, Aerts JGJV, Mathijssen RHJ, Koolen SLW.",
    "A prospective cohort study on the pharmacokinetics of nivolumab in metastatic",
    "non-small cell lung cancer, melanoma, and renal cell cancer patients.",
    "J Immunother Cancer. 2019;7:192. doi:10.1186/s40425-019-0669-y."
  )
  vignette <- "Hurkmans_2019_nivolumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Baseline covariate (time-fixed). Matches source coding directly",
        "(Additional file 1, Appendix 1: IF(SEX.EQ.0) CLSEX = 1 ; Most common;",
        "IF(SEX.EQ.1) CLSEX = 1 + THETA(4); Table 1: 138 males [62.4%],",
        "83 females [37.6%])."
      ),
      source_name = "SEX"
    ),
    BSA = list(
      description = "Baseline body surface area calculated by the Mosteller equation",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline covariate (time-fixed), computed via the Mosteller equation",
        "(Methods). Applied on CL as (BSA / 1.9)^cov_bsa_cl per Additional file 1,",
        "Appendix 1 (missing values coded 999 defaulted to CLBSA = 1); Table 1",
        "reports a cohort median of 1.95 m^2 (IQR 1.81-2.09 m^2; n = 205/221)."
      ),
      source_name = "BSA"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline covariate (time-fixed). Applied on CL as (ALB / 42)^cov_alb_cl",
        "per Additional file 1, Appendix 1 (missing values coded 999 defaulted to",
        "CLALB = 1); reference 42 g/L matches Table 1 median (n = 174/221)."
      ),
      source_name = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant in univariate screening (Table S1: estimate 0.60, dOFV -18.716; median 78.5 kg, IQR 70-88 kg, n = 220) but eliminated during backward elimination in favor of BSA.",
      source_name = "WGT"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate 0.12, dOFV -0.604; median 65 years, IQR 59-71 years, n = 221) and not retained.",
      source_name = "AGE"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate -0.01, dOFV -0.003; median 81 umol/L, IQR 66-98 umol/L, n = 203) and not retained.",
      source_name = "CREAT"
    ),
    CRCL = list(
      description = "Baseline CKD-EPI estimated glomerular filtration rate",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate 0.01, dOFV -0.307; median 81 mL/min, IQR 62-90 mL/min, n = 203) and not retained.",
      source_name = "CKD"
    ),
    TPRO = list(
      description = "Baseline total serum protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate 0.25, dOFV -0.300; median 73 g/L, IQR 69-90 g/L, n = 163) and not retained.",
      source_name = "TPRO"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate 0.0004; median 215 U/L, IQR 183-275 U/L, n = 196) and not retained.",
      source_name = "LD"
    ),
    WBC = list(
      description = "Baseline leucocyte count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table S1: estimate 0.07, dOFV -0.648; median 7.7 x 10^9 cells/L, IQR 6.3-10.2, n = 203) and not retained.",
      source_name = "LEU"
    ),
    ECOG_GE1 = list(
      description = "Baseline WHO/ECOG performance status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (WHO performance status = 0)",
      notes = "Screened on CL as WHO=0 vs rest including unknowns (Table S1: estimate 0.08, dOFV -1.682) and not retained.",
      source_name = "WHO"
    ),
    TUMTP_NSCLC = list(
      description = "NSCLC tumor-type indicator (1 = NSCLC, 0 = other tumor types)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-NSCLC tumor types)",
      notes = "Screened on CL (Table S1: estimate -0.03, dOFV -0.251; n = 158/221) and not retained.",
      source_name = "DISEASE"
    ),
    TUMTP_MEL = list(
      description = "Melanoma tumor-type indicator (1 = melanoma, 0 = other tumor types)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-melanoma tumor types)",
      notes = "Screened on CL (Table S1: estimate 0.05, dOFV -0.449; n = 48/221) and not retained.",
      source_name = "DISEASE"
    ),
    TUM_VOL_TOTAL = list(
      description = "Baseline 3D volumetric tumor burden (NSCLC subgroup only)",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL in NSCLC subgroup (Table S1: estimate 0.09, dOFV -2.252; median 18.6 cm^3, n = 25) and not retained; 1 cm^3 = 1 mL.",
      source_name = "THREED"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 221L,
    n_studies = 1L,
    age_median = "65 years (IQR 59-71 years; n = 221)",
    weight_median = "78.5 kg (IQR 70-88 kg; n = 220)",
    bsa_median = "1.95 m^2 (IQR 1.81-2.09 m^2; n = 205)",
    albumin_median = "42 g/L (Table 1 prints IQR 42-45 g/L; n = 174)",
    sex_female_pct = 37.6,
    race_ethnicity = c(Caucasian = 88.2, Other = 2.3, Unknown = 9.5),
    disease_state = "Metastatic cancer treated with nivolumab monotherapy: NSCLC (71.5%, n = 158), melanoma (21.7%, n = 48), RCC (6.3%, n = 14), and mesothelioma (0.5%, n = 1)",
    dose_range = "3 mg/kg IV Q2W (average 240 mg per administration, IQR 200-280 mg; average 12 cycles)",
    regions = "The Netherlands (Erasmus MC Cancer Institute, Rotterdam; Amphia Hospital, Breda; Dutch Trial Register NTR7015/NL6828)",
    samples = "1,715 serum samples (average 8 per patient): pre-dose troughs every 2 weeks for first 12 weeks then every 12 weeks, plus intensive sampling (2 h, 2 days, 1 week after first dose) in 3 patients",
    notes = "Prospective observational real-world cohort enrolled 20 April 2016 to 30 October 2018 (data cut-off 1 January 2019); median follow-up 338 days (IQR 145-487 days). Baseline demographics from Table 1; final PPK parameters from Table 2 and Additional file 1 Appendix 1. Note: Abstract refers to plasma samples while Methods specifies serum samples assayed by ELISA."
  )

  ini({
    # Structural PK parameters -- Table 2 (final model Mf) and Additional file 1 Appendix 1.
    # Reference subject: male (SEXF = 0), BSA = 1.9 m^2, serum albumin = 42 g/L.
    # Peripheral volume V2 is structurally constrained equal to V1 (Appendix 1: V1 = THETA(2); V2 = THETA(2))
    # and encoded as vp <- vc inside model().
    lcl <- log(0.211); label("Typical clearance CL for reference male with BSA 1.9 m^2 and albumin 42 g/L (L/day)") # Table 2 'Clearance (CL)' = 0.211 L/day (RSE 3.5%, bootstrap 0.196-0.226)
    lvc <- log(3.46); label("Central volume of distribution V1; peripheral V2 constrained equal to V1 (L)") # Table 2 'Central volume of distribution (V1)' = 3.46 L (RSE 5.8%, bootstrap 3.09-3.83); Appendix 1 V1 = V2 = THETA(2)
    lq <- fixed(log(0.48)); label("Intercompartmental clearance Q, from NONMEM control stream (L/day)") # Table 2 'Inter-compartmental clearance (Q)' = 0.48 L/day (RSE <0.1%, bootstrap 0.48-0.48); Appendix 1 $THETA '0.02 FIX; Q' L/h * 24 h/day = 0.48 L/day

    # Covariate effects on CL -- Table 2 and Additional file 1 Appendix 1 (Eqs. 3-5).
    cov_sexf_cl <- -0.17; label("Fractional change in CL for female vs male sex (unitless)") # Table 2 'Female gender on CL' = -0.17 (RSE 29.1%, bootstrap -0.27 to -0.06); Appendix 1 CLSEX = 1 + THETA(4) for SEX = 1
    cov_bsa_cl <- 0.97; label("Power exponent of BSA on CL, reference 1.9 m^2 (unitless)") # Table 2 'BSA effect on CL' = 0.97 (RSE 24.1%, bootstrap 0.48 to 1.45); Appendix 1 (BSA/1.9)**THETA(5)
    cov_alb_cl <- -1.34; label("Power exponent of serum albumin on CL, reference 42 g/L (unitless)") # Table 2 'Albumin effect on CL' = -1.34 (RSE 19.8%, bootstrap -1.83 to -0.86); Appendix 1 (ALB/42)**THETA(6)

    # Inter-individual variability -- Table 2 and Eq. 1 (CL = TVCL * CLCOV * exp(eta)).
    # Table 2 reports 30.7% CV (RSE 9%, shrinkage 9.2%, bootstrap 24.8-35.6%):
    # log-normal variance omega^2 = log(1 + 0.307^2) = 0.0900683.
    etalcl ~ 0.0900683 # Table 2 BSV 'Clearance (CL)' = 30.7% CV; omega^2 = log(1 + 0.307^2)

    # Residual unexplained variability -- Table 2 and Eq. 2 (Y = IPRED * (1 + eps)).
    propSd <- 0.318; label("Proportional residual error (fraction)") # Table 2 'Proportional error' = 31.8% CV (RSE 8%, shrinkage 4%, bootstrap 29.1-34.2%)
  })

  model({
    # 1. Derived covariate terms on CL (Eqs. 3-5 and Additional file 1 Appendix 1)
    cl_sexf <- 1 + cov_sexf_cl * SEXF
    cl_bsa <- (BSA / 1.9)^cov_bsa_cl
    cl_alb <- (ALB / 42)^cov_alb_cl

    # 2. Individual PK parameters (Eq. 1 and Appendix 1 $PK: V2 = V1)
    cl <- exp(lcl + etalcl) * cl_sexf * cl_bsa * cl_alb
    vc <- exp(lvc)
    vp <- vc
    q <- exp(lq)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment IV disposition (Appendix 1 ADVAN3 TRANS4)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (dose in mg, vc in L -> mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
