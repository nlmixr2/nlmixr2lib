Dimelow_2021_belimumab <- function() {
  description <- "Linear two-compartment IV population PK model for belimumab in children aged 5-17 years with childhood-onset systemic lupus erythematosus (PLUTO), with baseline fat-free mass allometry on all disposition parameters, baseline eGFR, IgG and urine protein-to-creatinine ratio on clearance and baseline white blood cell count on the central volume (Dimelow 2021)"
  reference <- paste(
    "Dimelow R, Ji B, Struemper H. Pharmacokinetics of Belimumab in Children",
    "With Systemic Lupus Erythematosus. Clin Pharmacol Drug Dev.",
    "2021;10(6):622-633. doi:10.1002/cpdd.889",
    sep = " "
  )
  vignette <- "Dimelow_2021_belimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "belimumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "belimumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Baseline fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline (BFFM in Dimelow 2021 Table 2). Power effects (FFM / 34.4)^0.691 on CL and Q and (FFM / 34.4)^0.944 on V1 and V2; 34.4 kg is the PLUTO belimumab-arm median (Table 1). Calculated from body weight, BMI and sex with the Janmahasatian et al. formula (Clin Pharmacokinet 2005;44:1051-1065; Dimelow 2021 ref. 19).",
      source_name = "BFFM"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline (BEGFR in Dimelow 2021 Table 2). Power effect (CRCL / 105.21)^0.561 on CL. The estimating equation is not stated in the paper; Table 1 reports the median as 105 mL/min/1.73 m^2.",
      source_name = "BEGFR"
    ),
    IMMUNOGLOBULIN_G = list(
      description = "Baseline serum immunoglobulin G",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline (BIGG in Dimelow 2021 Table 2). Power effect (IMMUNOGLOBULIN_G / 14.5)^0.396 on CL; 14.5 g/L is the PLUTO belimumab-arm median (Table 1).",
      source_name = "BIGG"
    ),
    UPCR_BL = list(
      description = "Baseline urine protein-to-creatinine ratio (proteinuria)",
      units = "g/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline (BPROT in Dimelow 2021 Table 2). Power effect (UPCR_BL / 0.132)^0.184 on CL. Table 1 reports proteinuria in mg/mg (numerically identical to g/g; 92% of patients < 0.5 mg/mg). The power form gives zero clearance at zero proteinuria, so the column must be positive.",
      source_name = "BPROT"
    ),
    WBC = list(
      description = "Baseline white blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline (BWBC in Dimelow 2021 Table 2). Power effect (WBC / 5.9)^0.245 on V1; 5.9 x 10^9/L is the PLUTO belimumab-arm median (Table 1).",
      source_name = "BWBC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53,
    n_studies = 1,
    n_observations = 560,
    age_range = "6-18 years (one patient was 17 at screening)",
    age_median = "14 years",
    weight_range = "17.0-85.5 kg",
    weight_median = "52.3 kg",
    ffm_median = "34.4 kg (range 12.6-57.2)",
    bmi_median = "21.4 kg/m^2 (range 15.4-34.0)",
    sex_female_pct = 92,
    race_ethnicity = "Not reported in the popPK paper",
    disease_state = "Active childhood-onset systemic lupus erythematosus on standard SLE therapy",
    dose_range = "Belimumab 10 mg/kg IV on days 0, 14 and 28, then every 28 days to week 48",
    regions = "Multinational",
    age_groups = "5-11 years (cohort 2): n = 10; 12-17 years (cohorts 1 and 3): n = 43",
    baseline_labs = "Median (range): IgG 14.5 (4.1-31.2) g/L; eGFR 105 (74-155) mL/min/1.73 m^2; WBC 5.9 (2.4-13.0) x 10^9/L; BLyS 0.70 (0.16-4.31) ng/mL; proteinuria >= 0.5 mg/mg in 4 of 53 (8%)",
    studies = "PLUTO (BEL114055; NCT01649765), belimumab arm of the 52-week double-blind period",
    notes = "Belimumab-arm demographics from Dimelow 2021 Table 1. PK samples on days 0, 14, 28, 56, 168 and 364, with extra samples after the first two doses in cohorts 1 and 2 (Methods)."
  )

  ini({
    # Structural parameters -- Dimelow 2021 Table 2, published in mL/day and
    # mL and divided by 1000 here to give L/day and L.
    lcl <- log(0.158); label("Clearance at the reference covariates (L/day)") # Table 2: CL = 158 mL/day (RSE 3.6%)
    lvc <- log(1.927); label("Central volume of distribution at the reference covariates (L)") # Table 2: V1 = 1927 mL (RSE 4.0%)
    lq <- log(0.701); label("Intercompartmental clearance at FFM 34.4 kg (L/day)") # Table 2: Q = 701 mL/day (RSE 18.6%)
    lvp <- log(1.622); label("Peripheral volume of distribution at FFM 34.4 kg (L)") # Table 2: V2 = 1622 mL (RSE 15.2%)

    # Covariate effects -- Dimelow 2021 Table 2. The FFM exponent on CL is
    # shared by Q and the one on V1 by V2 (Results, 'Final Model': 'exponents
    # for the CL and Q (0.691) and for V1 and V2 (0.944)').
    cov_ffm_cl <- 0.691; label("Power exponent of baseline FFM on CL and Q (unitless)") # Table 2: x (BFFM/34.4)^theta on CL = 0.691
    cov_ffm_vc <- 0.944; label("Power exponent of baseline FFM on V1 and V2 (unitless)") # Table 2: x (BFFM/34.4)^theta on V1 = 0.944
    cov_crcl_cl <- 0.561; label("Power exponent of baseline eGFR on CL (unitless)") # Table 2: x (BEGFR/105.21)^theta = 0.561
    cov_immunoglobulin_g_cl <- 0.396; label("Power exponent of baseline IgG on CL (unitless)") # Table 2: x (BIGG/14.5)^theta = 0.396
    cov_upcr_cl <- 0.184; label("Power exponent of baseline urine protein-to-creatinine ratio on CL (unitless)") # Table 2: x (BPROT/0.132)^theta = 0.184
    cov_wbc_vc <- 0.245; label("Power exponent of baseline WBC on V1 (unitless)") # Table 2: x (BWBC/5.9)^theta = 0.245

    # IIV -- log-scale variances, Dimelow 2021 Table 2 (no IIV on Q)
    etalcl + etalvc ~ c(0.0477, 0.0366, 0.0620) # Table 2: w2 CL = 0.0477, w2 CL/V1 = 0.0366, w2 V1 = 0.0620
    etalvp ~ 0.434 # Table 2: w2 V2 = 0.434

    # Residual error -- Dimelow 2021 Table 2 (variances) converted to SDs
    propSd <- 0.2973; label("Proportional residual error (fraction)") # Table 2: sigma2 proportional = 0.0884 -> sqrt = 0.2973
    addSd <- fixed(0.118); label("Additive residual error (ug/mL)") # Table 2: sigma2 additive = 0.0139, held at the adult-model value; Results: SD 0.118 ug/mL
  })
  model({
    # Covariate effects (Dimelow 2021 Table 2), all baseline values
    ffm_cl <- (FFM / 34.4)^cov_ffm_cl
    ffm_vc <- (FFM / 34.4)^cov_ffm_vc
    crcl_cl <- (CRCL / 105.21)^cov_crcl_cl
    igg_cl <- (IMMUNOGLOBULIN_G / 14.5)^cov_immunoglobulin_g_cl
    upcr_cl <- (UPCR_BL / 0.132)^cov_upcr_cl
    wbc_vc <- (WBC / 5.9)^cov_wbc_vc

    cl <- exp(lcl + etalcl) * ffm_cl * crcl_cl * igg_cl * upcr_cl
    vc <- exp(lvc + etalvc) * ffm_vc * wbc_vc
    q <- exp(lq) * ffm_cl
    vp <- exp(lvp + etalvp) * ffm_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Linear two-compartment model with constant-rate IV infusion into central
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Serum belimumab concentration: mg / L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
