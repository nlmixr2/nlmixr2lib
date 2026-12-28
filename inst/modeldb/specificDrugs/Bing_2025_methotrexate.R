Bing_2025_methotrexate <- function() {
  description <- "Joint parent-metabolite population PK model for high-dose intravenous methotrexate (MTX) and its main metabolite 7-hydroxymethotrexate (7-OHMTX) in pediatric patients with non-Hodgkin lymphoma (Bing 2025). Two-compartment MTX disposition with first-order elimination linked via a fixed 10% metabolic fraction (Fm = 0.1) to a one-compartment 7-OHMTX metabolite model, with a power covariate effect of aspartate aminotransferase (AST, centered at 27 U/L) on MTX peripheral volume of distribution."
  reference <- "Bing H, Ma Y, Xu J, Ling Q, Duan Y, Zhao L. Impact of Methotrexate and 7-Hydroxymethotrexate Exposure on Renal Toxicity in Pediatric Non-Hodgkin Lymphoma. Cancer Med. 2025;14(2):e70516. doi:10.1002/cam4.70516"
  vignette <- "Bing_2025_methotrexate"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect centered on the cohort median 27 U/L (Table 1 median 27.0 U/L, mean +/- SD 35.1 +/- 30.2 U/L, range 6.6-207.6 U/L; Results final covariate equation). Enters MTX peripheral volume of distribution (VpMTX).",
      source_name = "AST"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained. Cohort median 9.25 years (Table 1 prints 9.3 years; mean 9.6 +/- 3.5 years, range 3.3-16.9 years)."
    ),
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric body-weight scaling (0.75 on clearances, 1.0 on volumes) was tested during base-model development (Methods) and WT was screened in covariate analysis; not retained in the final model (Table 2, Results). Cohort median 24.65 kg (Table 1 prints 24.7 kg; mean 34.2 +/- 18.0 kg, range 12.2-99.0 kg in Table 1 / 13.2-99 kg in Results text)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained. Cohort median 15 kg/m^2 (mean 16.1 +/- 4.1 kg/m^2, range 10.2-32.3 kg/m^2; Table 1)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained in PK parameters (used clinically for dosing in g/m^2). Cohort median 1.2 m^2 (mean 1.1 +/- 0.36 m^2, range 0.5-1.7 m^2; Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate analysis (paper coded gender as 1 = male, 2 = female; Equation 6); not retained. 12 female (20.0%) and 48 male (80.0%) patients (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source column SCr); not retained. Cohort median 35.5 umol/L (mean 42.2 +/- 22.5 umol/L, range 12.5-126.8 umol/L; Table 1)."
    ),
    CRCL = list(
      description = "Glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened in covariate analysis (source column GFR); not retained. Cohort median 145.5 mL/min/1.73 m^2 (mean 146.4 +/- 56.3, range 48.8-312.9; Table 1)."
    ),
    URIC_ACID = list(
      description = "Serum uric acid",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source column UA); not retained. Cohort median 235.6 umol/L (mean 240.6 +/- 93.1, range 19.8-743.7; Table 1)."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source column TP); not retained. Cohort median 63.6 g/L (mean 63.2 +/- 7.5, range 40.3-82.7; Table 1)."
    ),
    TBA = list(
      description = "Total bile acids",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained. Cohort median 4.9 umol/L (mean 6.3 +/- 5.0, range 0.77-29.3; Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source column TB); not retained. Cohort median 10.3 umol/L (mean 12.3 +/- 6.8, range 3.4-42.6; Table 1)."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source column gamma-GGT); not retained. Cohort median 28.3 U/L (mean 36.3 +/- 24.7, range 7.6-167.2; Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained. Cohort median 30.5 U/L (mean 46.0 +/- 49.5, range 5.2-352.1; Table 1)."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in covariate analysis; not retained. Cohort median 116.0 U/L (mean 127.7 +/- 46.7, range 58-256; Table 1)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "methotrexate",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "methotrexate",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    central_7ohmtx = list(
      analyte = "7-hydroxymethotrexate",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60,
    n_studies = 1,
    n_observations = 280,
    age_range = "3.3-16.9 years",
    age_median = "9.25 years (Table 1 prints 9.3 years; mean 9.6 +/- 3.5 years)",
    weight_range = "12.2-99.0 kg (Table 1; Results text prints 13.2-99 kg)",
    weight_median = "24.65 kg (Table 1 prints 24.7 kg; mean 34.2 +/- 18.0 kg)",
    bsa_range = "0.5-1.7 m^2",
    bsa_median = "1.2 m^2 (mean 1.1 +/- 0.36 m^2)",
    sex_female_pct = 20.0,
    hepatic_function = "AST median 27.0 U/L (range 6.6-207.6); ALT median 30.5 U/L (range 5.2-352.1); ALP median 116.0 U/L (range 58-256); GGT median 28.3 U/L (range 7.6-167.2); TBILI median 10.3 umol/L (range 3.4-42.6)",
    renal_function = "SCr median 35.5 umol/L (range 12.5-126.8); GFR median 145.5 mL/min/1.73 m^2 (range 48.8-312.9); 10 of 45 monitored patients developed AKI",
    disease_state = "Pediatric non-Hodgkin lymphoma (NHL): 47 B-cell lymphoma (78.3%), 13 T-cell lymphoma (21.7%)",
    dose_range = "High-dose intravenous MTX: typically 3 g/m^2 over 3-4 h for B-cell lymphoma and 5 g/m^2 over 24 h (1/10 over 0.5 h followed by 9/10 over 23.5 h) for lymphoblastic / T-cell lymphoma, with hydration, urine alkalinization, and leucovorin rescue starting at 42 h",
    regions = "China (Beijing Children's Hospital, Capital Medical University, September 2022 - July 2023)",
    notes = "Baseline demographics in Bing 2025 Table 1. Prospective study; 280 plasma samples (140 MTX, 140 7-OHMTX) collected starting at 45 h after MTX administration every 24 h until MTX dropped below 0.1 umol/L, assayed by HPLC-MS/MS (LLOQ 1 ng/mL). Fitted in Phoenix NLME 8.3 (FOCE ELS) via a sequential two-step approach (MTX parameters fitted first and held constant while fitting 7-OHMTX). Pathological subtype (B-cell vs T-cell lymphoma) and urea (median 3.6 mmol/L, range 1.1-11.9) were also summarized/screened and not retained."
  )

  ini({
    # Structural PK parameters (Table 2, Final model column; Methods and Results)
    lvc <- log(258.2); label("MTX central volume of distribution (L)") # Table 2, final model 'tvVcMTX (L)' = 258.2 (RSE 71.4%)
    lvp <- log(321.6); label("MTX peripheral volume of distribution at AST 27 U/L (L)") # Table 2, final model 'tvVpMTX (L)' = 321.6 (RSE 20.1%)
    lcl <- log(56.7); label("MTX central clearance (L/h)") # Table 2, final model 'tvCLMTX (L/h)' = 56.7 (RSE 12.8%)
    lq <- log(19.2); label("MTX intercompartmental clearance (L/h)") # Table 2, final model 'tvQMTX (L/h)' = 19.2 (RSE 24.2%)
    fm <- fixed(0.1); label("Fraction of MTX clearance metabolized to 7-OHMTX (fraction)") # Methods and Results: Fm fixed at 10% (0.1) per ref [30]
    lvc_7ohmtx <- log(173.4); label("7-OHMTX central volume of distribution (L)") # Table 2, final model 'tvVc7-OHMTX (L)' = 173.4 (RSE 21.2%)
    lcl_7ohmtx <- log(10.6); label("7-OHMTX clearance (L/h)") # Table 2, final model 'tvCL7-OHMTX (L/h)' = 10.6 (RSE 12.6%)

    # Covariate effect (Table 2 and Results final equation for VpMTX)
    cov_ast_vp <- -0.4; label("Power exponent of AST/27 on MTX peripheral volume (unitless)") # Table 2, final model 'theta AST' = -0.4 (RSE -47.5%); Results eq. 8

    # Inter-individual variability (Table 2, Final model '%CV' converted via omega^2 = log(CV^2 + 1))
    etalvc ~ 1.5438 # Table 2, final model 'eta VcMTX, %CV' = 191.9 (RSE 106.6%); log(1.919^2 + 1) = 1.5438
    etalvp ~ 0.01701 # Table 2, final model 'eta VpMTX, %CV' = 13.1 (RSE 81.2%); log(0.131^2 + 1) = 0.01701
    etalcl ~ 0.04437 # Table 2, final model 'eta CLMTX, %CV' = 21.3 (RSE 27.2%); log(0.213^2 + 1) = 0.04437
    etalvc_7ohmtx ~ 0.2736 # Table 2, final model 'eta V7-OHMTX, %CV' = 56.1 (RSE 42.9%); log(0.561^2 + 1) = 0.2736
    etalcl_7ohmtx ~ 0.07969 # Table 2, final model 'eta CL7-OHMTX, %CV' = 28.8 (RSE 19.5%); log(0.288^2 + 1) = 0.07969

    # Residual error (Table 2, Final model; proportional error model, Equation 3)
    propSd <- 0.27; label("MTX proportional residual error (fraction)") # Table 2, final model 'sigma MTX' = 0.27 (RSE 10.8%)
    propSd_7ohmtx <- 0.25; label("7-OHMTX proportional residual error (fraction)") # Table 2, final model 'sigma 7-OHMTX' = 0.25 (RSE 17.1%)
  })

  model({
    # Individual parameters (Equation 1 and Results VpMTX covariate equation)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp) * (AST / 27)^cov_ast_vp
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    vc_7ohmtx <- exp(lvc_7ohmtx + etalvc_7ohmtx)
    cl_7ohmtx <- exp(lcl_7ohmtx + etalcl_7ohmtx)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_7ohmtx <- cl_7ohmtx / vc_7ohmtx

    # Three-compartment chain ODE system (Figure 1):
    # IV infusion of MTX (umol) into central; fraction fm of MTX elimination
    # enters the 7-OHMTX central compartment (1:1 molar stoichiometry).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_7ohmtx) <- fm * kel * central - kel_7ohmtx * central_7ohmtx

    # Observations (umol / L = umol/L) and proportional residual error (Equation 3)
    Cc <- central / vc
    Cc_7ohmtx <- central_7ohmtx / vc_7ohmtx
    Cc ~ prop(propSd)
    Cc_7ohmtx ~ prop(propSd_7ohmtx)
  })
}
