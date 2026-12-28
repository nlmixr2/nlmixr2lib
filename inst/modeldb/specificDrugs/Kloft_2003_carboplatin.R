Kloft_2003_carboplatin <- function() {
  description <- "Two-compartment population PK model for high-dose intravenous carboplatin (ultrafiltrable platinum expressed as carboplatin) in adult men with relapsed or refractory germ cell cancer receiving high-dose chemotherapy with autologous stem cell rescue, with linear-additive covariate regressions of 24-hour urine creatinine clearance and body height on CL, body weight on Vc, and weight, height, age and creatinine clearance on k12 (Kloft 2003)"
  reference <- "Kloft C, Siegert W, Beyer J, Jaehde U. Individualised dosing strategy for high-dose carboplatin in patients with germ cell cancer. Br J Cancer. 2003;89(5):787-794. doi:10.1038/sj.bjc.6601215"
  vignette <- "Kloft_2003_carboplatin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance measured by 24-hour urine collection (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column CLCR24h (Kloft 2003 Methods 'Toxicity evaluation' and Table 2). Measured from a 24-hour urine collection in raw mL/min, NOT BSA-normalized; stored under the canonical CRCL column following the raw measured-CrCl pattern of Chauzy_2022_ceftaroline.R. Enters CL and k12 as linear-additive terms with no centring (Kloft 2003 Table 2, Eq. 1). Baseline value before high-dose chemotherapy. Eligibility required CRCL >= 70 mL/min; the cohort mean is not printed (Table 1 lists only serum creatinine, mean 0.96 mg/dL).",
      source_name = "CLCR24h"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-additive term on CL and k12, uncentred (Kloft 2003 Table 2). Cohort mean 178.5 cm, SD 7.1 (Table 1).",
      source_name = "Height"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-additive term on Vc and k12, uncentred (Kloft 2003 Table 2). Cohort mean 76.7 kg, SD 14.5 (Table 1).",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-additive term on k12, uncentred (Kloft 2003 Table 2). Cohort mean 34.0 years, range 20-54 (Table 1 and Results).",
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested in the stepwise covariate regression but not selected for any PK parameter (Kloft 2003 Methods and Discussion). Used only to compute the protocol dose of 500 mg/m^2/day.",
      source_name = "BSA"
    ),
    CONMED_IFOSFAMIDE = list(
      description = "Concomitant ifosfamide (CEI regimen) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = CET regimen (thiotepa)",
      notes = "Tested in the stepwise covariate regression but not selected (Kloft 2003 Methods).",
      source_name = "ifosfamide comedication"
    )
  )

  compartmentData <- list(
    central = list(analyte = "carboplatin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "carboplatin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    n_observations = 557L,
    age_range = "20-54 years",
    age_median = "32.9 years",
    weight_range = "mean 76.7 kg (SD 14.5), median 74.0 kg",
    height = "mean 178.5 cm (SD 7.1), median 178.0 cm",
    bsa = "mean 1.9 m^2 (SD 0.2)",
    sex_female_pct = 0,
    race_ethnicity = "Not reported",
    disease_state = "Poor-risk relapsed or refractory germ cell tumours, all pretreated with cisplatin-based conventional-dose chemotherapy, eligible for high-dose chemotherapy with autologous stem cell rescue",
    dose_range = "Carboplatin 500 mg/m^2/day as a 1-h IV infusion on three consecutive days (1500 mg/m^2 total; 20% reduction if creatinine clearance 70-85 mL/min), with etoposide plus ifosfamide (CEI, n = 12) or thiotepa (CET, n = 17); absolute total doses 1950-3300 mg, mean 2757 mg",
    renal_function = "Creatinine clearance >= 70 mL/min required; serum creatinine mean 0.96 mg/dL (SD 0.15); six patients had 70-85 mL/min and received the reduced dose",
    regions = "Germany (single centre)",
    notes = "Kloft 2003 Table 1 and Patients and Methods. Sex is not tabulated; the cohort is taken as male because the paper applies the male forms of the Calvert and Chatelut equations to every patient. Concentrations are platinum in plasma ultrafiltrate (flameless AAS) multiplied by the carboplatin:platinum molar-mass ratio 1.903. Software: P-Pharm 1.4."
  )

  ini({
    # All structural parameters stay on the linear scale: P-Pharm estimated
    # them there, the CL and k12 intercepts are negative, and the random
    # effects are additive on that scale.
    # Clearance (mL/min): CL = -124.4 + 0.408 * CLCR24h + 1.05 * Height
    # (Kloft 2003 Table 2 final model, Eq. 1).
    cl_int <- -124.4; label("Intercept of the CL regression (mL/min)") # Table 2 final model CL 'Intercept' = -124.4
    cov_crcl_cl <- 0.408; label("Slope of CL on 24-h urine creatinine clearance (unitless)") # Table 2 final model CL coefficient 'CLCR24h: 0.408'
    cov_ht_cl <- 1.05; label("Slope of CL on body height (mL/min/cm)") # Table 2 final model CL coefficient 'Height: 1.05'

    # Central volume (L): Vc = 12.9 + 0.091 * Weight (Table 2 final model)
    vc_int <- 12.9; label("Intercept of the Vc regression (L)") # Table 2 final model Vc 'Intercept' = 12.9
    cov_wt_vc <- 0.091; label("Slope of Vc on body weight (L/kg)") # Table 2 final model Vc coefficient 'Weight: 0.091'

    # k12 (1/h): k12 = -0.026 - 4.7e-4 * Weight + 7.5e-4 * Height
    #                  - 6.4e-4 * Age - 8.1e-5 * CLCR24h (Table 2 final model)
    k12_int <- -0.026; label("Intercept of the k12 regression (1/h)") # Table 2 final model k12 'Intercept' = -2.6 x 10^-2
    cov_wt_k12 <- -4.7e-4; label("Slope of k12 on body weight (1/h/kg)") # Table 2 final model k12 coefficient 'Weight: -4.7 x 10^-4'
    cov_ht_k12 <- 7.5e-4; label("Slope of k12 on body height (1/h/cm)") # Table 2 final model k12 coefficient 'Height: 7.5 x 10^-4'
    cov_age_k12 <- -6.4e-4; label("Slope of k12 on age (1/h/year)") # Table 2 final model k12 coefficient 'Age: -6.4 x 10^-4'
    cov_crcl_k12 <- -8.1e-5; label("Slope of k12 on 24-h urine creatinine clearance (1/h/(mL/min))") # Table 2 final model k12 coefficient 'CLCR24h: -8.1 x 10^-5'

    # k21 (1/h): no covariates
    k21 <- 0.023; label("Peripheral-to-central rate constant k21 (1/h)") # Table 2 final model k21 mean = 0.023

    # Interindividual variability: additive (normally distributed) random
    # effects with the Table 2 final-model variances in the parameters' own
    # units (Methods: 'interindividual ... variability, assumed to be normally
    # distributed ... and modelled as additive error').
    etacl ~ 171 # Table 2 final model CL variance = 171 (mL/min)^2
    etavc ~ 2.5 # Table 2 final model Vc variance = 2.5 L^2
    etak12 ~ 6.6e-5 # Table 2 final model k12 variance = 6.6 x 10^-5 (1/h)^2
    etak21 ~ 2.1e-5 # Table 2 final model k21 variance = 2.1 x 10^-5 (1/h)^2

    # Residual error: proportional (Methods: 'residual ... variability modelled
    # as proportional heteroscedastic error'); Results: 'The residual
    # variability was 6.8%'.
    propSd <- 0.068; label("Proportional residual error (fraction)") # Results 'Population PK': residual variability 6.8%
  })

  model({
    # Covariate regressions of Kloft 2003 Eq. 1 / Table 2, with the additive
    # random effects added on the parameters' natural scale.
    cl_mlmin <- cl_int + cov_crcl_cl * CRCL + cov_ht_cl * HT + etacl
    vc <- vc_int + cov_wt_vc * WT + etavc
    k12 <- k12_int + cov_wt_k12 * WT + cov_ht_k12 * HT + cov_age_k12 * AGE + cov_crcl_k12 * CRCL + etak12
    k21_i <- k21 + etak21

    # CL is reported in mL/min and the rate constants in 1/h; convert CL to L/h
    cl <- cl_mlmin * 60 / 1000
    kel <- cl / vc

    d/dt(central) <- -kel * central - k12 * central + k21_i * peripheral1
    d/dt(peripheral1) <- k12 * central - k21_i * peripheral1

    # mg / L = ug/mL of carboplatin in plasma ultrafiltrate
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
