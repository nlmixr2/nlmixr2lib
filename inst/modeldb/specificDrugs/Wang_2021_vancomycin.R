Wang_2021_vancomycin <- function() {
  description <- "Two-compartment IV population PK model for vancomycin in 11 critically ill adults undergoing continuous venovenous hemofiltration (CVVH) (Wang 2021). Clearance is the sum of a patient arm, allometrically scaled by body weight (exponent 0.75) and an inverse power of serum albumin centred at 29 g/L, and a hemofiltration arm linear in the weight-normalized ultrafiltration rate; central volume scales linearly with body weight. Exponential IIV on total clearance and proportional residual error."
  reference <- "Wang C, Zhang C, Li X, Zhao S, He N, Zhai S, Ge Q. Dose Optimization of Vancomycin for Critically Ill Patients Undergoing CVVH: A Prospective Population PK/PD Analysis. Antibiotics (Basel). 2021;10(11):1392. doi:10.3390/antibiotics10111392"
  vignette <- "Wang_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2021 Eq. 1-2: allometric (WT/70)^0.75 on the patient arm of CL and linear (WT/70) on Vc. Also the denominator that converts the effluent flow into the weight-normalized ultrafiltration rate the hemofiltration arm uses. Table 1: median 70 kg, IQR 22.5, range 52-90.",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2021 Eq. 1: (29/ALB)^alpha on the patient arm of CL, i.e. lower albumin raises clearance. Reference 29 g/L as printed (Table 1 median 28.6 g/L, IQR 5.1, range 26-39). The Discussion states the measured albumin is used whether or not the patient received albumin supplementation.",
      source_name = "ALB"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "CVVH ultrafiltration (effluent) flow rate, absolute",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2021 reports the ultrafiltration rate UFR weight-normalized in mL/kg/h (Table 1: median 33.3, IQR 6.5, range 18-39) and Eq. 1 adds UFR * beta to CL. In CVVH the whole effluent is ultrafiltrate (substitution fluid plus net fluid removal), so UFR is the effluent flow. The canonical column is absolute mL/h; the model recovers UFR = RRT_CRRT_EFFLUENT_FLOW / WT. Multiply a mL/kg/h prescription by body weight on ingestion. All patients were on CVVH for >= 16 h/day; the model was not fitted to off-circuit periods.",
      source_name = "UFR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 2 (power on CL): not significant. Table 1 median 63 years, range 20-83."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Wang 2021 Table S1 model 3 (proportional on CL): not significant; also correlated with weight (Sect. 2.2.2). 5/11 female."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 5 (power on CL): not significant."
    ),
    APACHE_II = list(
      description = "APACHE II score",
      units = "points",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 6 (power on CL): not significant. Table 1 median 24, range 9-27."
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units = "points",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 7 (power on CL): not significant. Table 1 median 9, range 5-12."
    ),
    SBP = list(
      description = "Systolic blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 8 (power on CL): not significant."
    ),
    DBP = list(
      description = "Diastolic blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 9 (power on CL): not significant."
    ),
    HR = list(
      description = "Heart rate",
      units = "beats/min",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 10 (power on CL): not significant."
    ),
    RESP_RATE = list(
      description = "Respiratory rate",
      units = "breaths/min",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 11 ('RE', power on CL): not significant."
    ),
    BODYTEMP = list(
      description = "Body temperature",
      units = "degC",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 12 ('TEM', power on CL): not significant."
    ),
    URINE_VOL_24H = list(
      description = "Urine volume",
      units = "mL/24h",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 13 ('UV', exponential on CL): not significant. Table 1 urinary output median 300 mL, range 0-3340; 3 anuric and 3 oliguric patients."
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 14 (linear on CL): not significant."
    ),
    RBC = list(
      description = "Red blood cell count",
      units = "10^12 cells/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 15 (exponential on CL): not significant."
    ),
    WBC = list(
      description = "White blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 16 (power on CL): not significant."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 17 (power on CL): not significant."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 18 (exponential on CL): not significant."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 19 ('TBIL', power on CL): not significant."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mmol/L",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 21 (power on CL): not significant."
    ),
    CRCL = list(
      description = "Creatinine clearance before CVVH (raw, not BSA-normalized; estimating equation not stated)",
      units = "mL/min",
      type = "continuous",
      notes = "Wang 2021 Table S1 model 22 ('CLCR', exponential on CL): not significant. Table 1 median 29.1 mL/min, range 11-66; 9/11 below 40 mL/min."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    n_concentrations = 131L,
    age_range = "20-83 years",
    age_median = "63 years",
    weight_range = "52-90 kg",
    weight_median = "70 kg",
    sex_female_pct = 45.5,
    race_ethnicity = "Not reported (single-centre Chinese cohort)",
    disease_state = "Critically ill adults in a surgical ICU receiving intravenous vancomycin for documented or suspected multidrug-resistant Gram-positive infection while on CVVH (>= 72 h in total, >= 16 h/day). APACHE II median 24 (9-27), SOFA median 9 (5-12).",
    dose_range = "0.5 g IV q24h, q12h or q8h (empirical dosing per the Sanford Guide)",
    regions = "China (Peking University Third Hospital, Beijing)",
    renal_function = "Creatinine clearance before CVVH median 29.1 mL/min (11-66); urinary output median 300 mL (0-3340), 3 anuric and 3 oliguric; CVVH ultrafiltration rate median 33.3 mL/kg/h (18-39)",
    albumin = "Serum albumin median 28.6 g/L (26-39)",
    notes = "Wang 2021 Table 1. Prospective study January 2018 to January 2020. Samples at pre-dose and 0.5, 1, 2, 4, 6, 8, 10 and 12 h after the first dose on CVVH, repeated on day 3; CMIA assay on the Abbott ARCHITECT platform. NONMEM 7.3, FOCE-I."
  )

  ini({
    # Structural parameters (Wang 2021 Table 2, reference WT 70 kg, ALB 29 g/L).
    # lcl is CLPOP, the patient (non-hemofilter) arm only; the hemofiltration
    # arm UFR * beta is added in model() (Eq. 1).
    lcl <- log(1.15)
    label("Patient (non-hemofilter) clearance at 70 kg and albumin 29 g/L, CLPOP (L/h)") # Wang 2021 Table 2: CLPOP = 1.15 L/h (RSE 17%)
    lvc <- log(16.9)
    label("Central volume of distribution at 70 kg (L)") # Wang 2021 Table 2: Vc = 16.9 L (RSE 11%)
    lvp <- log(25.9)
    label("Peripheral volume of distribution (L)") # Wang 2021 Table 2: Vp = 25.9 L (RSE 19%)
    lq <- log(7.72)
    label("Intercompartmental clearance (L/h)") # Wang 2021 Table 2: Q = 7.72 L/h (RSE 18%)

    # Covariate effects (Wang 2021 Eq. 1-2)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on (WT/70) for the patient arm of CL (unitless)") # Wang 2021 Eq. 1: (WT/70)^0.75; not among the Table 2 estimates
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on (WT/70) for Vc (unitless)") # Wang 2021 Eq. 2: Vc = Vc,POP x (WT/70); not among the Table 2 estimates
    cov_alb_cl <- 5.52
    label("Exponent on (29/ALB) for the patient arm of CL (unitless)") # Wang 2021 Table 2: alpha, ALB effect on CL = 5.52 (RSE 20%); Eq. 1 (29/ALB)^alpha
    cov_effl_cl_crrt <- 0.0377
    label("Slope of the hemofiltration arm of CL on the weight-normalized ultrafiltration rate (L/h/(mL/kg/h))") # Wang 2021 Table 2: beta, UFR effect on CL = 0.0377 (RSE 14%); Eq. 1 + UFR x beta

    # Inter-individual variability. Table 2 footnote: for variability terms the
    # RSE refers to the variance estimate, so the values are omega^2 / sigma^2.
    etalcl ~ 0.0647 # Wang 2021 Table 2: IIV CL = 0.0647 (RSE 28%), variance

    # Residual error: proportional (Sect. 2.2.1, Eq. 6). Table 2 'RV
    # (proportional)' = 0.0507 is sigma^2, so the SD is sqrt(0.0507).
    propSd <- 0.2252
    label("Proportional residual error (fraction)") # Wang 2021 Table 2: RV (proportional) = 0.0507 (RSE 22%) variance -> sqrt = 0.2252
  })
  model({
    # Weight-normalized CVVH ultrafiltration rate in mL/kg/h (Wang 2021 'UFR').
    ufr <- RRT_CRRT_EFFLUENT_FLOW / WT

    # Wang 2021 Eq. 1: CL = CLPOP * (WT/70)^0.75 * (29/ALB)^alpha + UFR * beta.
    # The exponential IIV (Sect. 4.5.2, P = Ppop * exp(eta)) multiplies the
    # typical total clearance.
    cl_pat <- exp(lcl) * (WT / 70)^cov_wt_cl * (29 / ALB)^cov_alb_cl
    cl_crrt <- cov_effl_cl_crrt * ufr
    cl <- (cl_pat + cl_crrt) * exp(etalcl)
    # Eq. 2-4
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
