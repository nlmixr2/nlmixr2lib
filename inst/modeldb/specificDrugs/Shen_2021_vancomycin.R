Shen_2021_vancomycin <- function() {
  description <- "One-compartment IV population PK model for vancomycin unifying Chinese adults and children (Shen 2021), fitted to the pooled data of 380 adults and 108 paediatric patients (median age 0.456 years) with Gram-positive infections from a prospective multicenter observational study. Clearance scales with creatinine clearance (power 0.516, reference 90.28 mL/min) and body weight (power 0.646, reference 58.25 kg); volume scales with age (power 0.33, reference 55 years) and body weight (power 0.349, reference 58.25 kg). Exponential IIV on CL and V; proportional residual error."
  reference <- "Shen K, Fan Y, Yang M, Chen Y, Tao J, Lu G, Zhang H, Huang Q, Zhang J. Modeling Approach to Optimizing Dose Regimen of Vancomycin for Chinese Pediatric Patients with Gram-Positive Bacterial Infections. Front Pharmacol. 2021;12:648668. doi:10.3389/fphar.2021.648668"
  vignette <- "Shen_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance; estimating equation not reported. For children the bedside Schwartz eGFR (mL/min/1.73 m^2, used as computed, not de-indexed by BSA) reproduces the paper's Table 6 probabilities of target attainment; for adults the Cockcroft-Gault creatinine clearance (raw mL/min) of the parent adult model is assumed.",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Shen 2021 Eq. (1): CL = 3.83 * (CLCr/90.28)^0.516 * (WT/58.25)^0.646. Methods list 'creatinine clearance rate [CLCr]' among the renal-function covariates but never give its formula. The 90.28 mL/min reference is not identified in the text; it is presumably the pooled adult + paediatric median. The vignette shows that the bedside Schwartz estimate for children reproduces the paper's own Monte Carlo PTA (Table 6) for the 0-3 month and 3 month-12 year bands, where the Cockcroft-Gault reading underpredicts clearance per kg by about 20-40%.",
      source_name = "CLCr"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Shen 2021 Eq. (1)-(2), reference 58.25 kg on both CL and V (not identified in the text; presumably the pooled adult + paediatric median). Paediatric Table 1: median 5.40 kg (range 0.900-55.0).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Shen 2021 Eq. (2), reference 55 years on V (presumably the pooled median; not identified in the text). Paediatric Table 1: median 0.456 years (range 0.0164-13.0). Enters V as a power term, so V falls steeply in neonates: (0.05/55)^0.33 = 0.10.",
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "categorical",
      notes = "Shen 2021 Methods: gender tested as a potential covariate; not retained in Eq. (1)-(2)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Shen 2021 Methods: height tested; not retained. Paediatric Table 1: median 0.600 m (range 0.300-1.70)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Shen 2021 Methods: BMI tested; not retained. Paediatric Table 1: median 14.7 (range 3.60-34.3)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Shen 2021 Results: BSA evaluated when the adult and paediatric data were pooled; not retained. Paediatric Table 1: median 0.289 m^2 (range 0.132-1.65)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Shen 2021 Methods: serum creatinine tested; its information enters the final model through CLCr. Paediatric Table 1: median 20.0 umol/L (range 9.00-83.0)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Shen 2021 Methods: albumin tested; not retained. Paediatric Table 1: median 36.0 g/L (range 2.90-47.0)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 488L,
    n_studies = 1L,
    age_range = "Paediatric patients 0.0164-13.0 years (6 days to 13 years), pooled with adults",
    age_median = "0.456 years in the paediatric subset (mean 1.47, SD 2.63); 90 of 108 children were younger than 3 years",
    weight_range = "Paediatric 0.900-55.0 kg",
    weight_median = "5.40 kg in the paediatric subset (mean 8.47, SD 9.22)",
    race_ethnicity = "Chinese",
    disease_state = "Gram-positive bacterial infections with clinical and microbiological evidence (bloodstream, pulmonary, urinary tract, central nervous system, endocarditis), treated with vancomycin for at least 5 days under therapeutic drug monitoring",
    dose_range = "Individual doses and infusion durations not reported. Recommended after simulation: 60-80 mg/kg/day every 6 or 8 h (< 12 years) and 50-60 mg/kg/day every 6 or 8 h (> 12 years).",
    regions = "China (13 hospitals, including 2 paediatric hospitals)",
    renal_function = "Paediatric serum creatinine median 20.0 umol/L (range 9.00-83.0); creatinine clearance summary not reported",
    n_concentrations = "251 in the 108 children (troughs within 0.5 h before and peaks 0.5-1 h after the fifth dose); adult count not reported in this paper",
    notes = "Period I of a prospective, multicenter, open-label observational study of vancomycin (ChiCTR-OPC-16007920). The final model was fitted in NONMEM 7.3.0 (FOCE-I) to the pooled data of 108 children from 2 paediatric hospitals and the 380 adults of the authors' earlier adult model (Shen 2018, Clin Infect Dis 67(Suppl 2):S256-S262). Assay: FPIA or CMIA, calibration range 3.00-100 mg/L. External validation used 23 further children from Period II. Demographics are reported for the children only (Table 1)."
  )

  ini({
    # Structural parameters: Shen 2021 Table 2 'Final model' column and
    # Eq. (1)-(2). The reference subject has CLCr 90.28 mL/min, WT 58.25 kg
    # and AGE 55 years.
    lcl <- log(3.83)
    label("Clearance at CLCr 90.28 mL/min and WT 58.25 kg (L/h)") # Shen 2021 Table 2 theta1 CL = 3.83 L/h (RSE 2.3%, 95% CI 3.655-4.005); Eq. (1)
    lvc <- log(44.7)
    label("Volume of distribution at AGE 55 y and WT 58.25 kg (L)") # Shen 2021 Table 2 theta2 V = 44.7 L (RSE 3%, 95% CI 42.093-47.307); Eq. (2)

    cov_crcl_cl <- 0.516
    label("Power exponent of (CRCL/90.28) on CL (unitless)") # Shen 2021 Table 2 theta3 'CLCr effect on CL' = 0.516 (RSE 7.1%); Eq. (1)
    cov_wt_cl <- 0.646
    label("Power exponent of (WT/58.25) on CL (unitless)") # Shen 2021 Table 2 theta4 'Body weight effect on CL' = 0.646 (RSE 4.1%); Eq. (1)
    cov_age_vc <- 0.33
    label("Power exponent of (AGE/55) on V (unitless)") # Shen 2021 Table 2 theta5 'Age effect on V' = 0.33 (RSE 15.7%); Eq. (2)
    cov_wt_vc <- 0.349
    label("Power exponent of (WT/58.25) on V (unitless)") # Shen 2021 Table 2 theta6 'Body weight effect on V' = 0.349 (RSE 30.4%); Eq. (2)

    # IIV: exponential (the e^eta terms of Eq. 1-2). Table 2 prints the
    # NONMEM $OMEGA variances: omega1 0.204 +/- 1.96 * 9.8% * 0.204 gives
    # 0.165-0.243 against the bootstrap CI 0.164-0.242, so the RSE and hence
    # the estimate are on the variance scale. CVs: sqrt(exp(0.204)-1) = 47.6%
    # on CL, sqrt(exp(0.0427)-1) = 20.9% on V.
    etalcl ~ 0.204 # Shen 2021 Table 2 omega1 'CL IIV' = 0.204 (RSE 9.8%, shrinkage 9.6%)
    etalvc ~ 0.0427 # Shen 2021 Table 2 omega2 'V IIV' = 0.0427 (RSE 41%, shrinkage 56.2%)

    # Residual error: a single 'Residual error' sigma1 = 0.0749, read as the
    # $SIGMA variance of a proportional error, so SD = sqrt(0.0749) = 0.2737.
    # The error form is not printed; an additive reading (SD 0.27 mg/L) is
    # implausible against a 3-100 mg/L assay range.
    propSd <- 0.2737
    label("Proportional residual error (fraction)") # Shen 2021 Table 2 sigma1 'Residual error' = 0.0749 (variance) -> sqrt(0.0749) = 0.2737
  })
  model({
    cl <- exp(lcl + etalcl) * (CRCL / 90.28)^cov_crcl_cl * (WT / 58.25)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (AGE / 55)^cov_age_vc * (WT / 58.25)^cov_wt_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg, volume in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
