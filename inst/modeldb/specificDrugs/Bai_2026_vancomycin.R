Bai_2026_vancomycin <- function() {
  description <- "One-compartment population PK model for intravenous vancomycin in hospitalised adults with liver dysfunction (Bai 2026), fitted in Phoenix NLME to sparse therapeutic-drug-monitoring concentrations from 105 patients. Clearance is a power function of CKD-EPI eGFR normalised to 101.7 mL/min/1.73 m^2 and volume of distribution a power function of serum albumin normalised to 30.5 g/L; log-normal between-subject variability on both and a proportional residual error."
  reference <- "Bai H, Yun J, Wang Z, Liu W. Population pharmacokinetics of vancomycin in patients with liver dysfunction. Front Pharmacol. 2026;17:2000197. doi:10.3389/fphar.2026.2000197"
  vignette <- "Bai_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Intravenous infusions (Methods 'Drug administration'); concentrations are
  # total vancomycin measured in EDTA plasma by LC-MS/MS (Methods 'Therapeutic
  # drug monitoring').
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate by the CKD-EPI creatinine equation, BSA-indexed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name eGFR (printed 'GFR' in the clearance equation). Methods: CKD-EPI equation from age, sex and serum creatinine, indexed to 1.73 m^2; the serum creatinine closest in time to each concentration (within 7 days) was used. Enters clearance as (CRCL / 101.7)^1.26; 101.7 is the cohort median (Table 1: mean 97.89, SD 34.39, median 101.7, range 3.3-188.9).",
      source_name = "eGFR"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name ALB. Enters volume of distribution as (ALB / 30.5)^1.36; 30.5 g/L is the cohort median (Table 1: mean 30.86, SD 3.39, median 30.5, range 18.9-40.4). The Discussion presents the positive exponent as an empirical association rather than a protein-binding effect.",
      source_name = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Actual body weight at hospital admission",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 'PopPK analysis') but not retained in the final model (Discussion). Table 1: mean 63.40 kg (SD 11.09), range 40-100. Used only to express V per kilogram (147.47 L / 63.4 kg = 2.33 L/kg, Discussion)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 105L,
    n_observations = 163L,
    n_studies = 1L,
    n_sites = 1L,
    age_range = "19-79 years",
    age_mean = "54.35 years (SD 15.05) (Table 1)",
    weight_range = "40-100 kg",
    weight_mean = "63.40 kg (SD 11.09) (Table 1)",
    sex_female_pct = 26.7,
    race_ethnicity = "Not reported (single centre in Beijing, China)",
    disease_state = "Hospitalised adults with liver dysfunction (discharge diagnosis of underlying liver disease) receiving vancomycin for suspected or confirmed Gram-positive infection. Etiologies: HBV 34.3%, alcoholic liver disease 10.5%, HCV 6.7%, autoimmune liver disease 3.8%. 55.2% decompensated cirrhosis; 45.7% concurrent hepatocellular carcinoma or intrahepatic cholangiocarcinoma; 20.0% acute-on-chronic liver failure; 47.6% concurrent renal dysfunction. ALBI score -1.37 (SD 0.50); ALBI grade 1/2/3 = 1/43/61 patients.",
    dose_range = "Intravenous vancomycin (Vancocin); dose empirically adjusted to trough concentration, renal function and clinical response. Individual doses not reported.",
    regions = "China (Beijing YouAn Hospital of Capital Medical University), September 2023 to December 2025",
    renal_function = "CKD-EPI eGFR 97.89 (SD 34.39) mL/min/1.73 m^2, median 101.7, range 3.3-188.9; serum creatinine 77.21 (SD 76.99) umol/L (Table 1).",
    hepatic_function = "Albumin 30.86 (SD 3.39) g/L, median 30.5, range 18.9-40.4; total bilirubin 161.53 (SD 178.29) umol/L; ALT 56.89 U/L; AST 100.21 U/L; prothrombin time 12.49 s (Table 1).",
    sampling = "Sparse TDM: 163 concentrations, mostly troughs drawn 0.5 h before the next infusion; 1.55 samples per patient (72 patients with one sample). Observed concentrations 17.04 (SD 10.49) mg/L, range 1.2-55.0.",
    notes = "Retrospective single-centre cohort; 123 patients screened, 105 included. Phoenix NLME 8.3.5; stepwise covariate modelling (forward p < 0.05, backward p < 0.01). One-compartment chosen over two-compartment (OFV 1226.04 vs 1234.57)."
  )

  ini({
    # Bai 2026 Table 3 (final model) and the two printed final-model equations:
    #   CL_i = 4.40 x (GFR / 101.7)^1.26 x exp(eta_CL,i)
    #   V_i  = 147.47 x (ALB / 30.5)^1.36 x exp(eta_V,i)
    lcl <- log(4.40)
    label("Clearance at CRCL = 101.7 mL/min/1.73 m^2 (L/h)") # Table 3 exp(theta1) CL = 4.40 L/h (RSE 7.18%); CL equation
    lvc <- log(147.47)
    label("Volume of distribution at ALB = 30.5 g/L (L)") # Table 3 exp(theta2) V = 147.47 L (RSE 14.22%); V equation

    cov_crcl_cl <- 1.26
    label("Power exponent of (CRCL / 101.7) on CL (unitless)") # Table 3 theta3 'Effect of eGFR on CL' = 1.26 (RSE 11.58%)
    cov_alb_vc <- 1.36
    label("Power exponent of (ALB / 30.5) on V (unitless)") # Table 3 theta4 'Effect of ALB on V' = 1.36 (RSE 23.04%)

    # Between-subject variability. Table 3's 'Inter-individual variability%'
    # column (26.97 for CL, 61.46 for V) is read as the Phoenix Omega
    # variance x 100. Figure 2 Q-Q slopes give EBE SDs of about 0.35 (CL)
    # and 0.45 (V); with omega^2 = 0.2697 and 0.6146 the implied
    # 1 - SD(EBE)/omega shrinkages are 33% and 43%, matching Table 3's 33.26%
    # and 42.95%. The log(1 + CV^2) reading (omega SD 0.265 for CL) cannot
    # produce an EBE SD of 0.35. No covariance (Figure 3; Results).
    etalcl ~ 0.2697 # Table 3 CL 'Inter-individual variability%' 26.97 (RSE 7.75%), read as omega^2 x 100
    etalvc ~ 0.6146 # Table 3 V 'Inter-individual variability%' 61.46 (RSE 22.28%), read as omega^2 x 100

    propSd <- 0.42
    label("Proportional residual error (fraction)") # Table 3 sigma1 'Proportional residual error' = 0.42 (RSE 10.71%)
  })
  model({
    cl <- exp(lcl + etalcl) * (CRCL / 101.7)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (ALB / 30.5)^cov_alb_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg and volume in L, so central / vc is in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
