Wang_2020_vancomycin <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for vancomycin in 92 Chinese",
    "pediatric patients with hematological malignancies (Wang 2020; age 0.4-17.1 years,",
    "weight 7.0-70.0 kg). Clearance scales with Schwartz-formula estimated glomerular",
    "filtration rate as a power function (reference 145 mL/min/1.73 m^2, exponent 0.741)",
    "and with actual body weight via a sigmoidal body-weight-dependent allometric exponent",
    "K = WT^gamma / (WT^gamma + k50^gamma) (reference 25 kg, gamma = -0.856, k50 = 6.53 kg).",
    "Central volume (22.3 L) carries no covariates or inter-individual variability.",
    "Residual variability follows an exponential error model (Eq. 4, Y = IPRED * exp(eps)).",
    sep = " "
  )
  reference <- paste(
    "Wang H, Huang L, Wang J, Ni Y, Zhu Z, Gao P, Hu Y, Zhang L, Yang J, Fang L.",
    "Population Pharmacokinetic Study of Vancomycin in Chinese Pediatric Patients",
    "with Hematological Malignancies. Pharmacotherapy. 2020;40(12):1201-1209.",
    "doi:10.1002/phar.2473",
    sep = " "
  )
  vignette <- "Wang_2020_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte  = "vancomycin",
      units    = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description        = "Actual body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Wang 2020 Table 1: mean 26.4 (SD 12.6) kg, median 24.3 (range 7.0-70.0) kg.",
        "Enters CL via the body-weight-dependent exponent (BDE) model (Eq. 11 and Eq. 13):",
        "(WT / 25)^K with K = WT^hill_cl / (WT^hill_cl + k50_cl^hill_cl), where reference",
        "weight is 25 kg, hill_cl = -0.856, and k50_cl = 6.53 kg. The exponent K decreases",
        "from ~0.49 in infants (7 kg) to ~0.12 in adolescents (70 kg) (Discussion, p. 1207).",
        sep = " "
      ),
      source_name        = "BW"
    ),
    CRCL = list(
      description        = "Estimated glomerular filtration rate (eGFR) calculated by the Schwartz formula",
      units              = "mL/min/1.73 m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Wang 2020 Table 1: mean 144.9 (SD 35.8), median 139.0 (range 58.9-247.3) mL/min/1.73 m^2.",
        "Calculated via the Schwartz formula (Eq. 1, p. 1203): eGFR = k * height (cm) / SCr (umol/L),",
        "with k = 40 (term infant < 1 year), 49 (boys 1-12 years and girls >= 1 year), and 62",
        "(boys >= 12 years). Enters CL as (CRCL / 145)^0.741 (Eq. 13, Table 2). Stored under",
        "canonical CRCL per inst/references/covariate-columns.md (BSA-normalized eGFR).",
        sep = " "
      ),
      source_name        = "eGFR"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description        = "Sex (female indicator)",
      units              = "(unitless)",
      type               = "binary",
      reference_category = "male",
      notes              = "Screened on CL via scale model (Eq. 9) and not retained (p. 1203). Cohort: 51/92 (55.4%) male, 41/92 (44.6%) female (Table 1).",
      source_name        = "gender"
    ),
    AGE = list(
      description        = "Chronological age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL (including maturation Eq. 10 and age-dependent exponent Eq. 12) and not retained; BW-dependent exponent Eq. 11 gave superior fit (p. 1204-1205). Table 1: mean 7.5 (SD 3.8), median 7.0 (range 0.4-17.1) years.",
      source_name        = "age"
    ),
    HT = list(
      description        = "Body height",
      units              = "cm",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Used to compute Schwartz eGFR (Eq. 1, p. 1203); not retained directly in the final model. Table 1: mean 125.3 (SD 27.8), median 124.0 (range 62.0-180.0) cm.",
      source_name        = "height"
    ),
    CREAT = list(
      description        = "Serum creatinine",
      units              = "umol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened directly on CL and used to compute Schwartz eGFR (Eq. 1); eGFR was retained instead (p. 1203, 1205). Table 1: mean 44.0 (SD 10.9), median 42.0 (range 25.0-127.0) umol/L.",
      source_name        = "serum creatinine"
    ),
    BUN = list(
      description        = "Blood urea nitrogen",
      units              = "mmol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL and not retained (p. 1203). Table 1: mean 3.2 (SD 1.7), median 2.8 (range 0.4-9.1) mmol/L.",
      source_name        = "blood urea nitrogen"
    ),
    CYSC = list(
      description        = "Serum cystatin C",
      units              = "mg/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL and not retained (p. 1203). Table 1: mean 0.8 (SD 0.3), median 0.7 (range 0.4-1.8) mg/L.",
      source_name        = "cystatin C"
    ),
    ALB = list(
      description        = "Serum albumin",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL and not retained (p. 1203). Table 1: mean 36.2 (SD 5.6), median 35.9 (range 21.8-50.5) g/L.",
      source_name        = "albumin"
    ),
    NEUT = list(
      description        = "Absolute neutrophil count",
      units              = "cell/mm^3",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL both continuously and categorically (< 500 cell/mm^3, 71/144 [49.3%] samples) and not retained (p. 1203, 1208). Table 1: mean 1503.0 (SD 2669.6), median 170.0 (range 0.0-17420.0) cell/mm^3.",
      source_name        = "absolute neutrophil count"
    ),
    HGB = list(
      description        = "Hemoglobin",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL and not retained (p. 1203). Table 1: mean 84.7 (SD 14.2), median 83.0 (range 35.0-134.0) g/L.",
      source_name        = "hemoglobin"
    )
  )

  population <- list(
    species          = "human",
    n_subjects       = 92L,
    n_studies        = 1L,
    n_observations   = 144L,
    age_range        = "0.4-17.1 years",
    age_median       = "7.0 years (mean 7.5, SD 3.8)",
    weight_range     = "7.0-70.0 kg",
    weight_median    = "24.3 kg (mean 26.4, SD 12.6)",
    sex_female_pct   = 44.6,
    race_ethnicity   = c(Asian_Chinese = 100),
    disease_state    = "Pediatric patients with hematological malignancies (acute leukemia 73/92 [79.3%]) receiving intravenous vancomycin for suspected or documented Gram-positive bacterial infections; 71/144 (49.3%) sampling occasions had febrile neutropenia (ANC < 500 cell/mm^3).",
    dose_range       = "Initial dose 40-60 mg/kg/day IV intermittent infusion over 60 min, divided 2-4 times daily, adjusted by TDM; observed daily dose mean 53.5 (SD 13.5), median 52.1 (range 24.4-95.1) mg/kg/day.",
    regions          = "China (single tertiary-care children's hospital: Children's Hospital, Zhejiang University School of Medicine, Hangzhou, Zhejiang)",
    renal_function   = "Schwartz eGFR mean 144.9 (SD 35.8), median 139.0 (range 58.9-247.3) mL/min/1.73 m^2; serum creatinine mean 44.0 (SD 10.9), median 42.0 (range 25.0-127.0) umol/L; patients on renal replacement therapy excluded.",
    co_medication    = "Sodium bicarbonate (urine alkalinization) present in 27/144 (18.7%) samples; screened as the only comedication > 10% prevalence and not retained in final model.",
    notes            = paste(
      "Baseline demographics from Wang 2020 Table 1 (retrospective TDM cohort, Feb 2017 - Dec 2018).",
      "144 serum vancomycin concentrations from 92 children: 141 trough samples at 8.6 +/- 1.5 h post-dose",
      "(mean 7.5 +/- 5.8 mg/L, median 5.9, range 3.0-49.1 mg/L) and 3 peak samples at 1.5 +/- 0.6 h post-dose",
      "(27.8, 32.9, and 18.87 mg/L). Measured by CMIA (ARCHITECT i2000SR, Abbott; linear range 3-100 mg/L,",
      "intra-/inter-assay CV < 10%; BLQ < 3.0 mg/L excluded). Fit in NONMEM 7.3 (FOCE-I); evaluated by GOF",
      "(Fig. 1), 2000-run nonparametric bootstrap (Table 2; 93.5% success rate), NPDE (Fig. 2), and VPC (Appendix S1).",
      "Daily vancomycin dose and type of hematological malignancy were also screened on CL and not retained.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Wang 2020 Table 2 and Eq. 13, p. 1205-1206).
    # Reference subject: actual body weight WT = 25 kg and Schwartz eGFR = 145 mL/min/1.73 m^2.
    lcl <- log(4.18); label("Clearance at WT = 25 kg and eGFR = 145 mL/min/1.73 m^2 (L/h)") # Table 2 'CLp (L/hr)' = 4.18 (RSE 7%; bootstrap median 4.21, 95% CI 2.61-4.92)
    lvc <- log(22.3); label("Central volume of distribution (L)")                             # Table 2 'Vp (L)' = 22.3 (RSE 13.60%; bootstrap median 22.57, 95% CI 9.48-30.42)

    # Renal-function covariate effect on CL (Eq. 13, Table 2): (eGFR / 145)^0.741.
    e_crcl_cl <- 0.741; label("Power exponent on (eGFR / 145 mL/min/1.73 m^2) for CL (unitless)") # Table 2 'eGFR effect on CL' = 0.741 (RSE 16.10%; bootstrap median 0.73, 95% CI 0.41-0.95)

    # Body-weight-dependent allometric exponent (BDE) on CL (Eq. 11 and Eq. 13, Table 2):
    #   CL = CLp * (eGFR / 145)^e_crcl_cl * (WT / 25)^K
    #   K  = WT^hill_cl / (WT^hill_cl + k50_cl^hill_cl)
    # Parameter naming follows Wang_2012_propofol.R (hill_cl, k50_cl).
    # hill_cl (paper symbol gamma) is estimated on its natural scale and is negative (-0.856),
    # so K declines sigmoidally from ~0.49 at 7 kg to ~0.12 at 70 kg.
    hill_cl <- -0.856; label("Hill coefficient (gamma) of the BW-dependent CL exponent (unitless)")          # Table 2 'BW-dependent exponent model gamma' = -0.856 (RSE 65.30%; bootstrap median -0.88, 95% CI -125.1 to -0.21)
    k50_cl  <- 6.53;   label("Body weight at 50% decrease of the BW-dependent CL exponent (kg)")             # Table 2 'k50 (kg)' = 6.53 (RSE 104%; bootstrap median 6.34, 95% CI 0.04-19.49)

    # Inter-individual variability (Eq. 2: P_i = TV(P) * exp(eta); Table 2).
    # Log-normal variance omega^2 = log(CV^2 + 1) = log(1 + 0.257^2) = 0.06396.
    # No IIV on V was estimated in the final model (141/144 samples were trough concentrations).
    etalcl ~ log(1 + 0.257^2) # Table 2 'Between-subject variability CL (%)' = 25.7 (RSE 18%; bootstrap median 24.29, 95% CI 10.92-34.01)

    # Residual unexplained variability (Eq. 4, p. 1203; Results, p. 1205; Table 2, p. 1206).
    # Eq. 4 writes Y = IPRED * exp(eps) (exponential / log-normal error, called 'proportional'
    # in the paper). In NONMEM FOCE-I this maps to lnorm(expSd) with SD = 0.2696.
    expSd <- 0.2696; label("Exponential residual error SD on log concentration scale (unitless)") # Table 2 'Residual variability Proportional error (%)' = 26.96 (RSE 24.2%; bootstrap median 27.00, 95% CI 19.52-35.44); Eq. 4 Y = IPRED * exp(eps)
  })

  model({
    # 1. Body-weight-dependent allometric exponent K on CL (Wang 2020 Eq. 11 and Eq. 13)
    k_cl <- WT^hill_cl / (WT^hill_cl + k50_cl^hill_cl)

    # 2. Individual PK parameters (Eq. 2 and Eq. 13; no IIV or covariates on V)
    cl <- exp(lcl + etalcl) * (CRCL / 145)^e_crcl_cl * (WT / 25)^k_cl
    vc <- exp(lvc)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment IV ODE (60-min intermittent IV infusion enters central directly)
    d/dt(central) <- -kel * central

    # 5. Serum concentration (mg / L = mg/L) and exponential residual error (Eq. 4)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
