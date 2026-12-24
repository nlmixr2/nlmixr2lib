Shi_2026_vancomycin <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for vancomycin in adult hospitalized burn patients,",
    "with power scaling of clearance by estimated creatinine clearance (reference 111.67 mL/min),",
    "exponential inter-individual variability on clearance and volume of distribution, and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Shi Y, Yao Y, He X, Bian X, Yu X, Fang J, Wang H, Dou Y.",
    "Vancomycin population pharmacokinetics in patients with burns.",
    "Front Med (Lausanne). 2026;13:1829805. doi:10.3389/fmed.2026.1829805",
    "(PMID: 42440663; PMCID: PMC13333703).",
    sep = " "
  )
  vignette <- "Shi_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description        = "Estimated creatinine clearance (raw, not BSA-normalized)",
      units              = "mL/min",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Shi 2026 Table 1: cohort mean 116.82 +/- 40.38 mL/min (Table 5 lists 120.32 +/- 43.72 mL/min).",
        "Reference value 111.67 mL/min in Equation 2: CL (L/h) = 6.73 * (CrCL / 111.67)^0.708.",
        "Recorded from the clinical chart on the actual test date (Methods); exact estimating equation",
        "is not printed in Methods (Discussion cites Cockcroft-Gault / CrCL estimation in burn patients).",
        "Stored under canonical CRCL in raw mL/min without BSA normalization.",
        sep = " "
      ),
      source_name        = "CrCL"
    )
  )

  # Screened in stepwise covariate modeling (Supplementary Tables S2-S3) but
  # not retained in the final model; documented here only and not referenced in model().
  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened on CL and V in forward selection (Supplementary Table S2, source name AGE;",
        "cohort mean 44.04 +/- 13.94 years in Table 1, 45.03 +/- 14.28 years in Table 5).",
        "Not retained after CrCL entered on CL in Round 1.",
        sep = " "
      ),
      source_name        = "AGE"
    ),
    SEXF = list(
      description        = "Sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = paste(
        "Screened as additive shift on CL and V in forward selection (Supplementary Table S2, source name GEND).",
        "Not retained. Cohort sex balance is reported as 60 male / 33 female (35.5% female) in Results and Discussion",
        "text, and as 63 male (67.74%, implying 32.26% female) in Table 1.",
        sep = " "
      ),
      source_name        = "GEND"
    ),
    BMI = list(
      description        = "Body mass index",
      units              = "kg/m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened on CL and V in forward selection (Supplementary Table S2, source name BMI;",
        "cohort mean 23.54 +/- 3.28 kg/m^2 in Table 1). Entered on V (exponential form) in forward selection",
        "Round 2 (dOFV = -5.217, p < 0.05), then removed in backward elimination Round 2 (Table S3, dOFV = +5.217 < 10.83).",
        sep = " "
      ),
      source_name        = "BMI"
    )
  )

  population <- list(
    species              = "human",
    n_subjects           = 93L,
    n_studies            = 1L,
    n_concentrations     = 183L,
    age_range            = ">= 18 years (inclusion criterion; mean 44.04 +/- 13.94 years in Table 1)",
    bmi_mean_sd          = "23.54 +/- 3.28 kg/m^2 (Table 1)",
    sex_female_pct       = 35.5,
    race_ethnicity       = "Not reported (single-center Chinese hospital cohort)",
    disease_state        = "Adult hospitalized patients with burns and confirmed infection receiving IV vancomycin (excluding patients requiring renal replacement therapy or experiencing serious adverse drug reactions)",
    burn_characteristics = paste(
      "Burn cause (Table 1): flame 59 (63.44%), hydrothermal solution 15 (16.13%), electrical shock 8 (8.60%),",
      "heating power 7 (7.53%), chemical agents 4 (4.30%).",
      "Burn surface (%TBSA, Table 1): <30% in 51 (54.84%), 30%-50% in 15 (16.13%), >50% in 27 (29.03%);",
      "mean 35.10 +/- 28.75 %TBSA (Table 5).",
      "Third-degree burn area (Table 1): <2% in 34 (36.56%), 2%-10% in 25 (26.88%), >10% in 34 (36.56%).",
      "Median days since injury (DSI) at vancomycin initiation: 4 days (6 patients treated within 48 h).",
      sep = " "
    ),
    renal_function       = "Estimated CrCL mean 116.82 +/- 40.38 mL/min (Table 1; Table 5 lists 120.32 +/- 43.72 mL/min); reference 111.67 mL/min in Equation 2",
    dose_range           = "1 g (1000 mg) IV infusion over 3 h every 12 h, no loading dose",
    regions              = "China (single center: Department of Burns, Ruijin Hospital, Shanghai, 2017-2019)",
    notes                = paste(
      "Prospective, open-label clinical PK study (Ethics approval M012017; Shi 2026 Table 1).",
      "183 steady-state trough (0.5 h pre-dose) and peak (1 h post-infusion) serum concentrations",
      "(range 0.1-46.2 mg/L; Abbott i2000 immunoassay quantification range 0.24-100 mg/L) obtained after",
      ">= 3 doses (steady state assumed after 5 doses) from 93 adult burn patients.",
      "Minor internal reporting discrepancies in source: Results/Discussion state 60 male and 33 female (35.5% female)",
      "while Table 1 lists 63 male (67.74%); Table 1 lists age 44.04 +/- 13.94 years and CrCL 116.82 +/- 40.38 mL/min",
      "while Table 5 lists 45.03 +/- 14.28 years and 120.32 +/- 43.72 mL/min.",
      "Additional non-retained covariates screened in Supplementary Tables S2-S3: burn cause (REASON; entered",
      "forward Round 3 on CL, removed backward Round 1), days since injury (DSI), and burn surface area (AREA).",
      "An independent external cohort of 9 burn patients was used to compare trough and peak predictions against Clincalc (Table 4).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Shi 2026 Table 2, Table 3, Equations 1-2)
    lcl <- log(6.73); label("Clearance at reference CrCL of 111.67 mL/min (L/h)")  # Shi 2026 Table 2/3 & Eq 2: TVCL = 6.73 L/h (RSE 4%)
    lvc <- log(49.1); label("Central volume of distribution (L)")                   # Shi 2026 Table 2/3 & Eq 1: TVV = 49.1 L (RSE 5%)

    # Covariate effect on CL (Shi 2026 Table 2, Table 3, Equation 2)
    e_crcl_cl <- 0.708; label("Power exponent of CrCL on CL (unitless)")            # Shi 2026 Table 2/3 & Eq 2: theta1 = 0.708 (RSE 14%)

    # Inter-individual variability (Shi 2026 Table 2, Table 3, Table S1 footnote a)
    # Table S1 footnote a defines BSV = sqrt(exp(omega^2) - 1), so omega^2 = log(CV^2 + 1).
    # CL: log(0.3790^2 + 1) = 0.134217; V: log(0.3620^2 + 1) = 0.123141.
    etalcl ~ 0.134217  # Shi 2026 Table 2 'BSV_CL [%CV]' = 37.90% (RSE 12%, shrinkage 7%); omega^2 = log(0.3790^2 + 1)
    etalvc ~ 0.123141  # Shi 2026 Table 2 'BSV_V [%CV]' = 36.20% (RSE 17%, shrinkage 24%); omega^2 = log(0.3620^2 + 1)

    # Residual variability (Shi 2026 Table 2, Table 3)
    propSd <- 0.141; label("Proportional residual error (fraction)")                # Shi 2026 Table 2 'Proportional error [%CV]' = 14.1% (RSE 19%, shrinkage 49%); Table 3 sigma_pro = 14.10%
  })

  model({
    # Individual PK parameters (Shi 2026 Equations 1-2, Table S1 footnote a)
    cl <- exp(lcl + etalcl) * (CRCL / 111.67)^e_crcl_cl
    vc <- exp(lvc + etalvc)

    # Micro-constant
    kel <- cl / vc

    # One-compartment linear IV ODE system (NONMEM ADVAN1 TRANS2)
    d/dt(central) <- -kel * central

    # Observation (mg / L = mg/L) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
