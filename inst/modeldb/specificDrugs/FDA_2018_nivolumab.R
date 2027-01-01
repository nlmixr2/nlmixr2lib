FDA_2018_nivolumab <- function() {
  description <- "Two-compartment population PK model with sigmoidal time-varying clearance for intravenous nivolumab (anti-PD-1 IgG4) monotherapy in adults with solid tumors and classical Hodgkin lymphoma, pooled from 19 studies (N = 3458), with weight, eGFR, sex, performance status, race and tumor-type (gastric cancer, cHL, other) effects (sponsor model printed in FDA BLA 125554/S-048, 2018; the PK model behind the 480 mg every-4-weeks regimen)"
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.1 Population PK Analyses, Table 3 'Parameter Estimates of the Final POPPK Model' (source: sponsor's POPPK report Table 4.1.1-1) and Table 1 (geometric-mean exposures). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf"
  vignette <- "FDA_2018_nivolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (CL_BBWT = 0.584) and on VC (VC_BBWT = 0.619). The reference weight (80 kg) is not printed in the review: the footnotes of Table 3 are cropped off the reproduced image. 80 kg is the reference of every Bristol-Myers Squibb nivolumab population PK model built on the same theta numbering (Bajaj 2017, Zhang 2019b, Zhao 2025, FDA 2017 S-034 and S-041 reviews); see the vignette Assumptions.",
      source_name = "BBWT"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (CL_GFR = 0.137) with reference 90 mL/min/1.73 m^2. The reference value is not printed in this review (cropped Table 3 footnotes); it is the reference of the same BMS model lineage. Stored under the canonical CRCL; the source covariate is baseline eGFR (BGFR).",
      source_name = "BGFR"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effect on CL (CL_SEX = -0.161) and on VC (VC_SEX = -0.142). Male reference as in the BMS model lineage; the negative signs (females lower CL and VC) agree with every sibling model.",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline Eastern Cooperative Oncology Group performance-status indicator (1 if PS > 0, else 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status = 0)",
      notes = "Exponential effect on CL (CL_PS = 0.172; exp(0.172) = 1.19).",
      source_name = "PS"
    ),
    RACE_BLACK = list(
      description = "Race indicator: Black / African American",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other)",
      notes = "Exponential effect on CL (CL_RAAA, theta27 = 0.0576; RSE 70.5%, 95% CI spans zero).",
      source_name = "RAAA"
    ),
    RACE_ASIAN = list(
      description = "Race indicator: Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other)",
      notes = "Exponential effect on CL (CL_RAAS, theta28 = -0.0769).",
      source_name = "RAAS"
    ),
    TUMTP_GASTRIC = list(
      description = "Tumor-type indicator: gastric cancer",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (second-line-or-later NSCLC when TUMTP_HODGKIN_CLASSICAL and TUMTP_OTHER are also 0)",
      notes = "Exponential effect on CL (CL_GC, theta21 = 0.186). The review prints the symbol only; 'GC' is gastric cancer in the BMS nivolumab model lineage (Zhao 2025 control stream: 'IF (TTYPE_I .EQ. 7) TVCL = TVCL * EXP(CL_GC)').",
      source_name = "GC"
    ),
    TUMTP_HODGKIN_CLASSICAL = list(
      description = "Tumor-type indicator: classical Hodgkin lymphoma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (second-line-or-later NSCLC when TUMTP_GASTRIC and TUMTP_OTHER are also 0)",
      notes = "Exponential effect on CL (CL_CHL, theta30 = -0.320; exp(-0.320) = 0.726, i.e. 27% lower CL than the NSCLC reference).",
      source_name = "CHL"
    ),
    TUMTP_OTHER = list(
      description = "Tumor-type indicator: tumor types other than second-line-or-later NSCLC, gastric cancer and classical Hodgkin lymphoma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (second-line-or-later NSCLC when TUMTP_GASTRIC and TUMTP_HODGKIN_CLASSICAL are also 0)",
      notes = "Exponential effect on CL (CL_OTH, theta15 = 0.0214; RSE 77.6%, 95% CI -0.017 to 0.055). The review does not print which tumor types the pool contains. In the BMS lineage (Zhang 2019b theta15 = CL_OTH; Zhao 2025 TTYPE coding) the reference is second-line-or-later NSCLC and the 'other' pool collects every other tumor type except gastric cancer and cHL, which carry their own effects: here melanoma, RCC, SCCHN, urothelial carcinoma, SCLC, colorectal cancer, first-line NSCLC and the remaining phase 1 tumors.",
      source_name = "OTH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3458L,
    n_studies = 19L,
    n_observations = "18645 nivolumab serum concentrations",
    age_range = "Adults; the review does not print the demographics of the population PK data set",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Solid tumors and hematological malignancy on nivolumab monotherapy: melanoma, NSCLC, RCC, SCCHN, urothelial carcinoma, classical Hodgkin lymphoma and other tumor types (gastric, colorectal, small-cell lung cancer and phase 1 tumors)",
    dose_range = "Nivolumab IV 0.1 to 10 mg/kg; about 83% received 3 mg/kg every 2 weeks as a single agent. Simulated regimens: 3 mg/kg Q2W, 240 mg Q2W and 480 mg Q4W.",
    regions = "Global",
    notes = "Model fitted by the sponsor (Bristol-Myers Squibb) as the 'previously developed popPK model' and applied in BLA 125554/S-048 to predict exposures for 480 mg every 4 weeks; the FDA reviewer re-ran the model evaluation (goodness of fit, pcVPC) and the exposure simulations in 3203 patients with tumor types of interest (Table 1). Population size, sample count and study count from Section 4.1.1."
  )

  ini({
    # Table 3 (PDF p. 162; sponsor's POPPK report Table 4.1.1-1). Reference
    # subject (BMS lineage, footnotes cropped from the review): male, 80 kg,
    # eGFR 90 mL/min/1.73 m^2, ECOG PS 0, white or other race, NSCLC 2L+.
    lcl <- log(0.0108)
    label("Baseline clearance CL at the reference covariates (L/h)") # Table 3: CL_REF [L/h] theta1 = 0.0108 (RSE 2.88%)
    lvc <- log(4.26)
    label("Central volume of distribution VC at the reference covariates (L)") # Table 3: VC_REF [L] theta2 = 4.26 (RSE 0.932%)
    lq <- log(0.0334)
    label("Intercompartmental clearance Q (L/h)") # Table 3: Q_REF [L/h] theta3 = 0.0334 (RSE 5.69%)
    lvp <- log(2.64)
    label("Peripheral volume of distribution VP (L)") # Table 3: VP_REF [L] theta4 = 2.64 (RSE 3.41%)

    # Covariate effects on baseline CL: power form for continuous, exponential
    # for categorical covariates.
    cov_wt_cl <- 0.584
    label("Power exponent of baseline body weight on CL (unitless)") # Table 3: CL_BBWT theta7 = 0.584 (RSE 5.58%)
    cov_crcl_cl <- 0.137
    label("Power exponent of baseline eGFR on CL (unitless)") # Table 3: CL_GFR theta9 = 0.137 (RSE 16.6%)
    cov_sexf_cl <- -0.161
    label("Exponential coefficient of female sex on CL (unitless)") # Table 3: CL_SEX theta12 = -0.161 (RSE 10.2%)
    cov_ecog_ge1_cl <- 0.172
    label("Exponential coefficient of ECOG PS > 0 on CL (unitless)") # Table 3: CL_PS theta13 = 0.172 (RSE 8.02%)
    cov_tumtp_other_cl <- 0.0214
    label("Exponential coefficient of other tumor types on CL, versus NSCLC 2L+ (unitless)") # Table 3: CL_OTH theta15 = 0.0214 (RSE 77.6%)
    cov_tumtp_gastric_cl <- 0.186
    label("Exponential coefficient of gastric cancer on CL, versus NSCLC 2L+ (unitless)") # Table 3: CL_GC theta21 = 0.186 (RSE 26.1%)
    cov_race_black_cl <- 0.0576
    label("Exponential coefficient of African American race on CL (unitless)") # Table 3: CL_RAAA theta27 = 0.0576 (RSE 70.5%)
    cov_race_asian_cl <- -0.0769
    label("Exponential coefficient of Asian race on CL (unitless)") # Table 3: CL_RAAS theta28 = -0.0769 (RSE 34.3%)
    cov_tumtp_hodgkin_classical_cl <- -0.320
    label("Exponential coefficient of classical Hodgkin lymphoma on CL, versus NSCLC 2L+ (unitless)") # Table 3: CL_CHL theta30 = -0.320 (RSE 8.44%)

    # Covariate effects on VC.
    cov_wt_vc <- 0.619
    label("Power exponent of baseline body weight on VC (unitless)") # Table 3: VC_BBWT theta17 = 0.619 (RSE 5.80%)
    cov_sexf_vc <- -0.142
    label("Exponential coefficient of female sex on VC (unitless)") # Table 3: VC_SEX theta18 = -0.142 (RSE 12.7%)

    # Time-varying CL: sigmoid Emax in time since the first dose acting on
    # log CL. T50 is in hours (BMS lineage; Table 3 prints no unit).
    cl_time_max <- -0.311
    label("Maximal change in log-clearance over time, Emax (unitless)") # Table 3: CL_EMAX theta24 = -0.311 (RSE 10.8%)
    lcl_t50 <- log(1400)
    label("Time to half-maximal change in CL, T50 (h)") # Table 3: CL_T50 theta25 = 1.40E+03 (RSE 5.44%)
    cl_time_hill <- 2.77
    label("Hill coefficient of the time-varying CL (unitless)") # Table 3: HILL theta26 = 2.77 (RSE 19.1%)

    # Inter-individual variability: Table 3 prints variances with the SD (or,
    # for the covariance, the correlation) in parentheses.
    etalcl + etalvc ~ c(
      0.111,
      0.0361, 0.127
    ) # Table 3: omega2 CL = 0.111 (SD 0.333); omega CL:VC = 0.0361 (corr 0.304); omega2 VC = 0.127 (SD 0.356)
    etalvp ~ 0.231 # Table 3: omega2 VP = 0.231 (SD 0.481)
    etacl_time_max ~ 0.0509 # Table 3: omega2 EMAX = 0.0509 (SD 0.226); additive on Emax

    # Residual error: PERR is listed among the thetas (theta6), i.e. the
    # proportional residual SD with the NONMEM sigma fixed to 1.
    propSd <- 0.206
    label("Proportional residual error SD (fraction)") # Table 3: PERR [-] theta6 = 0.206 (RSE 2.51%)
  })

  model({
    # Individual baseline PK parameters (at the first dose)
    cl_base <- exp(lcl + etalcl) *
      (WT / 80)^cov_wt_cl *
      (CRCL / 90)^cov_crcl_cl *
      exp(cov_sexf_cl * SEXF) *
      exp(cov_ecog_ge1_cl * ECOG_GE1) *
      exp(cov_race_black_cl * RACE_BLACK) *
      exp(cov_race_asian_cl * RACE_ASIAN) *
      exp(cov_tumtp_gastric_cl * TUMTP_GASTRIC) *
      exp(cov_tumtp_hodgkin_classical_cl * TUMTP_HODGKIN_CLASSICAL) *
      exp(cov_tumtp_other_cl * TUMTP_OTHER)

    vc <- exp(lvc + etalvc) *
      (WT / 80)^cov_wt_vc *
      exp(cov_sexf_vc * SEXF)

    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Time-varying clearance; t is time since the first dose (h), so the
    # first dose must be at t = 0. Emax carries an additive random effect.
    cl_t50 <- exp(lcl_t50)
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
