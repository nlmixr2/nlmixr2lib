FDA_2017_nivolumab_mcrc <- function() {
  description <- "Two-compartment population PK model with sigmoidal time-varying clearance for intravenous nivolumab (anti-PD-1 IgG4) in adults with advanced solid tumors including metastatic colorectal cancer and glioblastoma, with tumor-type effects on baseline CL and on the maximal CL change over time (FDA BLA 125554/S-034, 2017)"
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-034 (Opdivo, nivolumab; MSI-H/dMMR metastatic colorectal cancer) Clinical Pharmacology Review, Section 4.2 Results of Applicant's Analysis (Reference ID 4119384; signed July 6, 2017; approval date July 31, 2017). Sponsor (Bristol-Myers Squibb Company) PopPK analysis, Table 2 (sponsor's Pop-PK report Table 1), Figure 3 and Figure 4. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/125554Orig1s034.pdf"
  vignette <- "FDA_2017_nivolumab_mcrc"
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
      notes = "Power scaling on CL (0.561) and on VC (0.758) with reference weight 80 kg (Figure 3: 'Baseline Body Weight 80 (50.7 - 110) [kg]', reference (P05 - P95) of the pooled data set).",
      source_name = "BBWT"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (0.157) with reference 90 mL/min/1.73 m^2 (Figure 3: 'Baseline eGFR 90 (47.9 - 115) [mL/min/1.73m^2]'). Stored under the canonical CRCL; the source covariate is baseline eGFR (BGFR). The creatinine equation is not stated in the review.",
      source_name = "BGFR"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effect on CL (-0.154) and on VC (-0.129); Figure 3 labels the contrast 'Female:Male (N=388:696)', so male is the reference and females have lower CL (85.7%) and VC (87.9%).",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline Eastern Cooperative Oncology Group performance-status indicator (1 if PS > 0, else 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status = 0)",
      notes = "Exponential effect on CL (0.117; exp(0.117) = 1.12, Figure 3 'PS >0:=0 (N=751:333)' 112%).",
      source_name = "PS"
    ),
    RACE_BLACK = list(
      description = "Race indicator: Black / African American",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other; Figure 3 'AA:W/Other')",
      notes = "Exponential effect on CL (0.00409; exp(0.00409) = 1.004, Figure 3 'Race AA:W/Other (N=56:984)' 100%). Table 2 symbol CL_RAAA (theta19).",
      source_name = "RAAA"
    ),
    RACE_ASIAN = list(
      description = "Race indicator: Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other; Figure 3 'Asian:W/Other')",
      notes = "Exponential effect on CL (-0.127; exp(-0.127) = 0.881, Figure 3 'Race Asian:W/Other (N=22:984)' 88.1%). Table 2 symbol CL_RAAS (theta20).",
      source_name = "RAAS"
    ),
    TUMTP_CRC = list(
      description = "Tumor-type indicator: colorectal cancer (metastatic CRC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC 2L+ when TUMTP_GLIO and TUMTP_OTHER are also 0)",
      notes = "Exponential effect on baseline CL (0.0342; exp(0.0342) = 1.03, Figure 3 'CRC:NSCLC2L+ (N=93:654)' 103%) and on the maximal fractional change in CL over time (0.164; exp(0.164) = 1.18, Figure 3 'CRC:NSCLC2L+/Others (N=93:830)' 118%). n = 93 of 1084; the MSI-H/dMMR mCRC subjects come from CA209142.",
      source_name = "CRC"
    ),
    TUMTP_GLIO = list(
      description = "Tumor-type indicator: glioblastoma (GBM)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC 2L+ when TUMTP_CRC and TUMTP_OTHER are also 0)",
      notes = "Exponential effect on baseline CL (-0.598; exp(-0.598) = 0.550, Figure 3 'GBM:NSCLC2L+ (N=161:654)' 55%) and on the maximal fractional change in CL over time (-1.39; exp(-1.39) = 0.249, Figure 3 'GBM:NSCLC2L+/Others (N=161:830)' 24.9%). n = 161 of 1084, glioblastoma subjects from CA209143.",
      source_name = "GBM"
    ),
    TUMTP_OTHER = list(
      description = "Tumor-type indicator: solid tumors other than NSCLC 2L+, CRC and GBM",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC 2L+ when TUMTP_CRC and TUMTP_GLIO are also 0)",
      notes = "Exponential effect on baseline CL only (0.0669; exp(0.0669) = 1.07, Figure 3 'Other:NSCLC2L+ (N=176:654)' 107%). On the time-varying CL Emax the 'Others' pool shares the NSCLC 2L+ reference (Figure 3 'NSCLC2L+/Others'). The pool is the non-NSCLC, non-CRC, non-GBM subjects of the Phase 1 studies MDX-1106-01 and MDX-1106-03; the review does not itemise its histologies. n = 176 of 1084.",
      source_name = "OTH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1084L,
    n_studies = 7L,
    age_range = "Adults; age distribution of the pooled PopPK data set not printed in the review",
    weight_range = "50.7-110 kg (5th-95th percentile, pooled PopPK data set; Figure 3)",
    sex_female_pct = 35.8,
    race_ethnicity = "African American 56, Asian 22, white or other 984 (Figure 3; 1062 of 1084 with race recorded in the forest-plot counts)",
    renal_function = "Baseline eGFR 47.9-115 mL/min/1.73 m^2 (5th-95th percentile; Figure 3)",
    performance_status = "ECOG PS > 0: 751; PS = 0: 333 (Figure 3)",
    disease_state = "Advanced solid tumors on nivolumab monotherapy: NSCLC 2L+ 654, metastatic colorectal cancer 93, glioblastoma 161, other solid tumors 176 (Figure 3).",
    dose_range = "Nivolumab IV monotherapy (60-minute infusion), 3 mg/kg Q2W in CA209142 and CA209143; dose-ranging in the Phase 1 studies. Simulated regimens: 3 mg/kg Q2W and 240 mg flat Q2W.",
    regions = "Global multicenter trials MDX-1106-01, MDX-1106-03, CA209017, CA209057, CA209063, CA209142 and CA209143",
    notes = "PopPK model fitted by the sponsor (Bristol-Myers Squibb Company) by re-estimating the previously developed nivolumab PopPK model (Bajaj 2017) on the seven-study pooled data set and adding tumor-type effects; reviewed by the FDA Divisions of Pharmacometrics and Clinical Pharmacology V in BLA 125554/S-034. N = 1084 is the sum of the Figure 3 sex counts (388 + 696), PS counts (751 + 333) and tumor-type counts (654 + 93 + 161 + 176)."
  )

  ini({
    # Structural PK parameters at the reference covariates (Figure 3): male,
    # WT = 80 kg, eGFR = 90 mL/min/1.73 m^2, ECOG PS = 0, white or other race,
    # tumor type NSCLC 2L+. Table 2 prints CL and Q in L/h.
    lcl <- log(0.0113)
    label("Baseline clearance CL at reference covariates (L/h)") # Table 2 (PDF p. 197): CL [L/h] theta1 = 0.0113 (RSE 4.71%)
    lvc <- log(4.19)
    label("Central volume of distribution VC at reference covariates (L)") # Table 2: VC [L] theta2 = 4.19 (RSE 1.55%)
    lq <- log(0.0311)
    label("Intercompartmental clearance Q (L/h)") # Table 2: Q [L/h] theta3 = 0.0311 (RSE 12.2%)
    lvp <- log(2.90)
    label("Peripheral volume of distribution VP (L)") # Table 2: VP [L] theta4 = 2.90 (RSE 5.52%)

    # Covariate effects on baseline CL: power form for continuous covariates,
    # exponential form for categorical covariates (Figure 3 percentages
    # reproduce exp(theta) and (P95 / reference)^theta).
    cov_wt_cl <- 0.561
    label("Power exponent of baseline body weight on CL (unitless)") # Table 2: CL_BBWT theta7 = 0.561 (RSE 11.6%)
    cov_crcl_cl <- 0.157
    label("Power exponent of baseline eGFR on CL (unitless)") # Table 2: CL_BGFR theta9 = 0.157 (RSE 32.4%)
    cov_sexf_cl <- -0.154
    label("Exponential coefficient of female sex on CL (unitless)") # Table 2: CL_SEX theta12 = -0.154 (RSE 21.2%)
    cov_ecog_ge1_cl <- 0.117
    label("Exponential coefficient of ECOG PS > 0 on CL (unitless)") # Table 2: CL_PS theta13 = 0.117 (RSE 24.8%)
    cov_race_black_cl <- 0.00409
    label("Exponential coefficient of African American race on CL (unitless)") # Table 2: CL_RAAA theta19 = 0.00409 (RSE 1.19E+03%)
    cov_race_asian_cl <- -0.127
    label("Exponential coefficient of Asian race on CL (unitless)") # Table 2: CL_RAAS theta20 = -0.127 (RSE 62.0%)
    cov_tumtp_crc_cl <- 0.0342
    label("Exponential coefficient of CRC tumor type on CL, versus NSCLC 2L+ (unitless)") # Table 2: CL_CRC theta22 = 0.0342 (RSE 180%)
    cov_tumtp_glio_cl <- -0.598
    label("Exponential coefficient of GBM tumor type on CL, versus NSCLC 2L+ (unitless)") # Table 2: CL_GBM theta23 = -0.598 (RSE 8.38%)
    cov_tumtp_other_cl <- 0.0669
    label("Exponential coefficient of other tumor types on CL, versus NSCLC 2L+ (unitless)") # Table 2: CL_OTH theta24 = 0.0669 (RSE 68.0%)

    # Covariate effects on VC.
    cov_wt_vc <- 0.758
    label("Power exponent of baseline body weight on VC (unitless)") # Table 2: VC_BBWT theta14 = 0.758 (RSE 7.18%)
    cov_sexf_vc <- -0.129
    label("Exponential coefficient of female sex on VC (unitless)") # Table 2: VC_SEX theta15 = -0.129 (RSE 23.0%)

    # Time-varying CL: sigmoid Emax in time since first dose on log CL. The
    # review states the maximal decrease is 1 - exp(CL_EMAX) (~30%) and
    # CL_T50 = 1500 h (~2 months) (PDF p. 197 text under Table 2).
    cl_time_max <- -0.354
    label("Maximal change in log-clearance over time, NSCLC 2L+ and other tumors (unitless)") # Table 2: CL_EMAX theta16 = -0.354 (RSE 19.5%)
    lcl_t50 <- log(1500)
    label("Time to half-maximal change in CL (h)") # Table 2: CL_T50 theta17 = 1.50E+03 h (RSE 16.4%)
    cl_time_hill <- 1.96
    label("Hill coefficient of the time-varying CL (unitless)") # Table 2: CL_HILL theta18 = 1.96 (RSE 31.3%)
    cov_tumtp_crc_cl_time_max <- 0.164
    label("Exponential coefficient of CRC tumor type on CL_EMAX (unitless)") # Table 2: EMAX_CRC theta27 = 0.164 (RSE 151%)
    cov_tumtp_glio_cl_time_max <- -1.39
    label("Exponential coefficient of GBM tumor type on CL_EMAX (unitless)") # Table 2: EMAX_GBM theta28 = -1.39 (RSE 62.2%)

    # Inter-individual variability: Table 2 prints variance (SD) on the
    # diagonal and covariance (correlation) off the diagonal (footnote c).
    etalcl + etalvc ~ c(
      0.113,
      0.0543, 0.103
    ) # Table 2: omega2 CL = 0.113 (SD 0.336); omega CL:VC = 0.0543 (corr 0.503); omega2 VC = 0.103 (SD 0.321)
    etalvp ~ 0.261 # Table 2: omega2 VP = 0.261 (SD 0.511)
    etacl_time_max ~ 0.0988 # Table 2: omega2 CLEMAX = 0.0988 (SD 0.314); additive on CL_EMAX

    # Residual error: Table 2 lists PERR as fixed-effect theta6 (unitless),
    # i.e. the proportional residual SD.
    propSd <- 0.233
    label("Proportional residual error SD (fraction)") # Table 2: PERR [-] theta6 = 0.233 (RSE 4.59%)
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
      exp(cov_tumtp_crc_cl * TUMTP_CRC) *
      exp(cov_tumtp_glio_cl * TUMTP_GLIO) *
      exp(cov_tumtp_other_cl * TUMTP_OTHER)

    vc <- exp(lvc + etalvc) *
      (WT / 80)^cov_wt_vc *
      exp(cov_sexf_vc * SEXF)

    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Time-varying clearance; t is time since the first dose (h), so the
    # first dose must be at t = 0. The individual Emax (typical value plus
    # its additive random effect) is scaled by the tumor-type factor, so a
    # GBM subject's Emax and its between-subject spread both shrink by
    # exp(-1.39).
    cl_t50 <- exp(lcl_t50)
    cl_time_max_i <- (cl_time_max + etacl_time_max) *
      exp(cov_tumtp_crc_cl_time_max * TUMTP_CRC + cov_tumtp_glio_cl_time_max * TUMTP_GLIO)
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
