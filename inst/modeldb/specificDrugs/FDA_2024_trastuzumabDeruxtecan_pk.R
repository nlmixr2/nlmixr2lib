FDA_2024_trastuzumabDeruxtecan_pk <- function() {
  description <- paste(
    "Two-compartment population PK model with linear elimination for intact",
    "trastuzumab deruxtecan (T-DXd, fam-trastuzumab deruxtecan-nxki, ENHERTU)",
    "in adults with HER2-expressing advanced solid tumours (breast, gastric,",
    "NSCLC, colorectal and other cancers; N = 2829 from 16 studies), fitted by",
    "the sponsor (Daiichi Sankyo) in NONMEM 7.5 FOCE-I and reviewed in the FDA",
    "multi-disciplinary review of BLA 761139 SUPPL-28 (tumour-agnostic HER2",
    "IHC 3+ indication). In this update every T-DXd parameter was held FIXED",
    "at the values of the previous 12-study sponsor analysis (Applicant Table",
    "37); covariates are baseline body weight, albumin and tumour size (power)",
    "and Japan, male sex, gastric, NSCLC and colorectal cancer (fractional) on",
    "CL and V1, and Japan on V2. The released-DXd one-compartment layer of the",
    "same model is not included: the review prints no typical DXd volume and",
    "no drug-antibody-ratio / molar-mass factor for the DXd input."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA/BLA Multi-disciplinary Review and Evaluation, BLA 761139",
    "SUPPL-28, Enhertu (fam-trastuzumab deruxtecan-nxki), HER2-positive",
    "(IHC 3+) unresectable or metastatic solid tumours; approved April 5, 2024",
    "(Reference ID 5360015; Section 19.4.1 Population PK Analysis, Applicant",
    "Table 37 'Final Model', review pp. 189-190).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/761139Orig1s028.pdf"
  )
  vignette <- "FDA_2024_trastuzumabDeruxtecan"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "trastuzumabDeruxtecan", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "trastuzumabDeruxtecan", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value (Table 37 rows CLBWT1, V1BWT1). Power effect normalised to 61 kg, the reference patient of Applicant Figure 5 ('Fold Change Relative to a 61 kg Patient') and the analysis-population median (Applicant Table 35). Table 37 does not print the normalising value.",
      source_name = "BWT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value (Table 37 row CLBALB1). Power effect normalised to 40 g/L, the reference patient of Applicant Figure 6 (axis label 'Fold Change Relative to a 40 mg/mL Patient', a misprint for g/L). Table 37 does not print the normalising value.",
      source_name = "BALB"
    ),
    TUMSZ = list(
      description = "Baseline tumour size (sum of diameters of target lesions)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value (Table 37 row CLBTSBL). Power effect normalised to 56 mm, the reference patient of Applicant Figure 7 ('Fold Change Relative to a 56 mm Patient'); the Table 35 population median is 55.0 mm. Table 37 does not print the normalising value.",
      source_name = "BTSBL"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the model's reference; the source codes a male indicator.",
      notes = "Table 37 rows CLSEX1 (= 0, no effect on CL) and V1SEX1 (0.112, the male effect on V1, as labelled 'Male effect on V1' in the previous analysis of the same sponsor model). Applied as (1 + theta * (1 - SEXF)).",
      source_name = "SEX"
    ),
    REGION_JAPAN = list(
      description = "Japanese patient enrolled in Japan (race-country group 'Asian from Japan')",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other race-country groups)",
      notes = "Table 37 rows CLJPGRP1 (-0.0965) and V2JPGRP1 (-0.187), fractional effects (1 + theta * REGION_JAPAN). The sponsor's race-country covariate 'JPGRP' separates Asian patients from Japan from all others (labelled 'If Asian from Japan' in the previous analysis of the same model).",
      source_name = "JPGRP"
    ),
    TUMTP_GASTRIC = list(
      description = "Gastric or gastro-oesophageal junction cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (breast cancer is the reference tumour type)",
      notes = "Table 37 rows 'CLPOP1 GC' (0.1223) and 'VPOP1 GC' (0.0783), fractional effects. Mutually exclusive with TUMTP_NSCLC and TUMTP_CRC.",
      source_name = "POP (cancer type) = GC"
    ),
    TUMTP_NSCLC = list(
      description = "Non-small-cell lung cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (breast cancer is the reference tumour type)",
      notes = "Table 37 rows 'CLPOP2 NSCLC' (0, fixed: the review states the NSCLC effect on T-DXd CL was not retained) and 'VPOP2 NSCLC' (-0.0646 on V1), fractional effects.",
      source_name = "POP (cancer type) = NSCLC"
    ),
    TUMTP_CRC = list(
      description = "Colorectal cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (breast cancer is the reference tumour type)",
      notes = "Table 37 rows 'CLPOP2 CRC' (0.156) and 'VPOP4 CRC' (0.0256), fractional effects. Table 37 prints no T-DXd effect for 'other' tumour types; such patients take every TUMTP indicator = 0 here (see the vignette).",
      source_name = "POP (cancer type) = CRC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2829L,
    n_studies = 16L,
    n_observations = "34016 intact T-DXd serum concentrations (67884 PK samples in all, 33868 of them DXd)",
    age_range = "median 58.0 years (Applicant Table 35)",
    weight_range = "median 61.0 kg (Applicant Table 35)",
    sex_female_pct = 77.2,
    race_ethnicity = c(Asian = 47.8, White = 43.5, Black = 2.0, Other = 5.8),
    disease_state = "HER2-expressing (IHC 1+ to 3+) or HER2-mutant advanced or metastatic solid tumours: breast, gastric/GEJ, non-small-cell lung, colorectal and other cancers (Studies J101, J102, A103, A104, DB-01 to DB-04, DG-01, DG-02, DL-01, DL-02, DC-01, DC-02, DP-01, DP-02).",
    dose_range = "0.8, 1.6, 3.2, 5.4, 6.4, 7.4 and 8.0 mg/kg IV every 3 weeks",
    regions = "Global; 26.7% Japanese and 21.1% non-Japanese Asian ethnicity.",
    notes = "Hepatic function: 62.5% normal, 33.5% mild, 0.5% moderate, 0.1% severe impairment. Renal function: 46.4% normal, 32.4% mild, 12.2% moderate, 0.2% severe impairment (review Section 19.4.1.2)."
  )

  ini({
    # Applicant Table 37 'Final Model' (review p. 189): every T-DXd parameter
    # is flagged FIXED = TRUE. Table 37 prints no units; the values are on the
    # mL and hour scale of the sponsor's NONMEM code (CL 18.9 mL/h = 0.454
    # L/day, V1 2881 mL = 2.88 L, consistent with the labelled Vc of 2.68 L).
    lcl <- fixed(log(18.9)); label("Clearance of intact T-DXd at the reference covariates (mL/h)") # Table 37 'CL(TH1)' 18.9, FIXED
    lvc <- fixed(log(2881)); label("Central volume of intact T-DXd at the reference covariates (mL)") # Table 37 'V1(TH2)' 2881, FIXED
    lq <- fixed(log(8.04)); label("Intercompartmental clearance of intact T-DXd (mL/h)") # Table 37 'Q(TH3)' 8.04, FIXED
    lvp <- fixed(log(5852)); label("Peripheral volume of intact T-DXd (mL)") # Table 37 'V2(TH4)' 5852, FIXED

    cov_alb_cl <- fixed(-0.478); label("Power exponent of baseline albumin on CL (unitless)") # Table 37 '7 CLBALB1' -0.478, FIXED
    cov_japan_cl <- fixed(-0.0965); label("Fractional effect of Japanese (Asian from Japan) on CL (unitless)") # Table 37 '8 CLJPGRP1' -0.0965, FIXED
    cov_male_cl <- fixed(0); label("Fractional effect of male sex on CL (unitless)") # Table 37 '9 CLSEX1' 0, FIXED
    cov_tumsz_cl <- fixed(0.0667); label("Power exponent of baseline tumour size on CL (unitless)") # Table 37 '10 CLBTSBL' 0.0667, FIXED
    cov_wt_cl <- fixed(0.424); label("Power exponent of baseline body weight on CL (unitless)") # Table 37 '11 CLBWT1' 0.424, FIXED
    cov_male_vc <- fixed(0.112); label("Fractional effect of male sex on V1 (unitless)") # Table 37 '12 V1SEX1' 0.112, FIXED
    cov_wt_vc <- fixed(0.462); label("Power exponent of baseline body weight on V1 (unitless)") # Table 37 '13 V1BWT1' 0.462, FIXED
    cov_japan_vp <- fixed(-0.187); label("Fractional effect of Japanese (Asian from Japan) on V2 (unitless)") # Table 37 '14 V2JPGRP1' -0.187, FIXED
    cov_gastric_cl <- fixed(0.12230); label("Fractional effect of gastric cancer on CL (unitless)") # Table 37 '15 CLPOP1 GC' 0.12230, FIXED
    cov_nsclc_cl <- fixed(0); label("Fractional effect of NSCLC on CL (unitless)") # Table 37 '16 CLPOP2 NSCLC' 0, FIXED
    cov_crc_cl <- fixed(0.156); label("Fractional effect of colorectal cancer on CL (unitless)") # Table 37 '17 CLPOP2 CRC' 0.156, FIXED
    cov_gastric_vc <- fixed(0.0783); label("Fractional effect of gastric cancer on V1 (unitless)") # Table 37 '18 VPOP1 GC' 0.0783, FIXED
    cov_nsclc_vc <- fixed(-0.0646); label("Fractional effect of NSCLC on V1 (unitless)") # Table 37 '19 VPOP2 NSCLC' -0.0646, FIXED
    cov_crc_vc <- fixed(0.0256); label("Fractional effect of colorectal cancer on V1 (unitless)") # Table 37 '20 VPOP4 CRC' 0.0256, FIXED

    # Table 37 (review p. 190) prints the IIV as standard deviations of the
    # log-normal etas (IIV_CL 0.255 matches the 26% CV in the review text)
    # and the CL-V1 correlation; variances and covariance below are
    # SD^2 and rho * SD_CL * SD_V1 = 0.549 * 0.255 * 0.156.
    etalcl + etalvc ~ fixed(c(0.065025, 0.021839, 0.024336)) # Table 37 IIV_CL 0.255, CL_V1_correlation 0.549, IIV_V1 0.156 (SD)
    etalq ~ fixed(0.085264) # Table 37 IIV_Q 0.292 (SD)
    etalvp ~ fixed(0.425104) # Table 37 IIV_V2 0.652 (SD)

    propSd <- fixed(0.172); label("Proportional residual error SD (fraction)") # Table 37 'SIGPROP(TH5)' 0.172, FIXED
    addSd <- fixed(1.02); label("Additive residual error SD (ug/mL)") # Table 37 'SIGADD(TH6)' 1020 ng/mL = 1.02 ug/mL, FIXED
  })

  model({
    # Reference patient of Applicant Figures 5-7: 61 kg, albumin 40 g/L,
    # tumour size 56 mm; female, breast cancer, not Japanese.
    sex_male <- 1 - SEXF

    cl <- exp(lcl + etalcl) *
      (WT / 61)^cov_wt_cl *
      (ALB / 40)^cov_alb_cl *
      (TUMSZ / 56)^cov_tumsz_cl *
      (1 + cov_japan_cl * REGION_JAPAN) *
      (1 + cov_male_cl * sex_male) *
      (1 + cov_gastric_cl * TUMTP_GASTRIC + cov_nsclc_cl * TUMTP_NSCLC + cov_crc_cl * TUMTP_CRC)
    vc <- exp(lvc + etalvc) *
      (WT / 61)^cov_wt_vc *
      (1 + cov_male_vc * sex_male) *
      (1 + cov_gastric_vc * TUMTP_GASTRIC + cov_nsclc_vc * TUMTP_NSCLC + cov_crc_vc * TUMTP_CRC)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (1 + cov_japan_vp * REGION_JAPAN)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / mL -> ug/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
