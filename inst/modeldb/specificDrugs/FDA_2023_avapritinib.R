FDA_2023_avapritinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral avapritinib with",
    "formulation-dependent transit absorption (4 transit + input for tablets,",
    "5 transit + input for capsules) and time-dependent clearance in advanced",
    "systemic mastocytosis."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Integrated Review, NDA 212608/S-013 (AYVAKIT, avapritinib;",
    "Blueprint Medicines Corporation), Approval Date May 22, 2023,",
    "Section 40.5 (Pharmacometrics Assessment, pp. 112-127, Table 55, Figure 20).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/212608Orig1s013.pdf"
  )
  vignette <- "FDA_2023_avapritinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    LBM = list(
      description        = "Lean body mass (lean body weight)",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed baseline lean body weight; body-composition formula not",
        "stated in the FDA review (Table 54 overall dataset median 54 kg,",
        "mean 53.3 kg, range 28-85.5 kg; Figure 23 ISM reference median 47.6 kg).",
        "Enters Vc/F as (LBM / 54)^e_lbm_vc."
      ),
      source_name        = "LBW"
    ),
    TUMTP_SM_ADVANCED = list(
      description        = "Advanced systemic mastocytosis (AdvSM) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = advanced systemic mastocytosis (ASM, SM-AHN, or MCL; Studies",
        "BLU-285-2101 and BLU-285-2202, n = 144), 0 = ISM, GIST, or healthy",
        "volunteer. Modifies CL/F (x1.3), activates hyperbolic time-dependent",
        "CL/F decrease (cl_time_max = -0.394, T50 = 190 h), KTR (x1.19), and",
        "relative bioavailability F (x0.667)."
      ),
      source_name        = "AdvSM"
    ),
    TUMTP_GIST = list(
      description        = "Gastrointestinal stromal tumor (GIST) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = GIST or other relapsed/refractory solid tumor (Study BLU-285-1101,",
        "n = 221), 0 = ISM, AdvSM, or healthy volunteer. Modifies relative",
        "bioavailability F (x0.856)."
      ),
      source_name        = "GIST"
    ),
    CONMED_PPI = list(
      description        = "Concomitant proton-pump inhibitor (PPI) use indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = concomitant PPI used (>5 consecutive days; Table 53 footnote:",
        "'Not Used' defined as 0 to 5 days of consecutive use; n = 192 [29.3%]),",
        "0 = not used (n = 464 [70.7%]). Modifies KTR (x0.869) and relative",
        "bioavailability F (x0.833)."
      ),
      source_name        = "PPI"
    ),
    FORM_CAPSULE = list(
      description        = "Capsule formulation indicator (vs tablet reference)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = oral capsule (n = 169 [25.8%]; 5 transit + 1 input stage in series,",
        "KTR_C = 3.78 1/h), 0 = oral tablet (n = 487 [74.2%]; 4 transit + 1",
        "input stage in series, KTR_T = 3.41 1/h; Figure 20 and Table 55)."
      ),
      source_name        = "Form"
    ),
    OCC = list(
      description        = "Dosing occasion index for between-occasion variability (BOV)",
      units              = "(categorical)",
      type               = "categorical",
      reference_category = "0",
      notes              = paste(
        "Occasion index for BOV on bioavailability F (25.3% CV) and transit rate",
        "constant KTR (32.9% CV). Coded as 1 = Cycle 1 Day 1 (or Period 1),",
        "2 = Cycle 1 Day 15 (or Period 2), 3 = other occasion; set OCC = 0 to",
        "disable BOV. The FDA review does not state the exact number of occasions",
        "in the sponsor NONMEM run; 3-occasion equal-variance coding matches the",
        "sibling 2021 NDA review convention."
      ),
      source_name        = "OCC"
    ),
    STUDY_BLU285_0101_0102 = list(
      description        = "Healthy-volunteer studies BLU-285-0101 and BLU-285-0102 indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = Study BLU-285-0101 or BLU-285-0102 (fasted observations only;",
        "n = 60 healthy adult males), 0 = other study. Selects proportional",
        "residual error SD = 0.172 (17.2% CV; Table 55)."
      ),
      source_name        = "Study BLU-285-0101/BLU-285-0102"
    ),
    STUDY_BLU285_0105 = list(
      description        = "Healthy-volunteer bioequivalence study BLU-285-0105 indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = Study BLU-285-0105 (n = 62 healthy adults), 0 = other study.",
        "Selects proportional residual error SD = 0.183 (18.3% CV; Table 55)."
      ),
      source_name        = "Study BLU-285-0105"
    ),
    STUDY_BLU285_2101_2202 = list(
      description        = "AdvSM studies BLU-285-2101 (EXPLORER) and BLU-285-2202 (PATHFINDER) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = Study BLU-285-2101 (n = 86) or BLU-285-2202 (n = 58), 0 = other",
        "study. Selects proportional residual error SD = 0.233 (23.3% CV;",
        "Table 55)."
      ),
      source_name        = "Study BLU-285-2101/BLU-285-2202"
    ),
    STUDY_BLU285_1101 = list(
      description        = "GIST/solid-tumor study BLU-285-1101 (NAVIGATOR) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0",
      notes              = paste(
        "1 = Study BLU-285-1101 (n = 221), 0 = other study. Selects proportional",
        "residual error SD = 0.266 (26.6% CV; Table 55). When all four STUDY_*",
        "indicators are 0, reference Study BLU-285-2203 (ISM, PIONEER) applies",
        "with proportional residual error SD = 0.27 (27% CV)."
      ),
      source_name        = "Study BLU-285-1101"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units       = "years",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 54, range 18-90 years; Table 54); no statistically significant impact (p. 119-120)."
    ),
    WT = list(
      description = "Total body weight",
      units       = "kg",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 76.8, range 39.5-156 kg; Table 54); no statistically significant impact (p. 119-120)."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units       = "mL/min",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 104, range 27.6-329 mL/min; Table 54); no statistically significant impact (p. 119-120)."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate",
      units       = "mL/min/1.73m^2",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 88.2, range 33.2-273 mL/min/1.73m^2; Table 54); no statistically significant impact (p. 119-120)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units       = "IU/L",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 20, range 3-215 IU/L; Table 54); no statistically significant impact (p. 119-120)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units       = "IU/L",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 21, range 5-182 IU/L; Table 54); no statistically significant impact (p. 119-120)."
    ),
    BILI = list(
      description = "Total bilirubin",
      units       = "umol/L",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 8.55, range 1.71-52 umol/L; Table 54); no statistically significant impact (p. 119-120)."
    ),
    ALB = list(
      description = "Serum albumin",
      units       = "g/L",
      type        = "continuous",
      notes       = "Screened in PopPK update (median 42, range 12.7-55 g/L; Table 54); no statistically significant impact (p. 119-120)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened in PopPK update (43.4% female; Table 53); no statistically significant impact (p. 119-120)."
    ),
    CONMED_H2RA = list(
      description = "Concomitant H2-receptor antagonist use indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened in PopPK update (33.8% used; Table 53); no statistically significant impact (p. 119-120)."
    )
  )

  compartmentData <- list(
    depot       = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    transit1    = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    transit2    = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    transit3    = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    transit4    = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    transit5    = list(analyte = "avapritinib", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "avapritinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "avapritinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 656L,
    n_studies      = 7L,
    age_range      = "18-90 years",
    age_median     = "54 years",
    weight_range   = "39.5-156 kg",
    weight_median  = "76.8 kg",
    lbm_range      = "28-85.5 kg",
    lbm_median     = "54 kg",
    sex_female_pct = 43.4,
    race_ethnicity = c(White = 78.5, Black = 4.1, Asian = 4.0, Other = 9.0, Unknown = 4.4),
    disease_state  = paste(
      "healthy volunteers (18.6%, n = 122), gastrointestinal stromal tumor",
      "(GIST, 33.7%, n = 221), advanced systemic mastocytosis (AdvSM, 22.0%,",
      "n = 144), and indolent systemic mastocytosis (ISM, 25.8%, n = 169)"
    ),
    dose_range     = paste(
      "25-600 mg oral QD (patients) and 200-400 mg oral single dose (healthy",
      "volunteers); tablet (74.2%, n = 487) and capsule (25.8%, n = 169)"
    ),
    co_medication  = paste(
      "concomitant PPI use 29.3% (n = 192), H2RA use 33.8% (n = 222),",
      "CYP3A4 inhibitor use 6.1% (n = 40), CYP3A4 inducer use 13.6% (n = 89)"
    ),
    notes          = paste(
      "Sponsor (Blueprint Medicines) updated PopPK analysis (NONMEM v7.4.4,",
      "FOCEI; 9,705 evaluable plasma concentrations from 656 subjects across",
      "7 studies: BLU-285-0101, -0102 [fasted only], -0105, -1101, -2101,",
      "-2202, and -2203) reproduced in FDA NDA 212608/S-013 Integrated Review",
      "Section 40.5, Tables 52-55 (pp. 112-119)."
    )
  )

  ini({
    # Structural PK parameters (Table 55, p. 119 / PDF p. 161; Applicant PopPK report Table 15)
    lcl <- log(16.9); label("Apparent oral clearance (L/h)")  # Table 55 'Apparent Clearance (CL/F, L/h)' = 16.9 (RSE 2.2%, 95% CI 16.1-17.6)
    cl_time_max <- -0.394; label("Maximum time-dependent fractional change in CL/F for AdvSM patients (fraction)")  # Table 55 'Maximum Time-dependent Decrease of CL/F for AdvSM Patients (Fold)' = 0.394 (RSE 9.7%, 95% CI 0.319-0.469); negative sign for hyperbolic decrease 1 + cl_time_max * t / (cl_t50 + t)
    lcl_t50 <- log(190); label("Time at half-maximum decrease of CL/F for AdvSM patients (h)")  # Table 55 'Time at Half Maximum Decrease of CL/F for AdvSM Patients (h)' = 190 (RSE 26.9%, 95% CI 90-291)
    lvc <- log(971); label("Apparent central volume of distribution at 54 kg LBM (L)")  # Table 55 'Apparent Central Volume of Distribution (Vc/F, L)' = 971 (RSE 2.7%, 95% CI 920-1020)
    lvp <- log(228); label("Apparent peripheral volume of distribution (L)")  # Table 55 'Apparent Peripheral Volume of Distribution (Vp/F, L)' = 228 (RSE 8.9%, 95% CI 188-268)
    lq  <- log(15.8); label("Apparent intercompartmental clearance (L/h)")  # Table 55 'Apparent Inter-compartmental Clearance (Q/F, L/h)' = 15.8 (RSE 17.4%, 95% CI 10.4-21.2)
    lktr <- log(3.41); label("Transit absorption rate constant for tablets (1/h)")  # Table 55 'Rate of Transit Absorption for Tablets (KTR_T, 1/h)' = 3.41 (RSE 1.3%, 95% CI 3.33-3.5)
    lfdepot <- fixed(log(1)); label("Reference relative bioavailability for ISM and healthy volunteers (fraction)")  # Structural anchor F1 = 1 for ISM and healthy volunteers; Table 55

    # Covariate effects (Table 55, p. 119 / PDF p. 161)
    e_tumtp_sm_advanced_cl <- 1.3; label("Multiplicative effect of AdvSM on CL/F (unitless)")  # Table 55 'Covariate Effect of AdvSM on CL/F (Fold)' = 1.3 (RSE 5.5%, 95% CI 1.16-1.44)
    e_lbm_vc <- 0.354; label("Power exponent of lean body mass on Vc/F (unitless)")  # Table 55 'Covariate Effect of LBW on Vc/F' = 0.354 (RSE 39.9%, 95% CI 0.077-0.631); centered at Table 54 dataset median 54 kg
    e_form_capsule_ktr <- 3.78 / 3.41; label("Capsule-to-tablet ratio of transit absorption rate constant (unitless)")  # Table 55 'Rate of Transit Absorption for Capsules (KTR_C, 1/h)' = 3.78 (RSE 2.0%, 95% CI 3.63-3.93) divided by KTR_T = 3.41
    e_tumtp_sm_advanced_ktr <- 1.19; label("Multiplicative effect of AdvSM on transit absorption rate constant (unitless)")  # Table 55 'Covariate Effect of AdvSM on KTR (Fold)' = 1.19 (RSE 3.2%, 95% CI 1.11-1.26)
    e_conmed_ppi_ktr <- 0.869; label("Multiplicative effect of concomitant PPI use on transit absorption rate constant (unitless)")  # Table 55 'Covariate Effect of PPI Use on KTR (Fold)' = 0.869 (RSE 3.4%, 95% CI 0.81-0.928)
    e_tumtp_sm_advanced_fdepot <- 0.667; label("Relative bioavailability for AdvSM patients (fraction)")  # Table 55 'Relative Bioavailability for AdvSM Patients (Fold)' = 0.667 (RSE 4.1%, 95% CI 0.614-0.721)
    e_tumtp_gist_fdepot <- 0.856; label("Relative bioavailability for GIST patients (fraction)")  # Table 55 'Relative Bioavailability for GIST Patients (Fold)' = 0.856 (RSE 3.1%, 95% CI 0.804-0.908)
    e_conmed_ppi_fdepot <- 0.833; label("Multiplicative effect of concomitant PPI use on relative bioavailability (fraction)")  # Table 55 'Covariate Effect of PPI Comedication on F (Fold)' = 0.833 (RSE 3.4%, 95% CI 0.777-0.889)

    # Inter-individual variability (BSV; Table 55, p. 119 / PDF p. 161)
    # Converted via omega^2 = log(CV^2 + 1) and cov = r * sqrt(var_cl * var_vc).
    etalcl + etalvc ~ c(
      0.1799320,
      0.1272663, 0.2239440
    )  # Table 55 'Between Subject Variability for CL/F (%)' = 44.4 (RSE 4.0%), 'Vc/F (%)' = 50.1 (RSE 4.6%), 'Correlation between CL/F-Vc/F (-)' = 0.634 (RSE 5.8%)
    etalktr ~ 0.0587556  # Table 55 'Between Subject Variability for Rate of Transit Absorption (%)' = 24.6 (RSE 14.4%, 95% CI 16.1-31); log(0.246^2 + 1)

    # Between-occasion variability (BOV; Table 55, p. 119 / PDF p. 161)
    # Equal variance across 3 occasions (OCC = 1 C1D1, 2 C1D15, 3 other; OCC = 0 disables BOV).
    etaiov_fdepot_1 ~ 0.0620438  # Table 55 'Between-occasion Variability for Bioavailability (%)' = 25.3 (RSE 4.6%, 95% CI 22.8-27.5); log(0.253^2 + 1)
    etaiov_fdepot_2 ~ fixed(0.0620438)  # Table 55 BOV on F = 25.3% CV; shared variance across occasions
    etaiov_fdepot_3 ~ fixed(0.0620438)  # Table 55 BOV on F = 25.3% CV; shared variance across occasions
    etaiov_ktr_1 ~ 0.1027741  # Table 55 'Between-occasion Variability for Rate of Transit Absorption (%)' = 32.9 (RSE 7.7%, 95% CI 27.3-37.8); log(0.329^2 + 1)
    etaiov_ktr_2 ~ fixed(0.1027741)  # Table 55 BOV on KTR = 32.9% CV; shared variance across occasions
    etaiov_ktr_3 ~ fixed(0.1027741)  # Table 55 BOV on KTR = 32.9% CV; shared variance across occasions

    # Study-specific proportional residual unexplained variability (Table 55, p. 119 / PDF p. 161)
    propSd <- 0.27; label("Proportional residual error for Study BLU-285-2203 (fraction)")  # Table 55 'Residual Unexplained Variability for Study BLU-285-2203 (Proportional) (%)' = 27 (RSE 12.6%, 95% CI 19.1-33.3)
    propSd_Cc_blu285_0101_0102 <- 0.172; label("Proportional residual error for Study BLU-285-0101/BLU-285-0102 (fraction)")  # Table 55 = 17.2% (RSE 6.5%, 95% CI 14.9-19.3)
    propSd_Cc_blu285_0105 <- 0.183; label("Proportional residual error for Study BLU-285-0105 (fraction)")  # Table 55 = 18.3% (RSE 4.6%, 95% CI 16.6-19.9)
    propSd_Cc_blu285_2101_2202 <- 0.233; label("Proportional residual error for Study BLU-285-2101/BLU-285-2202 (fraction)")  # Table 55 = 23.3% (RSE 23%, 95% CI 21.2-25.3)
    propSd_Cc_blu285_1101 <- 0.266; label("Proportional residual error for Study BLU-285-1101 (fraction)")  # Table 55 = 26.6% (RSE 4.0%, 95% CI 24.4-28.7)
  })

  model({
    # 1. Derived occasion indicators and time-varying CL term
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3
    iov_ktr    <- oc1 * etaiov_ktr_1    + oc2 * etaiov_ktr_2    + oc3 * etaiov_ktr_3

    cl_t50 <- exp(lcl_t50)
    td_cl  <- 1 + TUMTP_SM_ADVANCED * cl_time_max * t / (cl_t50 + t)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) *
      (e_tumtp_sm_advanced_cl^TUMTP_SM_ADVANCED) *
      td_cl
    vc <- exp(lvc + etalvc) * (LBM / 54)^e_lbm_vc
    vp <- exp(lvp)
    q  <- exp(lq)
    ktr <- exp(lktr + etalktr + iov_ktr) *
      (e_form_capsule_ktr^FORM_CAPSULE) *
      (e_tumtp_sm_advanced_ktr^TUMTP_SM_ADVANCED) *
      (e_conmed_ppi_ktr^CONMED_PPI)
    fdepot <- exp(lfdepot + iov_fdepot) *
      (e_tumtp_sm_advanced_fdepot^TUMTP_SM_ADVANCED) *
      (e_tumtp_gist_fdepot^TUMTP_GIST) *
      (e_conmed_ppi_fdepot^CONMED_PPI)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. ODE system (Figure 20: 4 transit + input = 5 stages for tablets,
    #    5 transit + input = 6 stages for capsules; oral dose enters depot)
    d/dt(depot)       <- -ktr * depot
    d/dt(transit1)    <-  ktr * depot    - ktr * transit1
    d/dt(transit2)    <-  ktr * transit1 - ktr * transit2
    d/dt(transit3)    <-  ktr * transit2 - ktr * transit3
    d/dt(transit4)    <-  ktr * transit3 - ktr * transit4
    d/dt(transit5)    <-  FORM_CAPSULE * ktr * transit4 - ktr * transit5
    d/dt(central)     <-  (1 - FORM_CAPSULE) * ktr * transit4 + ktr * transit5 -
      kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Bioavailability on dosing compartment
    f(depot) <- fdepot

    # 6. Observation (mg/L -> ng/mL via x1000) and study-specific proportional error
    Cc <- central / vc * 1000
    is_ref_study <- 1 - STUDY_BLU285_0101_0102 - STUDY_BLU285_0105 -
      STUDY_BLU285_2101_2202 - STUDY_BLU285_1101
    propSd_eff <- propSd * is_ref_study +
      propSd_Cc_blu285_0101_0102 * STUDY_BLU285_0101_0102 +
      propSd_Cc_blu285_0105      * STUDY_BLU285_0105 +
      propSd_Cc_blu285_2101_2202 * STUDY_BLU285_2101_2202 +
      propSd_Cc_blu285_1101      * STUDY_BLU285_1101
    Cc ~ prop(propSd_eff)
  })
}
