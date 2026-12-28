FDA_2021_avapritinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral avapritinib (Ayvakit) in",
    "healthy adult volunteers (n = 122), patients with GIST (n = 221), and",
    "patients with systemic mastocytosis (n = 144) across 6 clinical studies",
    "(n = 487, 8314 plasma observations; FDA NDA 212608 /S-006 and /S-007",
    "Clinical Pharmacology Review, 2021). Absorption uses a transit chain of",
    "4 additional transit compartments for tablets (typical KTR 3.31 1/h) and",
    "5 additional transit compartments for capsules (typical KTR 3.79 1/h).",
    "Patients with systemic mastocytosis have 1.34-fold higher baseline CL/F",
    "with a time-dependent Emax decline up to 38.1% (IT50 = 211 h), 1.23-fold",
    "higher KTR, and relative bioavailability 0.656; GIST patients have",
    "relative bioavailability 0.818. Lean body mass scales Vc/F (power 0.37,",
    "fixed, reference 55.6 kg); concomitant PPI reduces F (0.769, fixed) and",
    "KTR (0.85); Black race (1.25), Asian race (0.835), and female sex (0.924)",
    "shift CL/F. Includes correlated IIV on CL/F and Vc/F, IIV on KTR,",
    "3-occasion BOV on F and KTR, and 4 study-stratified proportional residual",
    "error terms. Fitted by the sponsor (Blueprint Medicines) and verified",
    "independently by the FDA reviewer (run881.mod).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research (CDER).",
    "Office of Clinical Pharmacology Review (Pharmacometric Review): Avapritinib (Ayvakit),",
    "NDA 212608 /S-006 and /S-007 (Blueprint Medicines Corporation), Decision Date 16 June 2021",
    "(signed 28 May 2021 and 4 June 2021). Section 4.1 Population PK Analysis,",
    "Table 5 (Applicant Final Model) and Table 6 (FDA Reviewer Independent Verification, run881.mod).",
    "URLs: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/212608Orig1s006.pdf and",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/212608Orig1s007.pdf",
    sep = " "
  )
  vignette <- "FDA_2021_avapritinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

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

  covariateData <- list(
    LBM = list(
      description        = "Lean body weight at baseline",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power-scaled on Vc/F as (LBM / 55.6)^0.37 with exponent fixed to 0.37 from the base model (Tables 5 and 6). Reference value 55.6 kg is the overall dataset median lean body weight (Table 3; Figures 9-13 reference patient).",
      source_name        = "LBW"
    ),
    FORM_CAPSULE = list(
      description        = "Dosage formulation indicator (1 = capsule, 0 = tablet)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Tablet (0) routes through 4 additional transit compartments (depot -> transit1..transit4 -> central) with typical KTR 3.31 1/h; capsule (1) routes through 5 additional transit compartments (depot -> transit1..transit5 -> central) with typical KTR 3.79 1/h (Section 4.1.2, Tables 5 and 6).",
      source_name        = "FORM"
    ),
    TUMTP_SM = list(
      description        = "Systemic mastocytosis disease status indicator (1 = SM, 0 = healthy volunteer or GIST)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Mutually exclusive with TUMTP_GIST; both = 0 selects healthy volunteers. Shifts baseline CL/F by 1.34-fold, activates the time-dependent Emax decrease on CL/F (IMAX = 0.381, IT50 = 211 h), shifts KTR by 1.23-fold, and sets relative bioavailability F to 0.656.",
      source_name        = "DSSTAT (SM)"
    ),
    TUMTP_GIST = list(
      description        = "Gastrointestinal stromal tumor disease status indicator (1 = GIST, 0 = healthy volunteer or SM)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Mutually exclusive with TUMTP_SM; both = 0 selects healthy volunteers. Sets relative bioavailability F to 0.818.",
      source_name        = "DSSTAT (GIST)"
    ),
    CONMED_PPI = list(
      description        = "Concomitant proton pump inhibitor use for >= 5 consecutive days prior to PK sampling (1 = yes, 0 = no)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Multiplies relative bioavailability F by 0.769 (fixed from base model) and transit absorption rate constant KTR by 0.85 (Section 4.1.2, Tables 5 and 6).",
      source_name        = "PPI"
    ),
    RACE_BLACK = list(
      description        = "Black or African American race indicator (1 = Black/African American, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Multiplies CL/F by 1.25 (Tables 5 and 6). Paired with RACE_ASIAN so both = 0 selects White / Other reference.",
      source_name        = "RACE (Black)"
    ),
    RACE_ASIAN = list(
      description        = "Asian race indicator (1 = Asian, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Multiplies CL/F by 0.835 (Tables 5 and 6; 95% CI 0.492-1.178 includes 1.0, n = 25/487). Paired with RACE_BLACK so both = 0 selects White / Other reference.",
      source_name        = "RACE (Asian)"
    ),
    SEXF = list(
      description        = "Biological sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Multiplies CL/F by 0.924 (Tables 5 and 6; 95% CI 0.8215-1.027 includes 1.0).",
      source_name        = "SEX"
    ),
    OCC = list(
      description        = "PK sampling occasion indicator (1 = Cycle 1 Day 1 post-dose, 2 = Cycle 1 Day 15 post-dose, 3 = any other time point)",
      units              = "(count)",
      type               = "categorical",
      reference_category = NULL,
      notes              = "Selects one of three equal-variance between-occasion variability (BOV) terms on relative bioavailability F (omega^2 = 0.0629, CV 25.08%) and KTR (omega^2 = 0.0942, CV 30.69%) per Section 4.1.2 and Table 6.",
      source_name        = "OCC"
    ),
    STUDY_BLU285_0105 = list(
      description        = "Study BLU-285-0105 healthy-volunteer bioequivalence study indicator (1 = BLU-285-0105, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Selects Study BLU-285-0105 proportional residual error SD 0.1841 (Table 6 Sigma(2) = 0.0339). When all three STUDY_* indicators are 0, Studies BLU-285-0101/BLU-285-0102 residual error SD 0.1709 applies.",
      source_name        = "STUDY (BLU-285-0105)"
    ),
    STUDY_BLU285_2101_2202 = list(
      description        = "Studies BLU-285-2101 / BLU-285-2202 systemic mastocytosis studies indicator (1 = BLU-285-2101 or BLU-285-2202, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Selects Studies BLU-285-2101/BLU-285-2202 proportional residual error SD 0.2309 (Table 6 Sigma(3) = 0.0533).",
      source_name        = "STUDY (BLU-285-2101/BLU-285-2202)"
    ),
    STUDY_BLU285_1101 = list(
      description        = "Study BLU-285-1101 GIST study indicator (1 = BLU-285-1101, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Selects Study BLU-285-1101 proportional residual error SD 0.2617 (Table 6 Sigma(4) = 0.0685).",
      source_name        = "STUDY (BLU-285-1101)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(description = "Age at baseline", units = "years", type = "continuous", notes = "Evaluated on CL/F and Vc/F in Table 4; not retained in final model.", source_name = "AGE"),
    WT = list(description = "Total body weight at baseline", units = "kg", type = "continuous", notes = "Evaluated on CL/F and Vc/F in Table 4; LBM retained on Vc/F instead.", source_name = "WT"),
    CRCL = list(description = "Creatinine clearance at baseline", units = "mL/min", type = "continuous", notes = "Evaluated on CL/F in Table 4; not retained in final model.", source_name = "CRCL"),
    EGFR = list(description = "Estimated glomerular filtration rate at baseline", units = "mL/min/1.73m^2", type = "continuous", notes = "Evaluated on CL/F in Table 4; not retained in final model.", source_name = "EGFR"),
    ALT = list(description = "Alanine aminotransferase at baseline", units = "U/L", type = "continuous", notes = "Evaluated on CL/F in Table 4; not retained in final model.", source_name = "ALT"),
    AST = list(description = "Aspartate aminotransferase at baseline", units = "U/L", type = "continuous", notes = "Evaluated on CL/F in Table 4; not retained in final model.", source_name = "AST"),
    TBIL = list(description = "Total bilirubin at baseline", units = "umol/L", type = "continuous", notes = "Evaluated on CL/F in Table 4 (source code BILI); not retained in final model.", source_name = "BILI"),
    ALB = list(description = "Serum albumin at baseline", units = "g/L", type = "continuous", notes = "Evaluated on CL/F in Table 4; not retained in final model.", source_name = "ALB"),
    CONMED_CYP3A_INH = list(description = "Concomitant CYP3A4 inhibitor use", units = "(binary)", type = "binary", notes = "Evaluated on CL/F and F in Table 4 (source code CYPINB); not retained in final model.", source_name = "CYPINB"),
    CONMED_CYP3A_IND = list(description = "Concomitant CYP3A4 inducer use", units = "(binary)", type = "binary", notes = "Evaluated on CL/F and F in Table 4 (source code CYPIND); not retained in final model.", source_name = "CYPIND"),
    CONMED_H2RA = list(description = "Concomitant H2 receptor antagonist use", units = "(binary)", type = "binary", notes = "Evaluated on CL/F, KTR, and F in Table 4 (source code H2RA); not retained in final model.", source_name = "H2RA")
  )

  population <- list(
    species        = "human",
    n_subjects     = 487L,
    n_studies      = 6L,
    n_observations = 8314L,
    age_range      = "18-90 years",
    age_median     = "57 years (mean 55.9, SD 14.7)",
    weight_range   = "39.5-156.3 kg",
    weight_median  = "75.9 kg (mean 77.1, SD 18.0)",
    lbm_range      = "28-85.5 kg (median 55.6, mean 54.1, SD 11.9)",
    sex_female_pct = 33.7,
    race_ethnicity = c(White = 78.2, Black = 5.3, Asian = 5.1, Other = 11.3),
    disease_state  = "Healthy volunteers (n = 122), gastrointestinal stromal tumor (GIST, n = 221), and systemic mastocytosis (SM, n = 144: 87 SM-AHN, 23 MCL, 17 ASM, 14 ISM, 2 SSM, 1 Not SM)",
    dose_range     = "200-400 mg single dose (HV); 30-600 mg QD (GIST); 30-400 mg QD (SM)",
    co_medication  = "PPI use >= 5 days prior to >= 1 PK sample: 27.9% overall (0% HV, 34.8% GIST, 41.0% SM)",
    formulation    = "35.3% with tablet PK data, 65.3% with capsule PK data (Table 3)",
    notes          = "Pooled NONMEM dataset across Studies BLU-285-0101 (n = 30), BLU-285-0102 (n = 30, fasted only), BLU-285-0105 (n = 62), BLU-285-1101 (n = 221), BLU-285-2101 (n = 86), and BLU-285-2202 (n = 58). Baseline demographics from Table 2 and Table 3."
  )

  ini({
    # Fixed-effects structural parameters (Table 6 FDA Reviewer Independent Verification,
    # run881.mod; identical to Applicant Table 5 except tvV = 988 L in Table 6 vs 987 L in Table 5).
    lktr_tab <- log(3.31); label("Typical transit absorption rate constant for tablets (1/h)") # Table 5 & Table 6 'tvKTRT' = 3.31 (SE 0.0469, RSE 1.417%)
    lktr_cap <- log(3.79); label("Typical transit absorption rate constant for capsules (1/h)") # Table 5 & Table 6 'tvKTRC' = 3.79 (SE 0.0888, RSE 2.343%)
    lcl      <- log(15.9); label("Typical apparent oral clearance in HV and GIST (L/h)") # Table 5 & Table 6 'tvCL' = 15.9 (SE 0.433, RSE 2.723%)
    lvc      <- log(988);  label("Typical apparent central volume of distribution at 55.6 kg LBM (L)") # Table 6 'tvV' = 988 (SE 22.4, RSE 2.267%; Applicant Table 5 = 987, RSE 2.4%)
    lvp      <- log(233);  label("Typical apparent peripheral volume of distribution (L)") # Table 5 & Table 6 'tvV2' = 233 (SE 19.2, RSE 8.24%)
    lq       <- log(13.7); label("Typical apparent inter-compartmental clearance (L/h)") # Table 5 & Table 6 'tvQ' = 13.7 (SE 2.55, RSE 18.61%)
    lfdepot  <- fixed(log(1)); label("Reference relative bioavailability for healthy volunteers without PPI (fraction)") # Structural anchor F1 = 1 (Section 4.1.2)

    # Time-dependent decrease in CL/F for systemic mastocytosis patients (Emax function of time)
    cl_time_max <- -0.381;  label("Maximum fractional time-dependent decrease in CL/F for SM patients (fraction)") # Table 5 & Table 6 'IMAX' = 0.381 decrease (SE 0.0391, RSE 10.26%)
    lcl_t50     <- log(211); label("Time to half-maximum decrease in CL/F for SM patients (h)") # Table 5 & Table 6 'IT50' = 211 h (SE 56.7, RSE 26.87%)

    # Covariate effects (multiplicative fold factors except power exponent cov_lbm_vc)
    cov_lbm_vc            <- fixed(0.37);  label("Power exponent of lean body weight on Vc/F (unitless)") # Table 5 & Table 6 'LBWT_V' = 0.37 (FIXED)
    cov_conmed_ppi_fdepot <- fixed(0.769); label("Fold effect of concomitant PPI on relative bioavailability (unitless)") # Table 5 & Table 6 'PPI_F' = 0.769 (FIXED)
    cov_tumtp_sm_fdepot   <- 0.656; label("Relative bioavailability fold factor for SM patients vs HV (unitless)") # Table 5 & Table 6 'SM_F' = 0.656 (SE 0.0337, RSE 5.137%)
    cov_tumtp_gist_fdepot <- 0.818; label("Relative bioavailability fold factor for GIST patients vs HV (unitless)") # Table 5 & Table 6 'GIST_F' = 0.818 (SE 0.0266, RSE 3.252%)
    cov_tumtp_sm_ktr      <- 1.23;  label("Fold effect of SM status on transit absorption rate constant (unitless)") # Table 5 & Table 6 'SM_KTR' = 1.23 (SE 0.0394, RSE 3.203%)
    cov_conmed_ppi_ktr    <- 0.85;  label("Fold effect of concomitant PPI on transit absorption rate constant (unitless)") # Table 5 & Table 6 'PPI_KTR' = 0.85 (SE 0.0287, RSE 3.376%)
    cov_tumtp_sm_cl       <- 1.34;  label("Fold effect of SM status on baseline CL/F (unitless)") # Table 5 & Table 6 'SM_CL' = 1.34 (SE 0.0746, RSE 5.567%)
    cov_race_black_cl     <- 1.25;  label("Fold effect of Black or African American race on CL/F (unitless)") # Table 5 & Table 6 'RACEBC' = 1.25 (SE 0.0712, RSE 5.696%)
    cov_race_asian_cl     <- 0.835; label("Fold effect of Asian race on CL/F (unitless)") # Table 5 & Table 6 'RACEAC' = 0.835 (SE 0.175, RSE 20.96%)
    cov_sexf_cl           <- 0.924; label("Fold effect of female sex on CL/F (unitless)") # Table 5 & Table 6 'SEX_CL' = 0.924 (SE 0.0523, RSE 5.66%)

    # Inter-individual variability (Table 6 exact NONMEM $OMEGA variances and covariance)
    etalcl + etalvc ~ c(0.177, 0.122, 0.228) # Table 6 'IIV_CL' = 0.177 (42.07% CV), 'Corr(IIV_CL - IIV_V)' cov = 0.122 (r = 0.6073), 'IIV_V' = 0.228 (47.75% CV)
    etalktr         ~ 0.072                  # Table 6 'IIV_KTR' = 0.072 (26.83% CV)

    # Between-occasion variability across 3 occasions (Table 6 $OMEGA SAME repeats)
    etaiov_lfdepot_1 ~ 0.0629        # Table 6 'BOV_F' = 0.0629 (25.08% CV), C1D1 postdose
    etaiov_lfdepot_2 ~ fixed(0.0629) # Table 6 'BOV_F_2' = 0.0629 (25.08% CV), C1D15 postdose (SAME block)
    etaiov_lfdepot_3 ~ fixed(0.0629) # Table 6 'BOV_F_3' = 0.0629 (25.08% CV), other time points (SAME block)
    etaiov_lktr_1    ~ 0.0942        # Table 6 'BOV_KTR' = 0.0942 (30.69% CV), C1D1 postdose
    etaiov_lktr_2    ~ fixed(0.0942) # Table 6 'BOV_KTR_2' = 0.0942 (30.69% CV), C1D15 postdose (SAME block)
    etaiov_lktr_3    ~ fixed(0.0942) # Table 6 'BOV_KTR_3' = 0.0942 (30.69% CV), other time points (SAME block)

    # Study-stratified proportional residual error SDs (sqrt of Table 6 $SIGMA variances)
    propSd_Cc_study0101 <- 0.1709; label("Proportional residual error SD for Studies BLU-285-0101/0102 (fraction)") # Table 6 'Sigma(1)' = 0.0292 (17.09% CV; Table 5 = 17.1%)
    propSd_Cc_study0105 <- 0.1841; label("Proportional residual error SD for Study BLU-285-0105 (fraction)") # Table 6 'Sigma(2)' = 0.0339 (18.41% CV; Table 5 = 18.4%)
    propSd_Cc_study2101 <- 0.2309; label("Proportional residual error SD for Studies BLU-285-2101/2202 (fraction)") # Table 6 'Sigma(3)' = 0.0533 (23.09% CV; Table 5 = 23.1%)
    propSd_Cc_study1101 <- 0.2617; label("Proportional residual error SD for Study BLU-285-1101 (fraction)") # Table 6 'Sigma(4)' = 0.0685 (26.17% CV; Table 5 = 26.2%)
  })

  model({
    # 1. Occasion-specific IOV terms (OCC = 1: C1D1; OCC = 2: C1D15; OCC = 3: other)
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC != 1) * (OCC != 2)
    iov_lfdepot <- occ1 * etaiov_lfdepot_1 + occ2 * etaiov_lfdepot_2 + occ3 * etaiov_lfdepot_3
    iov_lktr    <- occ1 * etaiov_lktr_1    + occ2 * etaiov_lktr_2    + occ3 * etaiov_lktr_3

    # 2. Covariate multipliers
    cl_t50    <- exp(lcl_t50)
    cl_sm_t   <- 1 + TUMTP_SM * cl_time_max * time / (cl_t50 + time)
    cl_cov    <- (1 - TUMTP_SM + TUMTP_SM * cov_tumtp_sm_cl) *
      (1 - RACE_BLACK + RACE_BLACK * cov_race_black_cl) *
      (1 - RACE_ASIAN + RACE_ASIAN * cov_race_asian_cl) *
      (1 - SEXF + SEXF * cov_sexf_cl) *
      cl_sm_t

    ktr_base  <- (1 - FORM_CAPSULE) * exp(lktr_tab) + FORM_CAPSULE * exp(lktr_cap)
    ktr_cov   <- (1 - TUMTP_SM + TUMTP_SM * cov_tumtp_sm_ktr) *
      (1 - CONMED_PPI + CONMED_PPI * cov_conmed_ppi_ktr)

    f_dis     <- (1 - TUMTP_SM - TUMTP_GIST) +
      TUMTP_SM * cov_tumtp_sm_fdepot +
      TUMTP_GIST * cov_tumtp_gist_fdepot
    f_cov     <- f_dis * (1 - CONMED_PPI + CONMED_PPI * cov_conmed_ppi_fdepot)

    # 3. Individual PK parameters
    ktr    <- ktr_base * ktr_cov * exp(etalktr + iov_lktr)
    cl     <- exp(lcl + etalcl) * cl_cov
    vc     <- exp(lvc + etalvc) * (LBM / 55.6)^cov_lbm_vc
    vp     <- exp(lvp)
    q      <- exp(lq)
    fdepot <- exp(lfdepot + iov_lfdepot) * f_cov

    # 4. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 5. ODE system: 4 additional transit compartments for tablet (FORM_CAPSULE = 0),
    # 5 additional transit compartments for capsule (FORM_CAPSULE = 1).
    d/dt(depot)       <- -ktr * depot
    d/dt(transit1)    <-  ktr * depot    - ktr * transit1
    d/dt(transit2)    <-  ktr * transit1 - ktr * transit2
    d/dt(transit3)    <-  ktr * transit2 - ktr * transit3
    d/dt(transit4)    <-  ktr * transit3 - ktr * transit4
    d/dt(transit5)    <-  FORM_CAPSULE * ktr * transit4 - ktr * transit5
    d/dt(central)     <- (1 - FORM_CAPSULE) * ktr * transit4 +
      FORM_CAPSULE * ktr * transit5 - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 6. Bioavailability
    f(depot) <- fdepot

    # 7. Observation (mg / L * 1000 = ng/mL) and study-stratified proportional error
    Cc <- 1000 * central / vc
    is_study0101 <- 1 - STUDY_BLU285_0105 - STUDY_BLU285_2101_2202 - STUDY_BLU285_1101
    propSd <- is_study0101 * propSd_Cc_study0101 +
      STUDY_BLU285_0105 * propSd_Cc_study0105 +
      STUDY_BLU285_2101_2202 * propSd_Cc_study2101 +
      STUDY_BLU285_1101 * propSd_Cc_study1101
    Cc ~ prop(propSd)
  })
}
