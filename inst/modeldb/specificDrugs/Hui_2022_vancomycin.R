Hui_2022_vancomycin <- function() {
  description <- paste(
    "Two-compartment intravenous-infusion population PK model for vancomycin in critically ill",
    "Chinese neonates and infants (NICU, postnatal age 7-114 days at first dose). Clearance scales",
    "allometrically on body weight (exponent 0.75, also on Q; exponent 1 on Vc and Vp, all",
    "normalised to 1.7 kg), matures with postmenstrual age through an unnormalised Hill function",
    "(PMA50 197 days, Hill 7.02) and falls with serum creatinine as a power of (40 umol/L / SCr).",
    "Log-normal between-subject and between-occasion (treatment episode) variability on CL and a",
    "combined additive-plus-proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Hui KHM, Lam HS, Chow CHT, Li YSJ, Leung PHT, Chan LYB, Lee CP, Ewig CLY, Cheung YT, Lam TNT.",
    "Using Electronic Health Records for Personalized Dosing of Intravenous Vancomycin in Critically",
    "Ill Neonates: Model and Web-Based Interface Development Study.",
    "JMIR Med Inform. 2022;10(1):e29458. doi:10.2196/29458.",
    "Structural equations from the Table 3 footnote a (typeset as images in the article).",
    sep = " "
  )
  vignette <- "Hui_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; the source linearly interpolated and extrapolated recorded weights to every",
        "record (Methods). Allometric scaling (WT / 1.7)^exponent on all four disposition",
        "parameters, exponents fixed at 0.75 (CL, Q) and 1 (Vc, Vp) (Table 3 and footnote a). 1.7 kg",
        "is the rounded cohort median body weight (Table 2: 1.68 kg).",
        sep = " "
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; the source computed PMA at every record as the time since the first day of",
        "the mother's last menstrual period, IN DAYS (Methods; Table 3 footnote a). This model takes",
        "PAGE in weeks, the scale of the neonatal PAGE precedents, and converts inside model() with",
        "pma_days = PAGE * 7 before the Hill maturation PMA^h / (PMA^h + 197^h). Cohort PMA at first",
        "dose 25.7-53.3 weeks (median 33.7; Table 2).",
        sep = " "
      ),
      source_name = "PMA"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; the source carried the nearest-in-time measurement to each record and replaced",
        "values below the 15 umol/L LLOQ with 7.5 umol/L (Methods). Enters CL as the INVERTED power",
        "ratio (40 / SCr)^0.541 (Table 3 footnote a), so CL falls as creatinine rises; 40 umol/L is",
        "the rounded cohort median (Table 2: 42 umol/L, range 15-252 plus 12 BLQ).",
        sep = " "
      ),
      source_name = "SCr"
    ),
    OCC = list(
      description = "Treatment-episode (occasion) index for between-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC', not by a model() expression.",
        "The source defines BOV as variability in CL within a subject between treatment episodes",
        "(Methods) and counts 1-6 episodes per subject after combining (Table 2: 131 subjects with",
        "one episode, 76 with two or more). The rule for combining or splitting episodes is not",
        "reported. The event table must contain at least two distinct OCC values, otherwise",
        "rxSolve() stops with 'required for solving: THETA[1]'; to simulate a single episode, append",
        "an evid = 2 record with OCC = 2 after each subject's last record. rxode2 draws a separate",
        "occasion effect per subject and OCC level only when at least one simulated subject has two",
        "or more OCC levels.",
        sep = " "
      ),
      source_name = "episode"
    )
  )

  covariatesDataExcluded <- list(
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      notes = paste(
        "Collected (Table 2: median 30.1 weeks, 24.1-41.3) and used to compute PMA; not a separate",
        "covariate in the final model.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Collected (Table 2: 45.9% female); the paper tested covariates only on WT, PMA and SCr."
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 207L,
    n_studies = 1L,
    n_concentrations = 689L,
    age_range = "postnatal age 7-114 days at first dose (median 17); postmenstrual age 25.7-53.3 weeks (median 33.7)",
    age_median = "17 days postnatal",
    ga_range = "24.1-41.3 weeks (median 30.1)",
    weight_range = "0.47-7.36 kg (per-subject median body weight; cohort median 1.68 kg)",
    weight_median = "1.68 kg",
    birth_weight_range = "0.44-4.14 kg (median 1.32)",
    sex_female_pct = 45.9,
    race_ethnicity = "Chinese (all subjects)",
    disease_state = paste(
      "Critically ill neonates and infants (< 1 year postnatal age) in the neonatal intensive care",
      "unit treated with intravenous vancomycin for severe infection. Major congenital heart disease",
      "and vancomycin started within 7 days of birth were exclusion criteria.",
      sep = " "
    ),
    renal_function = "Serum creatinine median 42 umol/L (range 15-252), plus 12 BLQ (< 15 umol/L) measurements",
    dose_range = "Intravenous infusion, median 14 mg/kg per dose (range 5-31); infusion rates as recorded",
    regions = "Hong Kong (Prince of Wales Hospital and Queen Elizabeth Hospital), 2016-2017",
    notes = paste(
      "Retrospective electronic-health-record data (Table 2). 689 serum vancomycin concentrations",
      "(median 9.9 mg/L, range 1.9-84.8, plus 16 BLQ < 1 mg/L handled by the M3 method), 1-21 per",
      "subject. NONMEM 7.4 FOCE-I; 1000-sample bootstrap; prediction-corrected VPC (Figure 3).",
      sep = " "
    )
  )

  ini({
    # Typical values for a 1.7 kg neonate with SCr 40 umol/L. TVCL is the
    # FULLY MATURE clearance: the Hill term in model() is not normalised to a
    # reference PMA, so a neonate at the cohort median PMA (33.7 weeks = 236
    # days) has 0.78 x TVCL.
    lcl <- log(0.140); label("Clearance at full maturation, WT 1.7 kg, SCr 40 umol/L (L/h)") # Table 3 'TVCL, L/h' = 0.140 (90% CI 0.123-0.159)
    lvc <- log(0.769); label("Central volume of distribution at WT 1.7 kg (L)") # Table 3 'TVVc, L' = 0.769 (0.705-0.839)
    lq <- log(0.147); label("Intercompartmental clearance at WT 1.7 kg (L/h)") # Table 3 'TVQ, L/h' = 0.147 (0.087-0.249)
    lvp <- log(0.285); label("Peripheral volume of distribution at WT 1.7 kg (L)") # Table 3 'TVVp, L' = 0.285 (0.211-0.385)

    # PMA maturation of CL (Hill). Table 3 footnote b: parameters were
    # estimated on the logarithmic scale, so the Hill coefficient is lhill.
    ltmat50 <- log(197); label("Postmenstrual age at 50% clearance maturation (day)") # Table 3 'theta PMA,CL,Mat50, days' = 197 (188-206)
    lhill <- log(7.02); label("Hill coefficient of the PMA maturation of clearance (unitless)") # Table 3 'theta PMA,CL,Hill' = 7.02 (5.05-9.76)

    # Serum creatinine: power of the inverted ratio (40 / SCr).
    cov_creat_cl <- 0.541; label("Power exponent of the inverted ratio (40 umol/L / CREAT) on CL (unitless)") # Table 3 'theta Scr,CL' = 0.541 (0.455-0.644)

    # Allometric exponents, fixed (Table 3 'Fixed at 0.75' / 'Fixed at 1').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT / 1.7) on CL (unitless)") # Table 3 'theta WT,CL and theta WT,Q' = Fixed at 0.75
    cov_wt_q <- fixed(0.75); label("Allometric exponent of (WT / 1.7) on Q (unitless)") # Table 3 'theta WT,CL and theta WT,Q' = Fixed at 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT / 1.7) on Vc (unitless)") # Table 3 'theta WT,Vc and theta WT,Vp' = Fixed at 1
    cov_wt_vp <- fixed(1); label("Allometric exponent of (WT / 1.7) on Vp (unitless)") # Table 3 'theta WT,Vc and theta WT,Vp' = Fixed at 1

    # Table 3 footnote n: CV% = sqrt(exp(omega^2) - 1) x 100, so
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.015015698 # Table 3 'CVCL, %' = 12.3 -> log(1 + 0.123^2)
    etaiov_lcl ~ 0.01753437 | OCC # Table 3 'CVCL BOV, %' = 13.3 -> log(1 + 0.133^2); one draw per subject and treatment episode

    propSd <- 0.168; label("Proportional residual error (fraction)") # Table 3 'sigma prop, %' = 16.8 (12.2-23.2)
    addSd <- 1.76; label("Additive residual error (mg/L)") # Table 3 'sigma add, mg/L' = 1.76 (1.25-2.47)
  })

  model({
    # Table 3 footnote a:
    #   CL = TVCL x (WT/1.7)^0.75 x PMA^Hill / (PMA^Hill + Mat50^Hill) x (40/SCr)^theta_SCr
    #   Vc = TVVc x (WT/1.7);  Q = TVQ x (WT/1.7)^0.75;  Vp = TVVp x (WT/1.7)
    # with PMA in days and SCr in umol/L.
    pma_days <- PAGE * 7
    hill <- exp(lhill)
    tm50_cl <- exp(ltmat50)
    f_mat_cl <- pma_days^hill / (pma_days^hill + tm50_cl^hill)

    cl <- exp(lcl + etalcl + etaiov_lcl) * (WT / 1.7)^cov_wt_cl * f_mat_cl * (40 / CREAT)^cov_creat_cl
    vc <- exp(lvc) * (WT / 1.7)^cov_wt_vc
    q <- exp(lq) * (WT / 1.7)^cov_wt_q
    vp <- exp(lvp) * (WT / 1.7)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
