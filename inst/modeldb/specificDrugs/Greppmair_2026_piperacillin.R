Greppmair_2026_piperacillin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous piperacillin",
    "(given as piperacillin-tazobactam) in critically ill WOMEN without",
    "kidney replacement therapy, pooled from four German ICU studies",
    "(Greppmair 2026). First-order elimination; clearance and central",
    "volume scaled to ideal body weight (fixed exponents 0.75 and 1), and",
    "clearance further scaled by median-normalized power functions of",
    "Cockcroft-Gault creatinine clearance, serum procalcitonin and serum",
    "albumin. Between-subject variability on clearance and central volume,",
    "between-occasion (treatment-day) variability on clearance, and a",
    "proportional residual error. Predicts TOTAL plasma piperacillin."
  )
  reference <- paste(
    "Greppmair S, Pesthy S, Zoller M, Scharf C, Brinkmann A, Frey O,",
    "Zander J, Liebchen N, Hagel S, Wicha SG, Dorn C, Boing S, Liebchen U",
    "(2026). Population pharmacokinetics of piperacillin based on",
    "multicenter data to support model-informed precision dosing in",
    "critically ill women. Antimicrob Agents Chemother.",
    "doi:10.1128/aac.00986-26.",
    sep = " "
  )
  vignette <- "Greppmair_2026_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Size descriptor for allometric scaling of CL (fixed exponent 0.75)",
        "and V1 (fixed exponent 1), centered on 56.45 kg (Greppmair 2026",
        "final-model equation; supplement section 2.3 NONMEM $PK",
        "'(IBW/56.45)'). Supplement section 1.2 cites McCarron and Devine",
        "1974, i.e. the Devine formula; for women IBW (kg) = 45.5 + 2.3 kg",
        "per inch of height over 60 inches. Cohort median 56 kg (range",
        "30-69; Table 1)."
      ),
      source_name = "IBW"
    ),
    CRCL = list(
      description = "Creatinine clearance estimated with the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "RAW Cockcroft-Gault creatinine clearance in mL/min, NOT",
        "body-surface-area normalized (the canonical CRCL default is",
        "mL/min/1.73 m^2; this model uses the raw variant, as do",
        "LaporteAmargos_2026_piperacillin.R and Delattre_2010_amikacin.R).",
        "Power effect on CL centered on 60.35 mL/min (final-model equation;",
        "NONMEM $PK 'CLGFRCG = (GFRCG/60.35)**THETA(9)'). The source column",
        "is GFRCG. The paper does not state which body weight entered the",
        "Cockcroft-Gault formula. Cockcroft-Gault was selected over CKD-EPI",
        "and Jelliffe estimates (OFV drops -214.2, -212.0 and -199.9).",
        "Supplement section 1.2: continuous covariates were linearly",
        "time-interpolated where appropriate, so this may be supplied as a",
        "time-varying column. Cohort median 51 mL/min (range 10-224;",
        "Table 1)."
      ),
      source_name = "GFRCG"
    ),
    PROCALCITONIN = list(
      description = "Serum procalcitonin concentration",
      units = "ug/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reported in ng/mL, numerically identical to ug/L. Power effect on",
        "CL centered on 2.05 ng/mL (final-model equation; NONMEM $PK",
        "'CLPCT = (PCT/2.05)**THETA(10)'). MISSING VALUES: procalcitonin",
        "was only available at two of four centers (63% unavailable). The",
        "NONMEM code codes a missing value as -99 and then sets the",
        "procalcitonin factor to exactly 1; supplying the reference value",
        "2.05 reproduces that branch exactly. The paper calls this median",
        "imputation. Cohort median 1.6 ng/mL (range 0.1-247.3; Table 1)."
      ),
      source_name = "PCT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical ALB is in g/L; the paper reports and calibrates in",
        "g/dL, so model() converts with alb_gdL <- ALB * 0.1 before the",
        "power effect on CL centered on 2.5 g/dL (final-model equation;",
        "NONMEM $PK 'CLALBU = (ALBU/2.5)**THETA(11)'). MISSING VALUES:",
        "albumin was unavailable at one of four centers (55% unavailable);",
        "the NONMEM code sets the albumin factor to exactly 1 for a missing",
        "(-99) value, which supplying ALB = 25 g/L reproduces exactly.",
        "Cohort median 2.5 g/dL (range 1.1-4.0; Table 1)."
      ),
      source_name = "ALBU"
    ),
    OCC = list(
      description = "Integer-valued occasion index (treatment day) for the between-occasion variability on clearance",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplement section 1.2: 'occasion defined as treatment day'.",
        "The NONMEM $PK assigns one IOV eta per occasion for OCC = 1..10",
        "with $OMEGA BLOCK(1) SAME, so occasions 2..10 share the occasion-1",
        "variance. A record with OCC outside 1..10 carries no",
        "between-occasion variability. For a single-occasion simulation pass",
        "OCC = 1."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL and V1 (supplement Table 2.4.1) but not retained; ideal body weight was used for allometric scaling. Cohort median 70 kg (range 43-193; Table 1)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened on CL and V1 (supplement Table 2.4.1) but not retained. Cohort median 164 cm (range 135-178; Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained."
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained. Cohort median 13 mg/dL (range 1-31; Table 1)."
    ),
    IL6 = list(
      description = "Interleukin-6",
      units = "ng/L",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained."
    ),
    LACT = list(
      description = "Serum lactate",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened on CL (supplement Table 2.4.1) but not retained."
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score",
      units = "(points)",
      type = "continuous",
      notes = "Screened on CL and V1 (supplement Table 2.4.1) but not retained. Serum cholinesterase was also screened on CL and not retained; it has no canonical covariate column and is documented here rather than given a placeholder entry."
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      notes = "Screened on CL and V1 (supplement Table 2.4.1) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 132L,
    n_studies = 4L,
    age_range = "21-94 years (training set; full cohort 21-94)",
    age_median = "70 years (training set; full cohort 71)",
    weight_range = "44-193 kg (training set; full cohort 43-193)",
    weight_median = "73 kg (training set; full cohort 70)",
    sex_female_pct = 100,
    race_ethnicity = "Not reported (all centers in Germany).",
    disease_state = paste(
      "Critically ill adult women in intensive care treated with",
      "piperacillin-tazobactam, 84% with sepsis. Patients on kidney",
      "replacement therapy or extracorporeal support were EXCLUDED, so the",
      "model should not be extrapolated to them. Cockcroft-Gault creatinine",
      "clearance 10-224 mL/min (median 51)."
    ),
    dose_range = paste(
      "Intravenous piperacillin-tazobactam: continuous infusion with an",
      "optional loading dose at the physicians' discretion in three",
      "studies, and 30 min intermittent infusions in one study. Individual",
      "doses are not reported in the paper."
    ),
    regions = "Germany (11 intensive care units).",
    notes = paste(
      "Pooled from four previously published studies (Jena / TARGET trial,",
      "Heidenheim, Regensburg, Munich). 923 total piperacillin serum",
      "concentrations from 165 women were split at random by patient into",
      "a training set (132 patients) and an external evaluation set (33",
      "patients); the model was fit to the training set in NONMEM 7.5",
      "(FOCE-I). Table 2 reports n = 123 in its title while the Discussion",
      "and Table S1 give 132 training patients. Samples were taken at",
      "steady state: at least once daily under continuous infusion,",
      "multiple timed samples in the intermittent-infusion study."
    )
  )

  ini({
    # Final estimates are taken at the precision printed in the NONMEM $THETA
    # / $OMEGA of the supplement (section 2.3, 'Model code'); every value
    # rounds to Greppmair 2026 Table 2.
    lcl <- log(6.25386)
    label("Clearance for IBW 56.45 kg, CrCL 60.35 mL/min, procalcitonin 2.05 ng/mL, albumin 2.5 g/dL (L/h)") # Supplement 2.3 THETA(3) = 6.25386; Table 2 'Clearance [L/h] 6.25 (3.6)'
    lvc <- log(9.74448)
    label("Central volume of distribution for IBW 56.45 kg (L)") # Supplement 2.3 THETA(4) = 9.74448; Table 2 'Central volume of distribution [L] 9.74 (17.8)'
    lvp <- log(9.62601)
    label("Peripheral volume of distribution (L)") # Supplement 2.3 THETA(5) = 9.62601; Table 2 'Peripheral volume of distribution [L] 9.63 (5.6)'
    lq <- log(15.5533)
    label("Intercompartmental clearance (L/h)") # Supplement 2.3 THETA(6) = 15.5533; Table 2 'Intercompartmental clearance [L/h] 15.6 (20.4)'

    cov_ibw_cl <- fixed(0.75)
    label("Allometric exponent of IBW on CL (unitless)") # Supplement 2.3 THETA(8) = 0.75 FIX; supplement 1.2 'fixed exponent of 0.75'
    cov_ibw_vc <- fixed(1)
    label("Allometric exponent of IBW on V1 (unitless)") # Supplement 2.3 THETA(7) = 1 FIX; supplement 1.2 'exponent of 1'

    cov_crcl_cl <- 0.637238
    label("Power exponent of Cockcroft-Gault creatinine clearance on CL (unitless)") # Supplement 2.3 THETA(9) = 0.637238; Table 2 'COV_CL_CG 0.64 (6.5)'
    cov_procalcitonin_cl <- -0.178393
    label("Power exponent of procalcitonin on CL (unitless)") # Supplement 2.3 THETA(10) = -0.178393; Table 2 'COV_CL_PCT -0.18 (9.4)'
    cov_alb_cl <- 0.617027
    label("Power exponent of serum albumin on CL (unitless)") # Supplement 2.3 THETA(11) = 0.617027; Table 2 'COV_CL_ALB 0.62 (37.6)'

    # IIV variances from the NONMEM $OMEGA. Table 2 prints the SD 0.36 and
    # 0.40 against swapped row labels; the $OMEGA comments, the Results text
    # ('final model: CL 37.6, V1: 41.2') and the bootstrap column all place
    # 0.36 on CL and 0.40 on V1. ETA(3) on V2 is 0 FIX and is omitted.
    etalcl ~ 0.131646 # Supplement 2.3 $OMEGA ETA(1) = 0.131646 (SD 0.363, CV 37.6%)
    etalvc ~ 0.156794 # Supplement 2.3 $OMEGA ETA(2) = 0.156794 (SD 0.396, CV 41.2%)

    # Between-occasion variability on CL, one eta per treatment day for
    # OCC 1..10; occasions 2..10 are $OMEGA BLOCK(1) SAME.
    etaiov_cl_1 ~ 0.0107501 # Supplement 2.3 $OMEGA BLOCK(1) 0.0107501 (SD 0.104); Table 2 'IOV Clearance SD 0.10 (18.9), CV 10.4%'
    etaiov_cl_2 ~ fixed(0.0107501)
    etaiov_cl_3 ~ fixed(0.0107501)
    etaiov_cl_4 ~ fixed(0.0107501)
    etaiov_cl_5 ~ fixed(0.0107501)
    etaiov_cl_6 ~ fixed(0.0107501)
    etaiov_cl_7 ~ fixed(0.0107501)
    etaiov_cl_8 ~ fixed(0.0107501)
    etaiov_cl_9 ~ fixed(0.0107501)
    etaiov_cl_10 ~ fixed(0.0107501)

    # NONMEM $ERROR: W = SQRT((THETA(1)*IPRED)**2 + THETA(2)**2) with
    # $SIGMA 1 FIX, i.e. a combined2 error whose additive part is fixed to a
    # negligible 0.0001 mg/L ('Combined error (effectively proportional)').
    propSd <- 0.24633
    label("Proportional residual error (fraction)") # Supplement 2.3 THETA(1) = 0.24633; Table 2 'Proportional SD 0.25 (1.7)'
    addSd <- fixed(0.0001)
    label("Additive residual error (mg/L)") # Supplement 2.3 THETA(2) = 0.0001 FIX
  })

  model({
    # Occasion (treatment day) indicators; a record with OCC outside 1..10
    # carries no between-occasion variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5 + oc6 * etaiov_cl_6 +
      oc7 * etaiov_cl_7 + oc8 * etaiov_cl_8 + oc9 * etaiov_cl_9 +
      oc10 * etaiov_cl_10

    # Albumin is supplied in g/L (canonical) and the model was calibrated in
    # g/dL.
    alb_gdL <- ALB * 0.1

    # Final-model equations (Greppmair 2026 Results; supplement 2.3 $PK):
    # CL = 6.25 * (IBW/56.45)^0.75 * (GFRCG/60.35)^0.64 * (PCT/2.05)^-0.18
    #      * (ALB/2.5)^0.62 * exp(ETA_CL + IOV_CL)
    # V1 = 9.74 * (IBW/56.45)^1 * exp(ETA_V1); V2 = 9.63; Q = 15.6
    cl <- exp(lcl + etalcl + iov_cl) * (IBW / 56.45)^cov_ibw_cl *
      (CRCL / 60.35)^cov_crcl_cl *
      (PROCALCITONIN / 2.05)^cov_procalcitonin_cl *
      (alb_gdL / 2.5)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (IBW / 56.45)^cov_ibw_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ADVAN3 TRANS4: two compartments, doses (intravenous infusions) into
    # central.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg over volume in L gives mg/L (total serum piperacillin).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
