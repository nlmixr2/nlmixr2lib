Bhagunde_2026_lecanemab_cdrsb <- function() {
  description <- paste(
    "Integrated PK - amyloid PET - CDR-SB disease-progression model for",
    "subjects with early Alzheimer's disease (MCI due to AD or mild AD)",
    "receiving the anti-protofibril monoclonal antibody lecanemab.",
    "Lecanemab serum concentration (two-compartment population PK)",
    "stimulates first-order elimination of brain amyloid plaque in a",
    "turnover model, dA3/dt = kin - kout * (1 + DESLP * C1) * A3, with",
    "baseline plaque on the logit scale (maximum 250 Centiloids) and an",
    "additive amyloid-floor random effect giving amyloid PET = A3 +",
    "AMFLOOR. Clinical Dementia Rating - Sum of Boxes (CDR-SB) follows a",
    "Richards function, dA4/dt = IR * A4 * (1 - (A4/18)^SHP), whose",
    "intrinsic rate IR is the sum of an amyloid-dependent component",
    "(linear in amyloid PET between 0 Centiloids and an estimated",
    "breakpoint of 105 Centiloids, constant above it) and a",
    "non-amyloid component that falls with baseline MMSE. Baseline CDR-SB",
    "is on the logit scale of the 18-point maximum with effects of",
    "baseline diagnosis (mild AD vs MCI) and baseline MMSE. CDR-SB/18 is",
    "beta-distributed with precision TAU. The amyloid PET layer was fit",
    "first (NONMEM FOCE-I, 4575 observations, 1119 subjects) and its",
    "individual predictions drove the CDR-SB fit (NONMEM SAEM/IMP, 8456",
    "observations, 1012 subjects) from lecanemab Study 201 (Core and",
    "OLE) and Clarity AD (Study 301, Core and OLE); the PK and amyloid",
    "layers are therefore held fixed here.",
    sep = " "
  )
  reference <- paste(
    "Bhagunde P, Penner N, Willis BA, Bell R, Sachdev P, Charil A,",
    "Irizarry MC, Hersch S, Reyderman L (2026).",
    "Brain amyloid plaque levels affect clinical progression in",
    "Alzheimer disease: assessment of amyloid PET and change in CDR-SB",
    "utilizing semi-mechanistic model.",
    "CPT Pharmacometrics Syst Pharmacol 15(2):e70173.",
    "doi:10.1002/psp4.70173.",
    "Lecanemab population PK driver (CL, V1, V2, Q and their covariate",
    "effects) taken from the published model of",
    "Majid O, Cao Y, Willis BA, et al. (2024) Population pharmacokinetics",
    "and exposure-response analyses of safety (ARIA-E and isolated ARIA-H)",
    "of lecanemab in subjects with early Alzheimer's disease.",
    "CPT Pharmacometrics Syst Pharmacol 13(12):2111-2123.",
    "doi:10.1002/psp4.13224, because the updated PK model of the present",
    "paper (supplement Table S1) does not print its clearance estimate.",
    sep = " "
  )
  vignette <- "Bhagunde_2026_lecanemab_cdrsb"

  # Brain amyloid plaque (same state name as Bhagunde_2026_lecanemab_gfap,
  # which carries the same amyloid sub-model as a fixed driver) and the
  # CDR-SB disease-progression state.
  paper_specific_compartments <- c("plaque", "cdrsb")
  paper_specific_parameters <- c(
    "amfloor",
    "ir_amyloid",
    "ir_nonamyloid",
    "lpet_brk",
    "lshape_richards",
    "lprecision_cdrsb"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "lecanemab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "lecanemab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    plaque = list(
      analyte = "brain amyloid-beta plaque burden (amyloid PET)",
      units = "CL (Centiloid)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdrsb = list(
      analyte = "Clinical Dementia Rating - Sum of Boxes (CDR-SB)",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PK driver only: power terms on lecanemab CL and V1 normalised",
        "to 72 kg (Majid 2024 Table 1 equations; the present paper's",
        "Appendix B uses the same WGT/72 normalisation). Tested but not",
        "retained on baseline amyloid plaque (Table S2) or on the CDR-SB",
        "parameters (Results).",
        sep = " "
      ),
      source_name = "BWGTC"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "PK driver only: power term on lecanemab CL normalised to 43 g/L (Majid 2024 Table 1 equation).",
      source_name = "ALB"
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "1 = female, 0 = male. PK driver only: ratios 0.791 on CL and",
        "0.868 on V1 (Majid 2024 Table 1). Sex on DESLP and on AMFLOOR",
        "was removed in backward elimination (Table S2).",
        sep = " "
      ),
      source_name = "SEXN"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = "PK driver only: ratio 1.13 on lecanemab CL (Majid 2024 Table 1). ADA did not affect the amyloid drug effect (Results).",
      source_name = "ADA"
    ),
    RACE_JAPANESE = list(
      description = "Japanese-heritage race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese)",
      notes = "PK driver only: ratios 0.920 on V1 and 0.671 on V2 (Majid 2024 Table 1).",
      source_name = "RACEN"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power term on the amyloid drug-effect slope DESLP,",
        "(AGE/73)^3.10 (Table 1; the normalisation age 73 is printed in",
        "Appendix B, DESLP = THETA3 * (AGE/73)^THETA7, and in the deposited",
        "amyloid PET control stream, which also imputes a missing age as 73).",
        sep = " "
      ),
      source_name = "AGE"
    ),
    APOE4_CARRIER = list(
      description = "APOE-epsilon4 carrier status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-carrier)",
      notes = paste(
        "1 = heterozygous or homozygous APOE-epsilon4 carrier. Ratio",
        "0.629 on the logit-scale typical baseline amyloid plaque",
        "(Table 1), giving typical baselines of 62 (non-carrier) and 83",
        "(carrier) Centiloids as stated in the Results.",
        sep = " "
      ),
      source_name = "APOE"
    ),
    SCORE_MMSE = list(
      description = "Baseline Mini-Mental State Examination total score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value (BMMSE), time-fixed. Enters the logit baseline",
        "CDR-SB as (1 + 0.0487 * (SCORE_MMSE - 26)) and the non-amyloid",
        "intrinsic rate as (1 - 0.894 * SCORE_MMSE / 26) (Table 2 and",
        "Appendix B). The deposited CDR-SB control stream imputes a",
        "missing BMMSE as 26.",
        sep = " "
      ),
      source_name = "BMMSE"
    ),
    DIS_AD_MILD = list(
      description = "Baseline diagnosis of mild Alzheimer's disease dementia (vs MCI due to AD)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MCI due to AD)",
      notes = paste(
        "1 = mild AD dementia at baseline (deposited control stream",
        "DIAG = 2), 0 = mild cognitive impairment due to AD. Ratio 0.761",
        "on the logit-scale typical baseline CDR-SB, applied as",
        "0.761^DIS_AD_MILD (Table 2 'Diagnosis on baseline CDR-SB';",
        "Appendix B 'Diagnosis = 1 when Mild-AD, else 0').",
        sep = " "
      ),
      source_name = "DIAG"
    )
  )

  covariatesDataExcluded <- list(
    FORM_LEC_PROCESSB = list(
      description = "Lecanemab manufacturing process indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Process A)",
      notes = paste(
        "The updated PK model of the present paper carries Process A and",
        "Process C effects on V1 and V2 (supplement Table S1, Process B",
        "reference) and Majid 2024 carries a Process B bioavailability.",
        "Neither is encoded: the PK layer here mirrors the Majid 2024",
        "structural and patient-covariate model used by",
        "Bhagunde_2026_lecanemab_gfap, with the reference material.",
        sep = " "
      ),
      source_name = "FORM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1012,
    n_studies = 2,
    n_observations = 8456,
    disease_state = paste(
      "Early Alzheimer's disease (mild cognitive impairment due to AD or",
      "mild AD dementia) with confirmed brain amyloid pathology.",
      sep = " "
    ),
    dose_range = paste(
      "Lecanemab IV 2.5 mg/kg biweekly, 5 mg/kg monthly, 5 mg/kg biweekly,",
      "10 mg/kg monthly or 10 mg/kg biweekly (Study 201 Core), 10 mg/kg",
      "biweekly (Study 201 OLE, Clarity AD Core and OLE), or placebo.",
      sep = " "
    ),
    regions = "Global (North America, Europe, Asia including Japan)",
    notes = paste(
      "The PK - amyloid PET - CDR-SB model was fit to 8456 observations",
      "from 1012 subjects with serum PK, at least one baseline and one",
      "post-dose amyloid PET and CDR-SB assessments (43.3% of CDR-SB",
      "observations on placebo and 39.8% on lecanemab 10 mg/kg biweekly",
      "during the Core phases). The amyloid PET PK/PD model was fit to",
      "4575 observations from 1119 subjects. Treatment duration up to 110",
      "months (Study 201) and 54 months (Clarity AD); Study 201 had a 9-59",
      "month treatment gap between Core and OLE. The paper prints no",
      "baseline demographics table.",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------- #
    # Layer 1 -- lecanemab population PK (two-compartment, zero-order   #
    # IV input). FIXED, from Majid 2024 Table 1 (same encoding and      #
    # names as Bhagunde_2026_lecanemab_gfap). The present paper's own   #
    # updated PK model (supplement Table S1) omits its CL estimate.     #
    # ---------------------------------------------------------------- #
    lcl <- fixed(log(0.0154)); label("Lecanemab clearance at the reference subject (L/h)")        # Majid 2024 Table 1: CL = 0.0154 L/h
    lvc <- fixed(log(3.24));   label("Lecanemab central volume at the reference subject (L)")     # Majid 2024 Table 1: V1 = 3.24 L
    lvp <- fixed(log(2.00));   label("Lecanemab peripheral volume at the reference subject (L)")  # Majid 2024 Table 1: V2 = 2.00 L
    lq  <- fixed(log(0.00718)); label("Lecanemab intercompartmental clearance (L/h)")              # Majid 2024 Table 1: Q = 0.00718 L/h

    cov_wt_cl            <- fixed(0.353);  label("Power exponent for body weight on CL, (WT/72)^e (unitless)")            # Majid 2024 Table 1
    cov_alb_cl           <- fixed(-0.374); label("Power exponent for serum albumin on CL, (ALB/43)^e (unitless)")         # Majid 2024 Table 1
    cov_sexf_cl          <- fixed(0.791);  label("Ratio of CL in females to males, applied as e^SEXF (unitless)")         # Majid 2024 Table 1
    cov_ada_pos_cl       <- fixed(1.13);   label("Ratio of CL in ADA-positive to ADA-negative subjects, applied as e^ADA_POS (unitless)")  # Majid 2024 Table 1
    cov_wt_vc            <- fixed(0.513);  label("Power exponent for body weight on V1, (WT/72)^e (unitless)")            # Majid 2024 Table 1
    cov_sexf_vc          <- fixed(0.868);  label("Ratio of V1 in females to males, applied as e^SEXF (unitless)")         # Majid 2024 Table 1
    cov_race_japanese_vc <- fixed(0.920);  label("Ratio of V1 in Japanese to non-Japanese subjects, applied as e^RACE_JAPANESE (unitless)")  # Majid 2024 Table 1
    cov_race_japanese_vp <- fixed(0.671);  label("Ratio of V2 in Japanese to non-Japanese subjects, applied as e^RACE_JAPANESE (unitless)")  # Majid 2024 Table 1

    # ---------------------------------------------------------------- #
    # Layer 2 -- amyloid PET PK/PD model (Table 1, Appendix B). Fit     #
    # before the CDR-SB model and used as its fixed driver, so FIXED.   #
    # Parameter names match Bhagunde_2026_lecanemab_gfap.               #
    # ---------------------------------------------------------------- #
    logitrbase_plaque <- fixed(-1.12);       label("Typical baseline amyloid plaque on the logit scale, BSL = 250 * expit(.) Centiloid (unitless)")  # Table 1: baseline amyloid plaque, estimated on logit scale = -1.12 (RSE 5.35%)
    lkout_plaque      <- fixed(log(0.0572)); label("First-order amyloid plaque elimination rate constant (1/year)")                                    # Table 1: Kout = 0.0572 1/year (RSE 24.4%); half-life 12.1 years
    lslope_plaque     <- fixed(log(0.154));  label("Linear slope of the lecanemab-concentration effect on plaque elimination, DESLP (1/(ug/mL))")       # Table 1: Drug effect (DESLP) = 0.154 (RSE 23.7%)
    amfloor           <- fixed(0);           label("Typical amyloid floor added to plaque to give amyloid PET; Centiloid (unitless)")                            # Table 1 footnote b: 'The typical value for AMFLOOR is fixed to 0'

    cov_apoe4_carrier_logitrbase_plaque <- fixed(0.629); label("Ratio applied to the logit-scale baseline plaque for APOE4 carriers, e^APOE4_CARRIER (unitless)")  # Table 1: APOE4 carrier on baseline amyloid PET (ratio) = 0.629 (RSE 6.36%)
    cov_age_slope_plaque                <- fixed(3.10);  label("Power exponent for age on DESLP, (AGE/73)^e (unitless)")                                       # Table 1: Age on drug effect = 3.10 (RSE 7.82%)

    addSd_pet  <- fixed(5.83);   label("Additive residual error on amyloid PET; Centiloid (unitless)")      # Table 1: residual Additive (SD) = 5.83 (RSE 5.32%)
    propSd_pet <- fixed(0.0989); label("Proportional residual error on amyloid PET (fraction)")   # Table 1: residual Proportional = 9.89 (RSE 6.06%); Appendix B PROP = THETA5 * IPRED, so 0.0989 is the SD fraction

    # ---------------------------------------------------------------- #
    # Layer 3 -- CDR-SB disease progression (Table 2, Appendix B)       #
    # ---------------------------------------------------------------- #
    ir_amyloid       <- 0.205;          label("Maximum amyloid-dependent intrinsic rate of CDR-SB progression (1/year)")      # Table 2: Amyloid-dependent intrinsic rate = 0.205 (RSE 15.2%)
    lshape_richards           <- fixed(log(8.23)); label("Richards-function shape factor SHP (unitless)")                           # Table 2: Shape parameter = 8.23 (Fixed)
    logitrbase_cdrsb <- -1.81;          label("Typical baseline CDR-SB on the logit scale, BASL = 18 * expit(.) (unitless)")   # Table 2: Baseline (logit scale) = -1.81 (RSE 1.02%)
    lprecision_cdrsb             <- log(75.4);      label("Precision of the beta distribution of CDR-SB/18, TAU = alpha + beta (unitless)") # Table 2: Precision = 75.4 (RSE 3.50%)
    lpet_brk         <- log(105);       label("Upper amyloid PET breakpoint above which amyloid-dependent progression is maximal; Centiloid (unitless)")  # Table 2: Upper breakpoint for amyloid effect = 105 CL (RSE 10.8%)
    ir_nonamyloid    <- 0.552;          label("Non-amyloid-dependent intrinsic rate of CDR-SB progression before the MMSE factor (1/year)")  # Table 2: Non-amyloid dependent intrinsic rate = 0.552 (RSE 15.6%)

    cov_dis_ad_mild_logitrbase_cdrsb <- 0.761;  label("Ratio applied to the logit-scale baseline CDR-SB for mild AD vs MCI, e^DIS_AD_MILD (unitless)")  # Table 2: Diagnosis on baseline CDR-SB = 0.761 (RSE 2.27%)
    cov_mmse_logitrbase_cdrsb        <- 0.0487; label("Linear baseline-MMSE effect on the logit baseline CDR-SB, factor 1 + e * (SCORE_MMSE - 26), per MMSE point (unitless)")  # Table 2: Baseline MMSE on baseline CDR-SB = 0.0487 (RSE 8.27%)
    cov_mmse_ir_nonamyloid           <- -0.894; label("Baseline-MMSE effect on the non-amyloid intrinsic rate, factor 1 + e * SCORE_MMSE / 26 (unitless)")  # Table 2: Baseline MMSE on non-amyloid-dependent intrinsic rate = -0.894 (RSE 3.17%)

    # Lecanemab PK IIV, FIXED from Majid 2024 Table 1 (CV% defined there as
    # sqrt(variance) x 100; correlation CL-V1 R = 0.144).
    etalcl + etalvc ~ fixed(c(0.349^2,
                              0.144 * 0.349 * 0.122, 0.122^2))  # Majid 2024 Table 1: IIV CL 34.9 %CV, V1 12.2 %CV, correlation CL ~ V1 R = 0.144
    etalvp ~ fixed(0.946^2)  # Majid 2024 Table 1: IIV V2 94.6 %CV

    # Amyloid PET IIV, FIXED (Table 1). Diagonal: the final model removed the
    # BSL-DESLP covariance (Table S2 'Remove OMEGA32').
    etalogitrbase_plaque ~ fixed(0.773^2)  # Table 1: Baseline on logit scale SD 0.773, additive on the logit
    etaamfloor           ~ fixed(17.3^2)  # Table 1: Amyloid floor SD 17.3 Centiloid, additive
    etalslope_plaque     ~ fixed(log(1 + 0.495^2))  # Table 1: Drug effect 49.5 %CV, defined as sqrt(exp(variance) - 1)

    # CDR-SB IIV (Table 2), additive on the overall intrinsic rate (1/year)
    # and on the logit baseline.
    etair               ~ 0.216^2  # Table 2: Intrinsic rate SD 0.216 (1/year)
    etalogitrbase_cdrsb ~ 0.440^2  # Table 2: Baseline, logit scale SD 0.440
  })

  model({
    hrs_per_year <- 8760   # Appendix B: kout = THETA2 / 8760 (365-day year in hours); the CDR-SB stream's IR/365 per day is the same year
    wt_ref       <- 72     # kg; Majid 2024 and Appendix B normalise weight to 72 kg
    alb_ref      <- 43     # g/L; Majid 2024 normalises albumin to 43 g/L
    age_ref      <- 73     # years; Appendix B DESLP = THETA3 * (AGE/73)^THETA7
    mmse_ref     <- 26     # MMSE units; Appendix B (MMSE - 26) and MMSE/26
    plaque_max   <- 250    # Centiloid; '250 represents the maximum possible amyloid plaque'
    cdrsb_max    <- 18     # SMAX, maximum CDR-SB score

    # --- Layer 1: individual lecanemab PK
    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl * (ALB / alb_ref)^cov_alb_cl *
      cov_sexf_cl^SEXF * cov_ada_pos_cl^ADA_POS
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc * cov_sexf_vc^SEXF *
      cov_race_japanese_vc^RACE_JAPANESE
    vp <- exp(lvp + etalvp) * cov_race_japanese_vp^RACE_JAPANESE
    q  <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # --- Layer 2: amyloid plaque turnover and amyloid PET
    # BSL = 250 * exp(phi) / (1 + exp(phi)); phi = THETA1 * THETA6^APOE + ETA1
    phi_plaque   <- logitrbase_plaque * cov_apoe4_carrier_logitrbase_plaque^APOE4_CARRIER + etalogitrbase_plaque
    rbase_plaque <- plaque_max * expit(phi_plaque)
    kout_plaque  <- exp(lkout_plaque) / hrs_per_year
    kin_plaque   <- rbase_plaque * kout_plaque
    slope_plaque <- exp(lslope_plaque + etalslope_plaque) * (AGE / age_ref)^cov_age_slope_plaque

    d/dt(plaque) <- kin_plaque - kout_plaque * (1 + slope_plaque * Cc) * plaque
    plaque(0)    <- rbase_plaque

    # Amyloid PET = A3 + AMFLOOR (individual prediction)
    pet <- plaque + amfloor + etaamfloor

    # --- Layer 3: CDR-SB Richards disease progression
    # Piecewise amyloid term BLAB: 0 at PET <= 0, PET / thetaPET up to the
    # breakpoint, 1 above it (Methods equation and Appendix B).
    pet_brk <- exp(lpet_brk)
    blab <- pet / pet_brk
    if (pet <= 0) blab <- 0
    if (pet > pet_brk) blab <- 1

    # IR (1/year) = THETA1 * BLAB + THETA7 * (1 + THETA9 * MMSE/26) + ETA1
    ir_year <- ir_amyloid * blab +
      ir_nonamyloid * (1 + cov_mmse_ir_nonamyloid * SCORE_MMSE / mmse_ref) + etair
    ir <- ir_year / hrs_per_year

    # logit BASL = THETA3 * THETA5^Diagnosis * (1 + THETA8 * (MMSE - 26)) + ETA2
    logit_bl_cdrsb <- logitrbase_cdrsb * cov_dis_ad_mild_logitrbase_cdrsb^DIS_AD_MILD *
      (1 + cov_mmse_logitrbase_cdrsb * (SCORE_MMSE - mmse_ref)) + etalogitrbase_cdrsb
    rbase_cdrsb <- cdrsb_max * expit(logit_bl_cdrsb)
    shape_richards <- exp(lshape_richards)

    d/dt(cdrsb) <- ir * cdrsb * (1 - (cdrsb / cdrsb_max)^shape_richards)
    cdrsb(0)    <- rbase_cdrsb

    # Beta likelihood of CDR-SB/18 with mean mu = A4/18 and precision TAU
    precision_cdrsb        <- exp(lprecision_cdrsb)
    cdrsb_norm <- cdrsb / cdrsb_max
    alpha_cdrsb <- cdrsb_norm * precision_cdrsb
    beta_cdrsb  <- (1 - cdrsb_norm) * precision_cdrsb

    pet ~ add(addSd_pet) + prop(propSd_pet)
    cdrsb_norm ~ dbeta(alpha_cdrsb, beta_cdrsb)
  })
}
