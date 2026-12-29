Wallenburg_2022_piperacillin_tazobactam <- function() {
  description <- paste(
    "Joint (integral) two-compartment population PK model for piperacillin",
    "and tazobactam in plasma and urine in 39 critically ill adults",
    "(Wallenburg 2022). Each drug has a central and a peripheral",
    "compartment and a urine output compartment that collects the renally",
    "excreted amount. Clearance is the sum of a non-renal arm, allometrically",
    "scaled on Janmahasatian fat-free mass (reference 58.2 kg, exponent 0.75),",
    "and a renal arm proportional to measured 24-h urine creatinine",
    "clearance. Volumes scale linearly and inter-compartmental clearance with",
    "exponent 0.75 on fat-free mass. Between-subject variability on non-renal",
    "clearance, central volume and peripheral volume and inter-occasion",
    "variability on renal clearance are each one random effect shared by",
    "both drugs. Residual error is additive on the log scale, separately for",
    "plasma and urine of each drug. Urine concentration is the urine",
    "compartment amount divided by the collected urine volume.",
    "Piperacillin uses the unsuffixed canonical names; tazobactam carries the",
    "sibling-drug suffix _taz."
  )
  reference <- paste(
    "Wallenburg E, ter Heine R, Schouten JA, Raaijmakers J, ten Oever J,",
    "Kolwijck E, Burger DM, Pickkers P, Frenzel T, Bruggemann RJM.",
    "An integral pharmacokinetic analysis of piperacillin and tazobactam in",
    "plasma and urine in critically ill patients. Clin Pharmacokinet.",
    "2022;61(6):907-918. doi:10.1007/s40262-022-01113-6.",
    "Correction: Clin Pharmacokinet. 2022;61(9):1325-1329.",
    "doi:10.1007/s40262-022-01165-8 (the simulations in the original",
    "Figures 3-5 and Tables 3-4 used double doses; the model estimates are",
    "unaffected)."
  )
  vignette <- "Wallenburg_2022_piperacillin_tazobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    central_taz = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_taz = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "piperacillin", units = "mg", specimen = "urine", verified = TRUE),
    urine_taz = list(analyte = "tazobactam", units = "mg", specimen = "urine", verified = TRUE)
  )

  dosing <- c("central", "central_taz")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only through fat-free mass (Janmahasatian), computed inside",
        "model() exactly as in the supplementary NONMEM control stream",
        "('FFM=(9270*WT)/(6680+(216*BMI))' for males,",
        "'(9270*WT)/(8780+(244*BMI))' for females). Cohort median 80 kg,",
        "range 48-133 (Table 1)."
      ),
      source_name = "WT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only for BMI = WT / (HT/100)^2 inside the fat-free-mass",
        "equation (control stream 'BMI=WT/(HT/100)**2'). Cohort median",
        "176 cm, range 156-198 (Table 1)."
      ),
      source_name = "HT"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Selects the sex-specific Janmahasatian fat-free-mass equation and",
        "has no other effect. The control stream column SEX is coded",
        "1 = male ('IF (SEX.EQ.1) FFM=... ; FAT-FREE MASS IN MALES'), so",
        "SEXF = 1 - SEX. 13 of 39 patients female (Table 1)."
      ),
      source_name = "SEX"
    ),
    CRCL = list(
      description = "Measured 24-h urine creatinine clearance, raw (not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Renal clearance of each drug is proportional to it, through the",
        "origin, with no allometric term (Eq. 1; control stream",
        "'TVCLRPIP=THETA(2)*CREATCL'). Selected over MDRD, CKD-EPI creatinine,",
        "CKD-EPI cystatin C and CKD-EPI creatinine-cystatin C eGFR as giving",
        "the largest OFV drop (70 points). Cohort median 116 mL/min, range",
        "15-377; 19 of 39 patients above 130 mL/min (Table 1). The source",
        "paper's simulations span 10-200 mL/min."
      ),
      source_name = "CREATCL"
    ),
    URINE_VOL_INTERVAL = list(
      description = "Volume of urine collected in the urine collection interval the urine observation belongs to",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Divisor converting the urine compartment amount (mg) to the urine",
        "concentration (mg/L): control stream 'S5=UVOL', 'S6=UVOL',",
        "'CUP=A(5)/UVL'. Stored in mL and divided by 1000 in model(); the",
        "control stream's UVOL is in L, since doses are in mg and",
        "concentrations in mg/L. Only urine observations read it; the",
        "control stream replaces a non-positive value by 1 L, and model()",
        "does the same. Urine was a single 24-h",
        "collection in 12 patients (cohort 24-h urine output median 1735 mL,",
        "range 560-5110, Table 1). The urine compartments must be emptied at",
        "the start of each collection (an evid = 5, amt = 0 replacement",
        "record); the paper does not state how the source data set did this."
      ),
      source_name = "UVOL"
    ),
    OCC = list(
      description = "Sampling occasion index (1, 2)",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl_renal ~ ... | OCC',",
        "not by a model() expression. Nine patients were sampled on two",
        "occasions 24 h apart, the other 30 on one (Results). The control",
        "stream draws ETA(4) for OCC = 1 and ETA(5) for OCC = 2 with",
        "$OMEGA BLOCK(1) SAME."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "In the data set ($INPUT AGE) but not tested: Methods state that only the eGFR equations and 24-h urine creatinine clearance were evaluated as covariates ('No other covariates were evaluated'). Cohort median 60 years, range 23-83 (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "23-83 years (median 60)",
    age_median = "60 years",
    weight_range = "48-133 kg (median 80)",
    weight_median = "80 kg",
    height_range = "156-198 cm (median 176)",
    sex_female_pct = 33.3,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Critically ill adults in an intensive care unit treated with",
      "piperacillin-tazobactam for sepsis due to pneumonia (17), sepsis of",
      "unknown origin (17) or intra-abdominal infection (5). APACHE II",
      "median 17 (5-37); SOFA median 7 (1-13); albumin median 19 g/L",
      "(10-32). Patients on renal replacement therapy or ECMO were excluded."
    ),
    renal_function = paste(
      "24-h urine creatinine clearance median 116 mL/min (range 15-377);",
      "19 of 39 (49%) above 130 mL/min (augmented renal clearance). Serum",
      "creatinine median 70 umol/L (25-336); cystatin C median 1.02 mg/L",
      "(0.44-2.74); 24-h urine output median 1735 mL (560-5110). Table 1."
    ),
    dose_range = paste(
      "Piperacillin-tazobactam 4/0.5 g every 8 h infused over about 30 min",
      "in all patients. Each dose is two records: piperacillin into",
      "central and tazobactam into central_taz."
    ),
    regions = "The Netherlands (Radboudumc, Nijmegen)",
    notes = paste(
      "Prospective observational single-centre study (NCT03738683). Plasma",
      "sampled pre-dose and 15, 30, 60, 120, 180 and 360 min after the",
      "infusion; nine patients sampled on a second occasion 24 h later; 325",
      "plasma samples per drug. 24-h urine collected in 12 patients. Total",
      "concentrations by UPLC-MS/MS. NONMEM 7.4.1, FOCE, log-transformed",
      "data; parameter precision by sampling importance resampling. The",
      "model predicts TOTAL concentrations; the source paper converts its",
      "unbound targets assuming 30% protein binding for both drugs."
    )
  )

  ini({
    # Structural parameters: Table 2 'Final model' column, identical to the
    # supplementary control stream $THETA. Flows and volumes refer to a
    # fat-free mass of 58.2 kg (a 1.80 m, 70 kg male; Methods).
    lcl_nonrenal <- log(4.11); label("Piperacillin non-renal clearance at FFM 58.2 kg (L/h)") # Table 2 'theta CLnon-renal' 4.11 (95% CI 3.04-5.40); $THETA(1)
    cov_crcl_cl_renal <- 0.0613; label("Piperacillin renal clearance per unit of 24-h urine creatinine clearance (L/h/(mL/min))") # Table 2 'theta factor CLrenal' 0.0613 (0.0541-0.0697); $THETA(2); 7.11 L/h at 116 mL/min
    lvc <- log(29.7); label("Piperacillin central volume V1 at FFM 58.2 kg (L)") # Table 2 V1 29.7 (25.7-31.4); $THETA(3)
    lvp <- log(4.26); label("Piperacillin peripheral volume V2 at FFM 58.2 kg (L)") # Table 2 V2 4.26 (2.22-7.63); $THETA(4)
    lq <- log(3.27); label("Piperacillin inter-compartmental clearance Q at FFM 58.2 kg (L/h)") # Table 2 Q 3.27 (2.41-4.19); $THETA(5)

    lcl_nonrenal_taz <- log(2.49); label("Tazobactam non-renal clearance at FFM 58.2 kg (L/h)") # Table 2 'theta CLnon-renal' 2.49 (1.75-3.32); $THETA(6)
    cov_crcl_cl_renal_taz <- 0.0674; label("Tazobactam renal clearance per unit of 24-h urine creatinine clearance (L/h/(mL/min))") # Table 2 'theta factor CLrenal' 0.0674 (0.0631-0.0723); $THETA(7); 7.82 L/h at 116 mL/min
    lvc_taz <- log(30.3); label("Tazobactam central volume V1 at FFM 58.2 kg (L)") # Table 2 V1 30.3 (26.4-34.5); $THETA(8)
    lvp_taz <- log(4.56); label("Tazobactam peripheral volume V2 at FFM 58.2 kg (L)") # Table 2 V2 4.56 (2.35-8.30); $THETA(9)
    lq_taz <- log(3.44); label("Tazobactam inter-compartmental clearance Q at FFM 58.2 kg (L/h)") # Table 2 Q 3.44 (2.45-4.64); $THETA(10)

    # Allometric exponents fixed a priori (Methods: 'allometric exponents of
    # 0.75 and 1'); control stream ALLOCL=(FFM/58.2)**0.75 on CL non-renal
    # and Q, ALLOV=(FFM/58.2) on V1 and V2. The renal arm is not scaled.
    cov_ffm_cl <- fixed(0.75); label("Allometric FFM exponent on non-renal clearance (unitless)") # Methods; control stream ALLOCL
    cov_ffm_q <- fixed(0.75); label("Allometric FFM exponent on inter-compartmental clearance (unitless)") # Methods; control stream TVQPIP=THETA(5)*ALLOCL
    cov_ffm_vc <- fixed(1); label("Allometric FFM exponent on central and peripheral volumes (unitless)") # Methods; control stream ALLOV

    # Between-subject variability, one eta per parameter shared by both
    # drugs (control stream: ETA(1) on CLPIP and CLTAZ, ETA(2) on V1PIP and
    # V1TAZ, ETA(3) on V2PIP and V2TAZ). Variances are the control stream
    # $OMEGA; Table 2 reports them as sqrt(exp(omega^2) - 1).
    etalcl_nonrenal ~ 0.651 # $OMEGA 0.651; Table 2 IIV CLnon-renal 95.8% = sqrt(exp(0.651)-1)
    etalvc ~ 0.177 # $OMEGA 0.177; Table 2 IIV V1 44.0% = sqrt(exp(0.177)-1)
    etalvp ~ 2.51 # $OMEGA 2.51; Table 2 IIV V2 336% = sqrt(exp(2.51)-1)

    # Inter-occasion variability on renal clearance, shared by both drugs
    # (control stream IOV=ETA(4)/ETA(5) by OCC, $OMEGA BLOCK(1) 0.0946 and
    # BLOCK(1) SAME; CLRTAZ inherits CLRPIP's IOV).
    etaiov_lcl_renal ~ 0.0946 | OCC # $OMEGA BLOCK(1) 0.0946; Table 2 IOV CLrenal 31.5% = sqrt(exp(0.0946)-1)

    # Residual error: additive on log-transformed concentrations (control
    # stream Y=LOG(IPRED)+ERR(n)), i.e. lnorm(); SD = sqrt($SIGMA).
    expSd <- 0.274773; label("Log-scale residual SD, piperacillin plasma (unitless)") # $SIGMA 0.0755 -> sqrt = 0.2748; Table 2 'Central piperacillin' 28.0% = sqrt(exp(0.0755)-1)
    expSd_taz <- 0.250200; label("Log-scale residual SD, tazobactam plasma (unitless)") # $SIGMA 0.0626 -> sqrt = 0.2502; Table 2 'Central tazobactam' 25.4%
    expSd_Curine <- 0.064498; label("Log-scale residual SD, piperacillin urine (unitless)") # $SIGMA 0.00416 -> sqrt = 0.0645; Table 2 'Urine piperacillin' 6.46%
    expSd_Curine_taz <- 0.141067; label("Log-scale residual SD, tazobactam urine (unitless)") # $SIGMA 0.0199 -> sqrt = 0.1411; Table 2 'Urine tazobactam' 14.2%
  })

  model({
    # Janmahasatian fat-free mass (control stream $PK).
    bmi <- WT / (HT / 100)^2
    ffm_male <- 9270 * WT / (6680 + 216 * bmi)
    ffm_female <- 9270 * WT / (8780 + 244 * bmi)
    ffm <- SEXF * ffm_female + (1 - SEXF) * ffm_male
    allom_cl <- (ffm / 58.2)^cov_ffm_cl
    allom_q <- (ffm / 58.2)^cov_ffm_q
    allom_v <- (ffm / 58.2)^cov_ffm_vc

    # Renal clearance is linear in measured creatinine clearance (Eq. 1) and
    # carries the occasion-level random effect. Eq. 2 writes tazobactam
    # renal clearance as piperacillin renal clearance times a ratio; with the
    # shared IOV that is the same as its own slope times CRCL, and the ratio
    # is 0.0674 / 0.0613 = 1.0995 (Table 2: 7.82 versus 7.11 L/h at
    # 116 mL/min).
    cl_renal <- cov_crcl_cl_renal * CRCL * exp(etaiov_lcl_renal)
    cl_renal_taz <- cov_crcl_cl_renal_taz * CRCL * exp(etaiov_lcl_renal)

    cl_nonren <- exp(lcl_nonrenal + etalcl_nonrenal) * allom_cl
    vc <- exp(lvc + etalvc) * allom_v
    vp <- exp(lvp + etalvp) * allom_v
    q <- exp(lq) * allom_q

    cl_nonren_taz <- exp(lcl_nonrenal_taz + etalcl_nonrenal) * allom_cl
    vc_taz <- exp(lvc_taz + etalvc) * allom_v
    vp_taz <- exp(lvp_taz + etalvp) * allom_v
    q_taz <- exp(lq_taz) * allom_q

    cl <- cl_nonren + cl_renal
    cl_taz <- cl_nonren_taz + cl_renal_taz

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_taz <- cl_taz / vc_taz
    k12_taz <- q_taz / vc_taz
    k21_taz <- q_taz / vp_taz

    # Control stream $DES (compartments 1-6 = central, peripheral1,
    # central_taz, peripheral1_taz, urine, urine_taz). The urine states
    # accumulate the renally excreted amount (k15 * A1 and k36 * A3).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_taz) <- -(kel_taz + k12_taz) * central_taz + k21_taz * peripheral1_taz
    d/dt(peripheral1_taz) <- k12_taz * central_taz - k21_taz * peripheral1_taz
    d/dt(urine) <- cl_renal / vc * central
    d/dt(urine_taz) <- cl_renal_taz / vc_taz * central_taz

    Cc <- central / vc
    Cc_taz <- central_taz / vc_taz
    # Control stream: 'UVL=UVOL; IF(UVL<=0.0) UVL=1.0' (1 L).
    urine_volume <- URINE_VOL_INTERVAL / 1000
    if (urine_volume <= 0) urine_volume <- 1
    Curine <- urine / urine_volume
    Curine_taz <- urine_taz / urine_volume

    Cc ~ lnorm(expSd)
    Cc_taz ~ lnorm(expSd_taz)
    Curine ~ lnorm(expSd_Curine)
    Curine_taz ~ lnorm(expSd_Curine_taz)
  })
}
