Zwart_2021_everolimus_model1 <- function() {
  description <- paste(
    "Mechanistic two-compartment population PK model for oral everolimus in",
    "adult renal transplant and oncology patients (Zwart 2021 Model 1, the",
    "ter Heine 2018 model re-estimated on the development dataset). Plasma",
    "kinetics: depot plus four transit compartments (ktr = 5 / MAT) into a",
    "physiological liver compartment (well-stirred extraction, hepatic",
    "plasma flow QH * (1 - haematocrit), fixed unbound fraction 0.27), a",
    "central and a peripheral compartment. Volume and flow parameters,",
    "including intrinsic clearance, are allometrically scaled to fat-free",
    "mass (reference 57.18 kg); liver volume from body surface area and age;",
    "concomitant high-dose prednisolone (>= 20 mg/day) raises intrinsic",
    "clearance 28%; between-occasion variability on MAT. Whole-blood",
    "concentration from saturable plus non-specific erythrocyte binding and",
    "haematocrit, with log-additive residual error on whole blood."
  )
  reference <- paste(
    "Zwart TC, Moes DJAR, van der Boog PJM, van Erp NP, de Fijter JW,",
    "Guchelaar HJ, Keizer RJ, ter Heine R. Model-Informed Precision Dosing",
    "of Everolimus: External Validation in Adult Renal Transplant",
    "Recipients. Clin Pharmacokinet. 2021;60(2):191-203.",
    "doi:10.1007/s40262-020-00925-8"
  )
  vignette <- "Zwart_2021_everolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the Janmahasatian fat-free mass and the DuBois body surface",
        "area that sets the liver volume (ESM 5 NONMEM code for Model 1,",
        "$PK). External-validation cohort mean 76.8 kg (range 44.0 - 111;",
        "Zwart 2021 Table 1)."
      ),
      source_name = "WT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column LENG in cm; converted to m for the fat-free-mass",
        "formula and used in cm in the DuBois body surface area (ESM 5,",
        "Model 1 $PK). External-validation cohort mean 174 cm (range",
        "154 - 198; Table 1)."
      ),
      source_name = "LENG"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the sex-specific Janmahasatian constants (men WHSMAX 42.92,",
        "WHS50 30.93; women 37.99, 35.98). The source column SEX is coded",
        "1 = male, 0 = female (ESM 5, 'IF (SEX.EQ.1) ... ; MEN'), so",
        "SEX = 1 - SEXF."
      ),
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the liver-volume exponent POWER = 1.108 * AGE^-0.022",
        "(ESM 5, Model 1 $PK). External-validation cohort mean 52.2 years",
        "(range 19.6 - 79.0; Table 1)."
      ),
      source_name = "AGE"
    ),
    HCT = list(
      description = "Hematocrit -- packed red-blood-cell volume fraction of whole blood",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied in percent and divided by 100 inside model(), because the",
        "source works in the volume fraction (HT). Time-varying, paired with",
        "each whole-blood observation. Enters the hepatic plasma flow",
        "QHP = QH * (1 - HT) and the whole-blood concentration (Eq. 2).",
        "External-validation cohort mean 36.1% (range 21.3 - 53.7%; Table 1)."
      ),
      source_name = "HT"
    ),
    PRED_DOSE = list(
      description = "Concomitant oral prednisolone daily dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only as the high-dose indicator PRED_DOSE >= 20 mg/day, the",
        "definition of high-dose prednisolone in Zwart 2021 Table 1. The",
        "NONMEM code flags it as study 4 of the development dataset",
        "(FLA4 = STUDY.EQ.4), the study whose patients received high-dose",
        "prednisolone; CLint is multiplied by THETA(6) = 1.28 when the flag",
        "is set."
      ),
      source_name = "STUDY (FLA4 = STUDY.EQ.4)"
    ),
    OCC = list(
      description = "Integer pharmacokinetic occasion index for the between-occasion variability on MAT",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The NONMEM code draws ETA(3) for OCC = 1 and a second eta, ETA(4)",
        "with the same variance, for every OCC >= 2 (IOVMAT = FLA1 * ETA(3)",
        "+ FLA2 * ETA(4); FLA2 = OCC.GE.2). All occasions after the first",
        "therefore share one eta, which this model reproduces with",
        "(OCC >= 2)."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "everolimus", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "everolimus", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "everolimus", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 126L,
    disease_state = paste(
      "Development dataset (ter Heine 2018): rich PK data from 126 adults",
      "treated with everolimus for prophylaxis of renal allograft rejection,",
      "metastatic thyroid cancer or breast cancer. External validation",
      "(Zwart 2021): 173 adult renal transplant recipients at Leiden",
      "University Medical Center, July 2014 - June 2019."
    ),
    age_range = "19.6 - 79.0 years (external-validation cohort, mean 52.2)",
    weight_range = "44.0 - 111 kg (external-validation cohort, mean 76.8)",
    sex_female_pct = 35.8,
    dose_range = "0.5 - 5.0 mg twice daily (external-validation cohort, mean 1.55 mg)",
    regions = "The Netherlands",
    co_medication = paste(
      "External-validation cohort: prednisolone 93.6% (54.3% of these at",
      ">= 20 mg/day), tacrolimus 72.8%."
    ),
    notes = paste(
      "Zwart 2021 Table S1 gives the parameter estimates of Models 1 - 3 on",
      "the original development dataset (n = 126; demographics of that",
      "cohort are reported in ter Heine 2018, packaged as",
      "TerHeine_2018_everolimus). The demographic ranges above are the",
      "173-patient external-validation cohort of Zwart 2021 Table 1, which",
      "contributed 4123 whole-blood concentrations (2933 troughs and short",
      "0 - 6 h curves). NONMEM 7.3, SAEM-IMP."
    )
  )

  ini({
    # Structural parameters: Zwart 2021 ESM Table S1 'Model 1' column, equal
    # to the FIX $THETA block of the ESM 5 NONMEM code for Model 1. All are
    # plasma parameters; flows, CLint and volumes refer to FFM = 57.18 kg.
    lmat <- log(0.458); label("Mean absorption time through depot and 4 transit compartments MAT (h)") # Table S1 MAT 0.458 h (RSE 9%); ESM 5 THETA(1) 0.458
    lclint <- log(347); label("Intrinsic clearance CLint at FFM 57.18 kg (L/h)") # Table S1 CLint 347 L/h (RSE 4%); ESM 5 THETA(2) 347
    lvc <- log(198); label("Central plasma volume V3 at FFM 57.18 kg (L)") # Table S1 VC 198 L (RSE 5%); ESM 5 THETA(3) 198
    lq <- log(86.9); label("Intercompartmental clearance Q at FFM 57.18 kg (L/h)") # Table S1 Q 86.9 L/h (RSE 3%); ESM 5 THETA(4) 86.9
    lvp <- log(583); label("Peripheral plasma volume V4 at FFM 57.18 kg (L)") # Table S1 VP 583 L (RSE 3%); ESM 5 THETA(5) 583
    lq_liver <- fixed(log(90)); label("Hepatic blood flow QH at FFM 57.18 kg (L/h)") # Table S1 QH 90 L/h (FIX); ESM 5 'QH=90*ALLOCL'
    lfu <- fixed(log(0.27)); label("Unbound plasma fraction fu (fraction)") # ESM 5 'FU=0.27*EXP(ETA(5))'
    cov_pred_dose_high_clint <- 0.28; label("Fractional increase in CLint with prednisolone >= 20 mg/day (fraction)") # Table S1 'Increase in CLint due high dose prednisolone' 28% (RSE 8%); ESM 5 THETA(6) 1.28 = 1 + 0.28

    # Erythrocyte binding constants, hardcoded in the ESM 5 code as
    # 'DERIVED MG/L'; converted to ug/L here (x 1000).
    lbmax <- fixed(log(964.25)); label("Maximal specific erythrocyte-bound concentration Bmax (ug/L)") # ESM 5 'BMAX=0.96425 ; DERIVED MG/L'
    kd_rbc <- fixed(91.95); label("Dissociation constant of specific erythrocyte binding Kd (ug/L)") # ESM 5 'KD=0.09195 ; DERIVED MG/L'
    kns <- fixed(0.15336); label("Non-specific erythrocyte binding constant Kns (unitless)") # ESM 5 'KNS=0.15336'; dimensionless in Eq. 1

    # Between-subject variability: ESM 5 $OMEGA variances; Table S1 prints
    # sqrt(omega) as %.
    etalclint ~ 0.114 # ESM 5 $OMEGA 'IIV CLINT' 0.114; Table S1 BSV CLint 33.8%
    etalvc ~ 0.132 # ESM 5 $OMEGA 'IIV V3' 0.132; Table S1 BSV VC 36.3%
    etalfu ~ fixed(0.0009) # ESM 5 $OMEGA 'IIV FU' 0.0009 FIX; Table S1 BSV fu 3% (FIX)

    # Within-subject (between-occasion) variability on MAT: one eta for
    # occasion 1 and one SAME eta shared by every later occasion.
    etaiov_mat_1 ~ 1.06 # ESM 5 $OMEGA BLOCK(1) 'IOV MAT' 1.06; Table S1 WSV MAT 103%
    etaiov_mat_2 ~ fixed(1.06) # ESM 5 $OMEGA BLOCK(1) SAME

    # Residual error: Y = LOG(CBL) + ERR(1), $SIGMA 0.0313 (variance).
    expSd <- 0.17692; label("Additive residual error on log whole-blood concentration; SD (unitless)") # ESM 5 $SIGMA 0.0313 = 0.17692^2; Table S1 residual variability 17.7%
  })

  model({
    hct_frac <- HCT / 100

    # Fat-free mass (Janmahasatian), ESM 5 $PK; SEX = 1 - SEXF.
    whsmax <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ht_m <- HT / 100
    ffm <- whsmax * ht_m^2 * WT / (whs50 * ht_m^2 + WT)
    allo_flow <- (ffm / 57.18)^0.75
    allo_vol <- ffm / 57.18

    # Liver volume from DuBois body surface area (HT in cm) and age, ESM 5 $PK.
    bsa <- 0.007184 * WT^0.425 * HT^0.725
    power_vl <- 1.108 * AGE^(-0.022)
    v_liver <- 0.822 * bsa^power_vl

    # Absorption with between-occasion variability (ESM 5: KA = 5 / MAT).
    iov_mat <- (OCC == 1) * etaiov_mat_1 + (OCC >= 2) * etaiov_mat_2
    mat <- exp(lmat + iov_mat)
    ktr <- 5 / mat

    pred_high <- (PRED_DOSE >= 20)
    fu <- exp(lfu + etalfu)
    q_liver <- exp(lq_liver) * allo_flow
    qhp <- q_liver * (1 - hct_frac)
    clint <- exp(lclint + etalclint) * allo_flow * (1 + cov_pred_dose_high_clint * pred_high)
    vc <- exp(lvc + etalvc) * allo_vol
    q <- exp(lq) * allo_flow
    vp <- exp(lvp) * allo_vol

    # Well-stirred liver (ESM 5 'MASS TRANSPORT').
    eh <- clint * fu / (qhp + clint * fu)
    clh <- eh * qhp
    k20 <- clh / v_liver
    k23 <- qhp * (1 - eh) / v_liver
    k32 <- qhp / vc
    k34 <- q / vc
    k43 <- q / vp

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(liver) <- ktr * transit4 + k32 * central - (k20 + k23) * liver
    d/dt(central) <- k23 * liver - k32 * central - k34 * central + k43 * peripheral1
    d/dt(peripheral1) <- k34 * central - k43 * peripheral1

    # Plasma concentration (mg/L x 1000 = ug/L).
    Cc <- 1000 * central / vc
    # Erythrocyte concentration (Eq. 1) and whole blood at the observed
    # haematocrit (Eq. 2) and normalised to a haematocrit of 0.38 (Eq. 3).
    bmax <- exp(lbmax)
    Crb <- bmax * Cc / (kd_rbc + Cc) + kns * Cc
    Cblood <- hct_frac * Crb + (1 - hct_frac) * Cc
    Cblood_corr <- 0.38 * Crb + (1 - 0.38) * Cc

    Cblood ~ lnorm(expSd)
  })
}
