Ji_2026_ribociclib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ribociclib in adult patients",
    "with hormone receptor-positive, HER2-negative early breast cancer (EBC)",
    "from the phase III NATALEE trial (NCT03701334; 400 mg once daily, 3 weeks",
    "on / 1 week off; Ji 2026). Updates the prior advanced breast cancer",
    "popPK model (Lu 2021; Monolix) by refitting apparent clearance (CL/F),",
    "IIV on CL/F and zero-order absorption duration (Tk0), and additive",
    "residual error to NATALEE sparse PK data while holding absorption lag",
    "time (Tlag = 0.403 h), zero-order duration (Tk0 = 3.4 h), central and",
    "peripheral volumes (V1/F = 250 L, V2/F = 840 L), intercompartmental",
    "clearance (Q/F = 73.5 L/h), dose and body-weight power exponents, and",
    "remaining IIV terms fixed from Lu 2021. Absorption is delayed zero-order",
    "directly into the central compartment (alag + dur, rate = -2 on dosing",
    "records). Nonlinearity is captured by power dose covariates on CL/F,",
    "Q/F, and V2/F (reference 600 mg; CL/F increases from 32.7 L/h at 600 mg",
    "to 38.5 L/h at 400 mg, ~22% higher than in advanced breast cancer).",
    "Body weight enters as power covariates on Q/F and V2/F. Companion",
    "exposure-response model: Ji_2026_ribociclib_QTcF.",
    sep = " "
  )
  reference <- paste(
    "Ji Y, Wang C, Combes FP, Ho YY, Fasching PA, Untch M, Zarate JP,",
    "Crown J. Quantitative Pharmacology Justifying Ribociclib Dose in Early",
    "Breast Cancer. Clin Pharmacokinet. 2026;65(8):1217-1228.",
    "doi:10.1007/s40262-026-01643-3.",
    "Structural model and fixed parameters inherited from Lu Y, Yang S,",
    "Ho YY, Ji Y. Ribociclib population pharmacokinetics and",
    "pharmacokinetic/pharmacodynamic analysis of neutrophils in cancer",
    "patients. J Clin Pharmacol. 2021;61(8):1054-1068.",
    "doi:10.1002/jcph.1856.",
    sep = " "
  )
  vignette <- "Ji_2026_ribociclib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "ribociclib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ribociclib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE = list(
      description = "Administered ribociclib oral dose level for the dosing interval",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F, Q/F, and V2/F: P = TVP * (DOSE / 600)^cov_dose_P",
        "(Ji 2026 Table S2 'Dose effect on CL', 'Dose effect on Q', and",
        "'Dose effect on V2'). Footnote b of Table S2 explicitly anchors CL/F",
        "at 600 mg ('Parameter estimate assuming 600 mg dose'). At 400 mg,",
        "32.7 * (400 / 600)^(-0.404) = 38.52 L/h, matching Table 1 (38.4 L/h).",
        sep = " "
      ),
      source_name = "Dose"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on Q/F and V2/F: P = TVP * (WT / 70)^cov_wt_P",
        "(Ji 2026 Table S2 'Weight effect on Q' = 0.834, 'Weight effect on V2'",
        "= 0.316). The reference weight is not explicitly printed in Ji 2026;",
        "the standard 70 kg reference is used (pooled Table S3 mean 70.9 kg,",
        "median 69.0 kg; matches Samant_2018_ribociclib). Note: Ji 2026",
        "Methods text mentions dose and body weight on CL, Q, and V2, but",
        "Table S2 tabulates weight effects only on Q and V2, and reproducing",
        "Table S2 without a weight effect on CL matches Table 1 Cmax, tmax,",
        "AUC24, Ctrough, and CL/F geo-means and geo-CV% to within ~1%.",
        sep = " "
      ),
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 117L,
    n_studies = 1L,
    age_range = "adult >= 18 years (pooled PK-QTcF Table S3 median 58.0, range 22-96 years)",
    weight_range = "pooled PK-QTcF Table S3 mean 70.9 (SD 15.9), median 69.0, range 34.2-158.8 kg",
    sex_female_pct = 94.5,
    race_ethnicity = c(Non_Asian = 87.0, Asian = 13.0),
    disease_state = "Stage II/III HR+/HER2- early breast cancer (NATALEE, NCT03701334)",
    dose_range = "Ribociclib 400 mg orally once daily on Days 1-21 of each 28-day cycle (3 weeks on / 1 week off) with letrozole 2.5 mg or anastrozole 1 mg daily (plus goserelin 3.6 mg SC q28d in premenopausal women and men)",
    regions = "Multinational (phase III NATALEE trial)",
    notes = paste(
      "Refitted to sparse PK samples from a subset of patients in NATALEE",
      "(safety set N = 2524 on ribociclib + ET; PK-ECG subset N = 117 in",
      "Table S4; observed steady-state Ctrough n = 75 in Table 1). Exact",
      "sample count of the NATALEE sparse PK Analysis Set is not stated",
      "separately; n_subjects records the NATALEE PK-ECG cohort (117), and",
      "age/weight/sex/race summary statistics are from the pooled 8-study",
      "Table S3 demographics (NATALEE-specific baseline demographics are",
      "not tabulated separately). Estimated in Monolix Suite Version 2021R2.",
      "LC-MS/MS assay LLOQ = 1.00 ng/mL.",
      sep = " "
    )
  )

  ini({
    # Structural parameters (reference: DOSE = 600 mg, WT = 70 kg).
    # Table S2 footnote a: parameters without RSE were fixed to the values
    # estimated in the advanced breast cancer popPK model (Lu 2021 [18]).
    ltlag <- fixed(log(0.403)) ; label("Absorption lag time Tlag, from Lu 2021 (h)")                       # Table S2 'Tlag (h)' = 0.403 (no RSE; fixed from [18])
    ld1   <- fixed(log(3.4))   ; label("Duration of zero-order absorption Tk0, from Lu 2021 (h)")          # Table S2 'Tk0 (h)' = 3.4 (no RSE; fixed from [18])
    lcl   <- log(32.7)         ; label("Apparent clearance CL/F at 600 mg dose (L/h)")                     # Table S2 'CL (L/h)' = 32.7 (RSE 5.75%; footnote b: assuming 600 mg dose)
    lvc   <- fixed(log(250))   ; label("Apparent central volume V1/F, from Lu 2021 (L)")                   # Table S2 'V1 (L)' = 250 (no RSE; fixed from [18])
    lq    <- fixed(log(73.5))  ; label("Apparent intercompartmental clearance Q/F, from Lu 2021 (L/h)")    # Table S2 'Q (L/h)' = 73.5 (no RSE; fixed from [18])
    lvp   <- fixed(log(840))   ; label("Apparent peripheral volume V2/F, from Lu 2021 (L)")                # Table S2 'V2 (L)' = 840 (no RSE; fixed from [18])

    # Body-weight power exponents (reference 70 kg; fixed from Lu 2021 [18])
    cov_wt_q  <- fixed(0.834)    ; label("Body-weight power exponent on Q/F, from Lu 2021 (unitless)")       # Table S2 'Weight effect on Q' = 0.834 (no RSE; fixed from [18])
    cov_wt_vp <- fixed(0.316)    ; label("Body-weight power exponent on V2/F, from Lu 2021 (unitless)")      # Table S2 'Weight effect on V2' = 0.316 (no RSE; fixed from [18])

    # Dose power exponents (reference 600 mg; fixed from Lu 2021 [18])
    cov_dose_cl <- fixed(-0.404) ; label("Dose power exponent on CL/F, from Lu 2021 (unitless)")             # Table S2 'Dose effect on CL' = -0.404 (no RSE; fixed from [18])
    cov_dose_q  <- fixed(-0.59)  ; label("Dose power exponent on Q/F, from Lu 2021 (unitless)")              # Table S2 'Dose effect on Q' = -0.59 (no RSE; fixed from [18])
    cov_dose_vp <- fixed(-0.438) ; label("Dose power exponent on V2/F, from Lu 2021 (unitless)")             # Table S2 'Dose effect on V2' = -0.438 (no RSE; fixed from [18])

    # Inter-individual variability: Table S2 reports Monolix random-effect SDs
    # (omega) and correlations (corr); converted to variances (omega^2) and
    # covariances (corr * omega_i * omega_j).
    # Estimated: omega_Tk0 = 0.279 (RSE 33.2%), omega_CL = 0.397 (RSE 11.5%).
    # Fixed from [18]: omega_V1 = 0.853, omega_Q = 0.513, omega_V2 = 0.501,
    # corr(Q, CL) = 0.436, corr(V2, CL) = 0.814, corr(V2, Q) = 0.724.
    etald1 ~ 0.077841                               # Table S2 omega_Tk0 = 0.279 (RSE 33.2%); var = 0.279^2
    etalvc ~ fixed(0.727609)                        # Table S2 omega_V1 = 0.853 (from Lu 2021 [18]); var = 0.853^2
    etalcl + etalq + etalvp ~ c(
      0.157609,                                     # Table S2 omega_CL = 0.397 (RSE 11.5%); var = 0.397^2
      fixed(0.0887962), fixed(0.263169),            # cov(Q,CL) = 0.436*0.513*0.397; var(Q) = 0.513^2 (from Lu 2021 [18])
      fixed(0.1619022), fixed(0.1860774), fixed(0.251001) # cov(V2,CL) = 0.814*0.501*0.397; cov(V2,Q) = 0.724*0.501*0.513; var(V2) = 0.501^2 (from Lu 2021 [18])
    )

    # Residual error: Monolix constant (additive) error parameter a = 148 ng/mL
    addSd <- 148               ; label("Additive residual error standard deviation (ng/mL)")               # Table S2 'Residual error a' = 148 (RSE 6.52%)
  })

  model({
    tlag <- exp(ltlag)
    d1   <- exp(ld1 + etald1)

    cl <- exp(lcl + etalcl) * (DOSE / 600)^cov_dose_cl
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)  * (DOSE / 600)^cov_dose_q  * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (DOSE / 600)^cov_dose_vp * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Delayed zero-order oral input directly into central (Monolix Tlag + Tk0).
    # Dosing records must supply rate = -2 so rxode2 uses dur(central).
    alag(central) <- tlag
    dur(central)  <- d1

    # central in mg, vc in L -> mg/L (= ug/mL); multiply by 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
