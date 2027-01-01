Pan_2020_ustekinumab <- function() {
  description <- paste(
    "Population PK-PD model for subcutaneous ustekinumab in adults with",
    "plaque psoriasis, developed on a UK real-world cohort (BSTOP / PSORT-D",
    "within the BADBIR registry); this is the authors' final model, with a",
    "two-class mixture on EC50.",
    "PK: one-compartment disposition with first-order absorption and",
    "elimination, in APPARENT terms (F1 = 1 in the control stream); ka 0.23",
    "/day, CL/F 0.44 L/day and V/F 10.2 L at the reference covariate vector.",
    "Clearance carries allometric weight (exponent 0.75 fixed, 70 kg), power",
    "effects of waist circumference ((WAIST/104)^0.84) and serum creatinine",
    "((CREAT/78)^-0.36), a 13% decrease in biologic-naive patients and a 15%",
    "increase in patients recorded as NOT drinking alcohol (the control",
    "stream makes alcohol use the reference); volume carries allometric",
    "weight with the exponent fixed at 1.",
    "PD: an indirect-response turnover model of the Psoriasis Area and",
    "Severity Index (PASI) in which ustekinumab inhibits lesion formation",
    "through an Imax relationship with Imax fixed at 1, kin = rbase * kout,",
    "baseline PASI 15.8 and kout 0.02 /day. The half-maximal concentration",
    "follows a two-class NONMEM $MIXTURE: 0.07 ug/mL in mixture group 1",
    "(76.2% of patients, mostly full responders) and 1.21 ug/mL in mixture",
    "group 2 (23.8%, mostly non-responders), selected by the covariate",
    "MIX_LOW_EC50 and sharing one random effect.",
    "The PK layer was fit to all 491 patients and the PD layer, sequentially",
    "on the individual PK parameters, to the 348 with baseline PASI >= 10.",
    "The single-population (one EC50) fit of the same PD data is packaged",
    "separately as Pan_2020_ustekinumab_single."
  )
  reference <- paste(
    "Pan S, Tsakok T, Dand N, Lonsdale DO, Loeff FC, Bloem K, de Vries A,",
    "Baudry D, Duckworth M, Mahil S, Pushpa-Rajah A, Russell A, Alsharqi A,",
    "Becher G, Murphy R, Wahie S, Wright A, Griffiths CEM, Reynolds NJ,",
    "Barker J, Warren RB, Burden AD, Rispens T, Standing JF, Smith CH;",
    "BADBIR Study Group, BSTOP Study Group, PSORT Consortium. Using",
    "Real-World Data to Guide Ustekinumab Dosing Strategies for Psoriasis:",
    "A Prospective Pharmacokinetic-Pharmacodynamic Study. Clin Transl Sci.",
    "2020;13(2):400-409. doi:10.1111/cts.12725.",
    "PK parameter values from Table 2; PD parameter values from Table 3",
    "(mixture-model column); structural equations and the covariate model",
    "from the Supplementary Materials (Code S1 for PK, Code S3 for the",
    "mixture PK-PD model).",
    sep = " "
  )
  vignette <- "Pan_2020_ustekinumab"

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on CL/F and V/F normalised to 70 kg with both",
        "exponents fixed a priori (0.75 on CL, 1 on V) (Methods 'Ustekinumab",
        "real-world PKs/PDs'; Table 2 '(fix)'). 70 kg is the allometric",
        "reference, not the cohort median of 91.8 kg (Table 1). 11.4% of the",
        "cohort had no weight recorded; the authors imputed the median.",
        "Weight also sets the label dose: 45 mg below 100 kg, 90 mg above."
      ),
      source_name = "WEIGHT"
    ),
    WAIST = list(
      description = "Waist circumference measured at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F normalised to 104 cm, the cohort median",
        "(Table 1, range 65-161 cm): (WAIST/104)^0.84 (Code S1 CLWAIST block;",
        "Table 2 'coeffwaist on CL' = 0.84). 14.5% of the cohort had no",
        "waist measurement; Code S1 codes those as -99 and sets the CLWAIST",
        "term to 1, which is the same as supplying WAIST = 104. Supply 104",
        "for a missing value; this model has no -99 branch."
      ),
      source_name = "WAIST"
    ),
    CREAT = list(
      description = "Serum creatinine at baseline",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F normalised to 78 umol/L, the cohort median",
        "(Table 1, range 46-403): (CREAT/78)^-0.36 (Code S1 CLCREATININE",
        "block; Table 2 'coeffcreatinine on CL' = -0.36). Higher creatinine",
        "gives lower clearance. 36.3% of the cohort had no creatinine",
        "recorded; Code S1 codes those as -99 and sets the term to 1, the",
        "same as supplying CREAT = 78."
      ),
      source_name = "CREATININE"
    ),
    PRIOR_BIO = list(
      description = "1 = prior biologic exposure, 0 = biologic-naive",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (biologic-naive)",
      notes = paste(
        "The source column is BIO_NAIVE (1 = biologic-naive), the inverse of",
        "the canonical column. Code S1 makes BIO_NAIVE = 0 the reference",
        "('Most common'; 59.1% were biologic-experienced, Table 1 reports",
        "40.9% biologic-naive) and applies (1 + THETA(4)) = 1 - 0.13 = 0.87",
        "when BIO_NAIVE = 1. model() derives bio_naive <- 1 - PRIOR_BIO so the",
        "published coefficient -0.13 (Table 2 'coeffbionaive on CL') is kept",
        "as printed, as in Aguiar_2021_ustekinumab. The model's numerical",
        "reference is therefore PRIOR_BIO = 1 (factor 1), even though the",
        "register's reference category is 0."
      ),
      source_name = "BIO_NAIVE"
    ),
    ALCOHOL_USE = list(
      description = "1 = alcohol consumption recorded, 0 = no alcohol consumption",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no alcohol use)",
      notes = paste(
        "Encoded as the published control stream has it, which disagrees",
        "with the Results prose. Code S1: 'IF(ALCO.EQ.1) CLALCO = 1 ; Most",
        "common' and 'IF(ALCO.EQ.0) CLALCO = (1 + THETA(7))', with THETA(7)",
        "= 0.15 (Table 2 'coeffalcohol on CL'). Table 1 reports 63.3%",
        "drinkers, so ALCO = 1 (drinker) is the modal level and the",
        "reference, and the +15% applies to NON-drinkers. The Results",
        "('waist circumference and alcohol consumption were associated with",
        "increased apparent clearance') read the sign the other way. The",
        "model applies (1 + 0.15 * (1 - ALCOHOL_USE)). The numerical",
        "reference is ALCOHOL_USE = 1 (factor 1), even though the register's",
        "reference category is 0. 3.9% of the cohort had no alcohol status;",
        "Code S1 gives those factor 1, the same as ALCOHOL_USE = 1."
      ),
      source_name = "ALCO"
    ),
    MIX_LOW_EC50 = list(
      description = paste(
        "Latent mixture class on the half-maximal inhibitory concentration:",
        "1 = mixture group 1 (low IC50, more sensitive), 0 = mixture group 2",
        "(high IC50)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (high-IC50 mixture group 2)",
      notes = paste(
        "Not a measured covariate: the class is the NONMEM $MIXTURE",
        "subpopulation (Code S3: 'IF (MIXNUM.EQ.1) THEN C50 = THETA(4) ELSE",
        "C50 = THETA(5)'; '$MIX P(1) = THETA(6)'). Table 3 and Results give",
        "the class proportions as 76.2% (group 1) and 23.8% (group 2), so",
        "P(MIX_LOW_EC50 = 1) = 0.762. No covariate predicted the class. On",
        "the observed 6-month response, group 1 held 68.6% full responders",
        "(PASI75), 24.0% partial responders and 7.4% non-responders; group 2",
        "held 5.4%, 23.2% and 71.4%. For a population simulation draw",
        "MIX_LOW_EC50 ~ Bernoulli(0.762) per subject."
      ),
      source_name = "MIXNUM (NONMEM $MIXTURE subpopulation)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "year",
      type = "continuous",
      notes = "Screened by stepwise covariate modelling (Methods 'Covariate selection and model evaluation'); not retained. Median 45.5 years, range 18.9-81.2 (Table 1). AGE=DROP in the Code S1 $INPUT."
    ),
    SEXF = list(
      description = "1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 65.2% male (Table 1). GENDER=DROP in the Code S1 $INPUT."
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained. Median 30.5, range 18.0-60.2, 13.0% missing (Table 1). BMI=DROP in the Code S1 $INPUT."
    ),
    SMOKE = list(
      description = "Current smoker",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 25.1% smokers, 3.9% missing (Table 1). SMOK=DROP in the Code S1 $INPUT."
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus comorbidity",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 12.6% of the cohort (Table 1). With waist circumference removed from the model, diabetes became significant (about 30% higher CL); it was not kept because waist circumference accounts for it (Results; Discussion). DIAB=DROP in the Code S1 $INPUT."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    pasi = list(
      analyte = "none",
      units = "PASI units (0-72 clinical score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 491L,
    n_studies = 2L,
    age_range = "18.9-81.2 years",
    age_median = "45.5 years",
    weight_range = "48.2-174 kg",
    weight_median = "91.8 kg",
    sex_female_pct = 34.8,
    race_ethnicity = c(White = 85.7, Other = 14.3),
    disease_state = "chronic plaque psoriasis treated with ustekinumab monotherapy",
    dose_range = paste(
      "Ustekinumab 45 mg (body weight up to 100 kg) or 90 mg (above 100 kg)",
      "subcutaneously at weeks 0 and 4, then every 12 weeks; 57.4% received",
      "45 mg and 42.6% received 90 mg. Missing injection dates were filled",
      "assuming full adherence to the label regimen; no patient changed dose",
      "or interval in the first treatment year."
    ),
    regions = "United Kingdom (60 dermatology centres)",
    notes = paste(
      "Baseline demographics from Pan 2020 Table 1. Real-world observational",
      "data from the BSTOP study and its nested PSORT-D study, drawn from",
      "the BADBIR registry, sampled June 2009 to December 2016 during routine",
      "care without regard to time since dose. 797 serum samples (drug level",
      "and anti-drug antibodies) and 1590 PASI measurements in the first",
      "treatment year. Median baseline PASI 12.1 (range 0-39.7); 40.9%",
      "biologic-naive; 63.3% drinkers; median waist 104 cm and creatinine 78",
      "umol/L. Only 16 patients (3.3%) had measurable anti-drug antibodies,",
      "and ADA was not a covariate in the final model. The PK model used all",
      "491 patients (Table 2); the PD model used the 348 with baseline PASI",
      ">= 10 and 1136 PASI measurements (Table 3). A refit of both PD models",
      "to all 491 patients is in Table S1. NONMEM 7.3, FOCE with INTERACTION."
    )
  )

  ini({
    # ================================================================
    # Pharmacokinetics. Final estimates from Pan 2020 Table 2 (n = 491).
    # Code S1 is the PsN stepwise-covariate-model output and prints
    # values within rounding of Table 2 for most parameters, but not all
    # (CLCREATININE1 -0.354595 vs Table 2 -0.36; CLALCO1 0.144836 vs
    # 0.15), so the Table 2 values are used throughout.
    # F1 = 1 in Code S1: CL and V are the apparent CL/F and V/F.
    # ================================================================
    lka <- log(0.23)
    label("First-order absorption rate constant (1/day)")
    # Table 2: ka = 0.23 /day (RSE 16.1%). Code S1 KA = THETA(1).

    lcl <- log(0.44)
    label("Apparent clearance CL/F at the reference covariate vector (L/day)")
    # Table 2: CL/F = 0.44 L/day (RSE 6.7%). Code S1 TVCL = THETA(2).
    # Reference vector: WT 70 kg, WAIST 104 cm, CREAT 78 umol/L,
    # biologic-experienced (PRIOR_BIO = 1), alcohol user (ALCOHOL_USE = 1).

    lvc <- log(10.2)
    label("Apparent volume of distribution V/F at 70 kg (L)")
    # Table 2: V/F = 10.2 L (RSE 8.2%). Code S1 TVV = THETA(3).

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)")
    # Table 2 'coeffweight on CL' = 0.75 (fix); Code S1 TVCL line.

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)")
    # Table 2 'coeffweight on V' = 1 (fix); Code S1 TVV line.

    cov_bionaive_cl <- -0.13
    label("Proportional change in CL/F for biologic-naive patients (fraction)")
    # Table 2 'coeffbionaive on CL' = -0.13 (RSE 34.1%). Code S1
    # THETA(4), CLBIO_NAIVE = (1 + THETA(4)) when BIO_NAIVE = 1.

    cov_creat_cl <- -0.36
    label("Power exponent of serum creatinine on CL/F, CREAT/78 scaling (unitless)")
    # Table 2 'coeffcreatinine on CL' = -0.36 (RSE 35.5%). Code S1
    # THETA(5), CLCREATININE = (CREATININE/78)**THETA(5).

    cov_waist_cl <- 0.84
    label("Power exponent of waist circumference on CL/F, WAIST/104 scaling (unitless)")
    # Table 2 'coeffwaist on CL' = 0.84 (RSE 18.0%). Code S1 THETA(6),
    # CLWAIST = (WAIST/104)**THETA(6).

    cov_alcohol_use_cl <- 0.15
    label("Proportional change in CL/F for patients NOT using alcohol (fraction)")
    # Table 2 'coeffalcohol on CL' = 0.15 (RSE 42.7%). Code S1 THETA(7),
    # CLALCO = (1 + THETA(7)) when ALCO = 0 and 1 when ALCO = 1.

    # PK between-subject variability. Table 2 BSV% is sqrt(omega^2) x 100:
    # Code S1 $OMEGA BLOCK(2) prints 0.200201 / 0.0601176 / 0.132511,
    # i.e. 44.7% / corr 0.369 / 36.4%. omega^2 = (BSV/100)^2 from Table 2.
    etalcl + etalvc ~ c(
      0.199809,
      0.0603674,
      0.133225
    )
    # Table 2 'BSV on CL (%)' = 44.7, 'BSV on V (%)' = 36.5,
    # 'corr CL and V' = 0.37; cov = 0.37 * 0.447 * 0.365.

    propSd <- 0.613
    label("Proportional residual error for serum ustekinumab (fraction)")
    # Table 2 'Proportional error (%)' = 61.3 (RSE 3.2%); Code S1
    # $SIGMA 0.376028, sqrt = 0.613.

    addSd <- 0.007
    label("Additive residual error for serum ustekinumab (ug/mL)")
    # Table 2 'Additive error (SD)' = 0.007 (RSE 13.7%); Code S1
    # $SIGMA 4.44216E-05, sqrt = 0.0067.

    # ================================================================
    # Pharmacodynamics: indirect-response PASI turnover with Imax
    # inhibition of lesion formation and a two-class mixture on IC50.
    # Final estimates from Table 3, mixture-model column (n = 348).
    # Structure from Code S3.
    # ================================================================
    lrbase <- log(15.8)
    label("Baseline PASI score (unitless)")
    # Table 3 mixture 'Baseline PASI' = 15.8 (RSE 4.2%). Code S3
    # BSL = THETA(1)*EXP(ETA(1)), A_0(3) = BSL, KIN = BSL*KOUT.

    lkout <- log(0.02)
    label("First-order rate constant of psoriatic lesion remission (1/day)")
    # Table 3 mixture 'kout (/day)' = 0.02 (RSE 7.3%). Code S3 KOUT.

    limax <- fixed(log(1))
    label("Maximum fractional inhibition of lesion formation (unitless)")
    # Table 3 'Emax' = 1 (fix). Code S3 EMAX = THETA(3), '1 FIX'.

    lic50_mix1 <- log(0.07)
    label("Half-maximal inhibitory concentration, mixture group 1 (ug/mL)")
    # Table 3 mixture 'EC50 Mixture 1' = 0.07 ug/mL (RSE 17.3%). Code S3
    # C50 = THETA(4) when MIXNUM = 1.

    lic50_mix2 <- log(1.21)
    label("Half-maximal inhibitory concentration, mixture group 2 (ug/mL)")
    # Table 3 mixture 'EC50 Mixture 2' = 1.21 ug/mL (RSE 22.2%). Code S3
    # C50 = THETA(5) otherwise.

    # PD between-subject variability, omega^2 = (BSV/100)^2 as for the
    # PK etas. All three are exponential in Code S3; the IC50 eta is
    # shared by both mixture groups (IC50 = C50*EXP(ETA(3))).
    etalrbase ~ 0.171396
    # Table 3 mixture 'BSV on baseline (%)' = 41.4; 0.414^2.

    etalkout ~ 0.447561
    # Table 3 mixture 'BSV on kout (%)' = 66.9; 0.669^2.

    etalic50 ~ 0.182329
    # Table 3 mixture 'BSV on EC50 (%)' = 42.7; 0.427^2.

    addSd_pasi <- 3.3
    label("Additive residual error SD for PASI score (unitless)")
    # Table 3 mixture 'Additive error (SD)' = 3.3 (RSE 1.7%). Code S3
    # $ERROR Y = IPRED + EPS(1), IPRED = A(3).
  })

  model({
    # Individual PK parameters (Code S1 $PK). CLCOV = CLBIO_NAIVE *
    # CLCREATININE * CLWAIST * CLALCO; TVCL = THETA(2)*(WEIGHT/70)^0.75.
    bio_naive <- 1 - PRIOR_BIO
    no_alcohol <- 1 - ALCOHOL_USE

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (1 + cov_bionaive_cl * bio_naive) *
      (CREAT / 78)^cov_creat_cl *
      (WAIST / 104)^cov_waist_cl *
      (1 + cov_alcohol_use_cl * no_alcohol)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    # Individual PD parameters (Code S3 $PK). The mixture class selects
    # the typical IC50; the random effect is shared.
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    imax <- exp(limax)
    ic50 <- exp(
      lic50_mix1 * MIX_LOW_EC50 + lic50_mix2 * (1 - MIX_LOW_EC50) + etalic50
    )
    kin <- rbase * kout

    # Code S3 $MODEL COMP=(DOSE) COMP=(CENTRAL) COMP=(PASI) and $DES.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # Fractional inhibition of lesion formation, DG = EMAX*CONC/(IC50+CONC).
    dg <- imax * Cc / (ic50 + Cc)

    d/dt(pasi) <- kin * (1 - dg) - kout * pasi
    pasi(0) <- rbase

    Cc ~ add(addSd) + prop(propSd)
    pasi ~ add(addSd_pasi)
  })
}
