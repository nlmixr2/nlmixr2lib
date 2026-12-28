TerAvest_2024_pegcetacoplan <- function() {
  description <- "Population PK/PD simulation model for subcutaneous pegcetacoplan in adults with paroxysmal nocturnal hemoglobinuria (Ter Avest 2024), assembled by the authors from the FDA and EMA approval documents to design a target concentration intervention. Pharmacokinetics are one-compartment with a subcutaneous depot that empties through one transit compartment into the central compartment, both transfers at the same first-order rate ka; clearance and volume scale with body weight by fixed power exponents referenced to 70 kg. Hemoglobin and lactate dehydrogenase (LDH) are direct (no-delay) sigmoidal Emax functions of the concurrent pegcetacoplan concentration, response = baseline * (1 + Emax * C^hill / (EC50^hill + C^hill)). The maximal hemoglobin increase is a power function of the individual baseline hemoglobin times a linear function of creatinine clearance. The LDH baseline, maximal (negative) effect and EC50 switch to separate values in patients already treated with eculizumab at baseline. The complement C3 effect on pegcetacoplan clearance and volume in the manufacturer model is not included."
  reference <- paste(
    "ter Avest M, Langemeijer SMC, Blijlevens NMA, van de Kar NCAJ, ter Heine R.",
    "Development of a target concentration intervention to individualize",
    "paroxysmal nocturnal hemoglobinuria treatment with pegcetacoplan.",
    "Ann Hematol. 2024;103(7):2267-2272. doi:10.1007/s00277-024-05699-8.",
    sep = " "
  )
  vignette <- "TerAvest_2024_pegcetacoplan"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "pegcetacoplan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "pegcetacoplan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pegcetacoplan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline body weight. Power scaling of clearance (exponent 0.536) and central volume (exponent 0.875) referenced to 70 kg, as hard-coded in the supplementary NONMEM $PK block. The simulated cohort was drawn from NHANES adults (median 73.8 kg, IQR 63.6-83.9 kg).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance, in mL/min (NOT body-surface-area normalized).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters the maximal hemoglobin response through the linear trendline CRCLEMAX = 0.0014 * CRCL + 0.8107, which the authors fitted to the FDA review's 5th / 50th / 95th percentile effects (CrCl 50 -> 0.872, 120 -> 1, 221 -> 1.12). The supplementary NONMEM code does not read CRCL from data: it draws it per subject as CRCL = 120 * exp(eta) with an assumed 30% IIV (omega^2 = 0.09). Here it is a covariate column so that a user can supply observed values; the vignette reproduces the authors' draw.",
      source_name = "CRCL (simulated as THETA(6) * EXP(ETA(5)))"
    ),
    CONMED_ECULIZUMAB_BL = list(
      description = "Eculizumab (complement C5 inhibitor) treatment status at baseline: 1 = treated with eculizumab before switching to pegcetacoplan, 0 = eculizumab-naive.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (eculizumab-naive)",
      notes = "Time-fixed per subject. Selects the LDH stratum: the supplementary NONMEM code computes LDH (eculizumab-naive: baseline THETA(9) = 2117 U/L, Emax THETA(10) = -0.908, EC50 THETA(11) = 173 ug/mL) and LDHEC (prior eculizumab: hard-coded baseline 248 U/L, Emax -0.325, EC50 250 ug/mL) side by side, sharing the baseline and EC50 etas and the Hill coefficient. Ter Avest 2024 simulated the two populations as separate scenarios. No other model parameter depends on it.",
      source_name = "(scenario: LDH vs LDHEC)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1171,
    age_range = "adults",
    weight_median = "73.8 kg (IQR 63.6-83.9 kg)",
    height_median = "1.67 m (IQR 1.60-1.75 m)",
    sex_female_pct = 49.8,
    disease_state = "Adults with paroxysmal nocturnal hemoglobinuria, eculizumab-naive or switching from eculizumab",
    dose_range = "Subcutaneous 1080 mg twice weekly (days 1-4-8-11 of every 14 days) and target concentration intervention regimens of 2, 3 or 6 doses of 1080 mg per 14 days",
    notes = "Simulation-only model: no data were fitted by Ter Avest 2024. Parameter values were taken from the FDA approval review (multi-discipline review of Empaveli, PK/PD and covariate effects), the EMA assessment report (Table 3: ka, F1, IIV, residual error) and the EMA SmPC (CL 0.015 L/h, V 3.9 L in PNH). The simulated cohort was 1171 NHANES adults with predicted median (IQR) baseline hemoglobin 8.6 (7.9-9.2) g/dL and baseline LDH 2124 (1682-2682) U/L eculizumab-naive or 249 (197-314) U/L with prior eculizumab (Ter Avest 2024 Methods)."
  )

  ini({
    # -----------------------------------------------------------------
    # PK. Ter Avest 2024 Supplementary Material, NONMEM code ($PK, $THETA).
    lka <- log(0.0394); label("First-order depot-to-transit and transit-to-central rate constant (1/h)") # Supplement $THETA 1 '0.0394 KA PER HOUR TABLE 3 EMA ASSESSMENT REPORT'
    lfdepot <- log(0.766); label("Subcutaneous bioavailability (fraction)") # Supplement $THETA 2 '0.766 F1 SOLUTION FORMULATION TABLE 3 EMA REPORT'
    lcl <- log(0.015); label("Clearance in a 70 kg patient (L/h)") # Supplement $THETA 3 '0.015 CL L/H PNH FROM EMA SPC'; main text Methods 0.015 L/h
    lvc <- log(3.9); label("Volume of distribution in a 70 kg patient (L)") # Supplement $THETA 4 '3.9 L PNH VOLUME FROM EMA SPC'; main text Methods 3.9 L
    cov_wt_cl <- fixed(0.536); label("Body-weight power exponent on clearance (unitless)") # Supplement $PK CL=THETA(3)*((WT/70)**0.536)*EXP(ETA(2)); hard-coded constant
    cov_wt_vc <- fixed(0.875); label("Body-weight power exponent on volume (unitless)") # Supplement $PK V3=THETA(4)*((WT/70)**0.875)*EXP(ETA(3)); hard-coded constant

    # -----------------------------------------------------------------
    # Hemoglobin. Supplement $ERROR 'PD HB STEADY STATE' and $THETA 5-8.
    lrbase_hb <- log(8.59); label("Baseline hemoglobin (g/dL)") # Supplement $THETA 5 '8.59 HBBASE G/DL'
    lemax_hb <- fixed(log(16.129)); label("Scale of the power trendline of baseline hemoglobin on the maximal hemoglobin increase (fraction)") # Supplement HBEMAX=16.129*(HBBASE**(-1.764)); hard-coded trendline fitted to the FDA review (Hb 6.2 -> 0.611, 8.59 -> 0.386, 10.6 -> 0.251)
    cov_rbase_hb_emax_hb <- fixed(-1.764); label("Power exponent of baseline hemoglobin on the maximal hemoglobin increase (unitless)") # Supplement HBEMAX=16.129*(HBBASE**(-1.764)); hard-coded
    emax_hb_int <- fixed(0.8107); label("Intercept of the creatinine-clearance factor on the maximal hemoglobin increase (unitless)") # Supplement CRCLEMAX=(0.0014*CRCL)+0.8107; hard-coded trendline fitted to the FDA review (CrCl 50 -> 0.872, 120 -> 1, 221 -> 1.12)
    cov_crcl_emax_hb <- fixed(0.0014); label("Slope of the creatinine-clearance factor on the maximal hemoglobin increase (1/(mL/min))") # Supplement CRCLEMAX=(0.0014*CRCL)+0.8107; hard-coded
    lec50_hb <- log(272); label("Pegcetacoplan concentration producing half the maximal hemoglobin increase (ug/mL)") # Supplement $THETA 7 '272 EC50 HB'; EC90 = 396 and EC99 = 597 ug/mL in the main text Methods
    hill_hb <- 5.85; label("Hill coefficient of the hemoglobin response (unitless)") # Supplement $THETA 8 '5.85 HILL HB'

    # -----------------------------------------------------------------
    # LDH. Supplement $ERROR 'PD LDH AT STEADY STATE WITHOUT / WITH
    # ECULIZUMAB AT BASELINE' and $THETA 9-12. The eculizumab-naive values
    # are $THETA entries; the prior-eculizumab values are hard-coded.
    lrbase_ldh <- log(2117); label("Baseline LDH, eculizumab-naive (U/L)") # Supplement $THETA 9 '2117 LDH BASELINE IU/L'
    lrbase_ldh_ecu_bl <- fixed(log(248)); label("Baseline LDH, prior eculizumab (U/L)") # Supplement LDHBASEEC=248*EXP(ETA(8)); hard-coded
    emax_ldh <- -0.908; label("Maximal fractional change in LDH, eculizumab-naive (fraction)") # Supplement $THETA 10 '(-10, -0.908) EMAX IN ABSENCE OF ECULIZUMAB AT BASELINE'
    emax_ldh_ecu_bl <- fixed(-0.325); label("Maximal fractional change in LDH, prior eculizumab (fraction)") # Supplement EMAXLDHEC=-0.325; hard-coded
    lec50_ldh <- log(173); label("Pegcetacoplan concentration producing half the maximal LDH change, eculizumab-naive (ug/mL)") # Supplement $THETA 11 '173 EC50 IN MG/L IN ABSENCE OF ECULIZUMAB'
    lec50_ldh_ecu_bl <- fixed(log(250)); label("Pegcetacoplan concentration producing half the maximal LDH change, prior eculizumab (ug/mL)") # Supplement EC50LDHEC=250*EXP(ETA(9)); hard-coded
    hill_ldh <- 3.84; label("Hill coefficient of the LDH response (unitless)") # Supplement $THETA 12 '3.84 HILL LDH'

    # -----------------------------------------------------------------
    # IIV. Supplement $OMEGA (variances of log-normal etas).
    etalka ~ 0.215 # Supplement $OMEGA 1 '0.215 IIV KA'
    etalcl + etalvc ~ c(
      0.0380,
      0.0268, 0.0462
    ) # Supplement $OMEGA BLOCK(2) '0.0380 IIV CL', '0.0268 0.0462 2~3 CORRELATION AND 3 IIV V'
    etalrbase_hb ~ 0.0121 # Supplement $OMEGA 4 '0.0121 IIV HB BASE'
    etalemax_hb ~ 0.210 # Supplement $OMEGA 6 '0.210 IIV EMAX HB'
    etalec50_hb ~ 0.162 # Supplement $OMEGA 7 '0.162 IIV EC50 HB'
    etalrbase_ldh ~ 0.114 # Supplement $OMEGA 8 '0.114 IIV LDH BASE'; shared by both LDH strata
    etalec50_ldh ~ 0.158 # Supplement $OMEGA 9 '0.158 IIV IIV EC 50 LDH'; shared by both LDH strata

    # -----------------------------------------------------------------
    # Residual error.
    propSd <- 0.11314; label("Proportional residual SD on pegcetacoplan concentration (fraction)") # Supplement $SIGMA '0.0128 PROP ERR PNH PHASE 3' (variance); SD = sqrt(0.0128)
    addSd_hb <- 1.00995; label("Additive residual SD on hemoglobin (g/dL)") # Supplement $OMEGA 10 '1.02 ADD ERR HB' (variance); SD = sqrt(1.02)
    expSd_ldh <- 0.34641; label("Log-scale residual SD on LDH (unitless)") # Supplement $OMEGA 11 '0.120 PROP ERR LDH' (variance of an exponential term); SD = sqrt(0.120)
  })
  model({
    # PK: Supplement $MODEL COMP=(SUBCUT), (TRANS), (CENTRAL); ADVAN5 with
    # K12 = K23 = KA and K30 = CL/V3.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    f(depot) <- exp(lfdepot)

    # Plasma pegcetacoplan concentration: mg / L = ug/mL (S3 = V3).
    Cc <- central / vc

    # Hemoglobin (Supplement $ERROR):
    #   HBEMAX   = 16.129 * HBBASE**(-1.764)
    #   CRCLEMAX = 0.0014 * CRCL + 0.8107
    #   EMAXHB   = HBEMAX * CRCLEMAX * EXP(ETA(6))
    #   HB = HBBASE * (1 + EMAXHB * C**HILL / (EC50**HILL + C**HILL))
    rbase_hb <- exp(lrbase_hb + etalrbase_hb)
    emax_hb <- exp(lemax_hb) * rbase_hb^cov_rbase_hb_emax_hb *
      (emax_hb_int + cov_crcl_emax_hb * CRCL) * exp(etalemax_hb)
    ec50_hb <- exp(lec50_hb + etalec50_hb)
    hb <- rbase_hb *
      (1 + emax_hb * Cc^hill_hb / (ec50_hb^hill_hb + Cc^hill_hb))

    # LDH (Supplement $ERROR, LDH and LDHEC): a full switch of baseline,
    # Emax and EC50 on prior eculizumab treatment; the etas and Hill
    # coefficient are shared.
    rbase_ldh <- exp(
      (1 - CONMED_ECULIZUMAB_BL) * lrbase_ldh +
        CONMED_ECULIZUMAB_BL * lrbase_ldh_ecu_bl +
        etalrbase_ldh
    )
    emax_ldh_i <- (1 - CONMED_ECULIZUMAB_BL) * emax_ldh +
      CONMED_ECULIZUMAB_BL * emax_ldh_ecu_bl
    ec50_ldh <- exp(
      (1 - CONMED_ECULIZUMAB_BL) * lec50_ldh +
        CONMED_ECULIZUMAB_BL * lec50_ldh_ecu_bl +
        etalec50_ldh
    )
    ldh <- rbase_ldh *
      (1 + emax_ldh_i * Cc^hill_ldh / (ec50_ldh^hill_ldh + Cc^hill_ldh))

    Cc ~ prop(propSd)
    hb ~ add(addSd_hb)
    ldh ~ lnorm(expSd_ldh)
  })
}
