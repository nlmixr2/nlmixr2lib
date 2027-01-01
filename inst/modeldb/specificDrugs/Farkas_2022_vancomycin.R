Farkas_2022_vancomycin <- function() {
  description <- paste(
    "Two-compartment maternal-fetal population PK model for intrapartum",
    "intravenous vancomycin (group B streptococcus prophylaxis), fitted with",
    "Pmetrics NPAG to maternal serum and umbilical cord blood concentrations",
    "taken at delivery, with first-order transfer between the maternal and",
    "fetal compartments switched off at birth. After birth the fetal",
    "compartment becomes the newborn and is eliminated with the Frymoyer 2014",
    "neonatal clearance (weight, gestational age and serum creatinine) over",
    "the fitted fetal volume, as in the authors' simulation framework",
    "(Farkas 2022)."
  )
  reference <- paste(
    "Farkas A, Yassin A. Sorting Out the Risks and Benefits of the #797",
    "Recommended Intrapartum Vancomycin Dosing Approach.",
    "Antibiotics (Basel). 2023;12(1):32 (published online 25 December 2022).",
    "doi:10.3390/antibiotics12010032.",
    "Data re-analysed from Towers CV, Weitz B. Transplacental passage of",
    "vancomycin. J Matern Fetal Neonatal Med. 2018;31:1021-1024",
    "(doi:10.1080/14767058.2017.1306049). Post-birth neonatal clearance from",
    "Frymoyer A et al. Antimicrob Agents Chemother. 2014;58:6454-6461",
    "(doi:10.1128/AAC.03620-14), as printed in Farkas 2022 Figure 2; see also",
    "modellib('Stockmann_2015_vancomycin')."
  )
  vignette <- "Farkas_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The fetal compartment is the fetus before birth and the newborn after
  # it (Farkas 2022 Figure 2: X2, 'neonatal compartment' in Methods 4.2).
  # Same compartment name as Fauchet_2015_lopinavir_placental.R.
  paper_specific_compartments <- c("fetal")

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    # X(2) of the supplementary Pmetrics file model2.txt. Amount in mg: the
    # authors read it as the drug amount in the neonate at birth (supplement
    # r_code.R divides it by the birth weight to get mg/kg, and by the fetal
    # volume VCf to get the neonatal concentration after birth).
    fetal = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    LABOR_POSTPARTUM = list(
      description = paste(
        "Time-varying indicator that delivery has occurred (1 = after birth,",
        "0 = intrapartum, before birth)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intrapartum, before delivery)",
      notes = paste(
        "Encodes the Pmetrics control R2 of model2.txt as R2 = 1 -",
        "LABOR_POSTPARTUM. Methods 4.2: 'R2 is the control for transfer",
        "between maternal and fetal compartments constrained to 1 (before",
        "delivery) or 0 (after delivery)'. While 0, drug exchanges between",
        "mother and fetus; once 1, the exchange stops and the fetal",
        "compartment (now the newborn) is cleared by the neonatal clearance.",
        "Every fitted observation was taken at delivery, so the fit itself",
        "only used the intrapartum branch. Set it to 0 throughout to",
        "reproduce the authors' Pmetrics simulations, which kept the",
        "exchange on for the whole 48 h course."
      ),
      source_name = "R2"
    ),
    WT_BIRTH = list(
      description = "Birth weight of the newborn",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only after birth, allometrically on the neonatal clearance as",
        "(WT_BIRTH / 2.9)^0.75 (Figure 2, Frymoyer equation 'BW'). Held",
        "constant over the first 48 h of life, as in the supplement r_code.R",
        "(average birth weights 2.029-3.486 kg for GA 33-40 weeks)."
      ),
      source_name = "BW"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only after birth, as the postmenstrual age of the neonatal",
        "maturation term 1 / (1 + (PMA / 34.8)^-4.53) (Figure 2). The",
        "supplement r_code.R sets PMA = 0/7 + GA, i.e. postnatal age is",
        "neglected over the first 48 h of life; the same is done here."
      ),
      source_name = "PMA"
    ),
    CREAT = list(
      description = "Serum creatinine of the NEWBORN (not the mother)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only after birth, in the neonatal clearance as",
        "(1 / CREAT)^0.267 (Figure 2, 'CREAT: newborn creatinine'); not",
        "normalised, so the factor is 1 at 1 mg/dL. The supplement r_code.R",
        "uses literature means 80/88.4 = 0.905 mg/dL for GA 33-37 weeks and",
        "77/88.4 = 0.871 mg/dL for GA 38 weeks or more. Maternal creatinine",
        "was not a covariate."
      ),
      source_name = "CREAT"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Maternal body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested on the maternal parameters and not retained (Results: 'The",
        "analysis failed to select for maternal body weight as covariate to",
        "be included in the final model'; Methods 4.2 'Tested covariates",
        "included maternal body weight')."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = paste(
      "Pre-term and full-term mothers entering labour with a high risk of",
      "penicillin anaphylaxis and a group B streptococcus culture resistant",
      "to clindamycin/erythromycin or of unknown susceptibility, and their",
      "newborns (30 mother-newborn pairs)."
    ),
    dose_range = paste(
      "Vancomycin 20 mg/kg IV (maximum 2000 mg per dose) every 8 h until",
      "delivery (ACOG Committee Opinion 797 regimen)."
    ),
    regions = "United States",
    notes = paste(
      "Data are the published concentrations of Towers 2018: one maternal",
      "serum and one umbilical cord blood sample per pair, collected at",
      "delivery. Demographics are given in Towers 2018, not in Farkas 2022,",
      "which states only that they 'have been published elsewhere'."
    )
  )

  ini({
    # Structural parameters: Farkas 2022 Table 1 ('Pharmacokinetic parameter
    # estimates', Median (%CV) of the NPAG population distribution). The
    # supplement model2.txt names them VCm, VCf, Clm, Kmf, Kfm.
    lcl <- log(4.78); label("Maternal clearance CL (L/h)") # Table 1 'CL, maternal (L/h)' 4.78 (43.6)
    lvc <- log(39.66); label("Maternal volume of distribution V (L)") # Table 1 'V, maternal (L)' 39.66 (49.9)
    lv_fetal <- log(2.07); label("Fetal (neonatal) volume of distribution (L)") # Table 1 'V, fetal (L)' 2.07 (39.5)
    lk_central_fetal <- log(0.51); label("Maternal-to-fetal transfer rate constant Kmf (1/h)") # Table 1 'K mf (h-1)' 0.51 (31.7)
    lk_fetal_central <- log(0.36); label("Fetal-to-maternal transfer rate constant Kfm (1/h)") # Table 1 'K fm (h-1)' 0.36 (34.1)

    # Post-birth neonatal clearance, Frymoyer 2014 as printed in Figure 2:
    #   Cl_fet = 0.345 * (BW/2.9)^0.75 * 1/(1 + (PMA/34.8)^-4.53)
    #            * (1/CREAT)^0.267 * exp(ETA)
    # Taken from Frymoyer 2014, not estimated by Farkas 2022, hence fixed().
    lcl_neonate <- fixed(log(0.345)); label("Neonatal clearance at birth weight 2.9 kg, mature PMA and CREAT 1 mg/dL (L/h)") # Figure 2, Frymoyer equation leading coefficient 0.345
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on (WT_BIRTH/2.9) for the neonatal clearance (unitless)") # Figure 2, exponent 0.75
    tmat50 <- fixed(34.8); label("Postmenstrual age at 50% of mature neonatal clearance (week)") # Figure 2, (PMA/34.8)
    pma_hill <- fixed(4.53); label("Hill coefficient of the postmenstrual-age maturation of neonatal clearance (unitless)") # Figure 2, exponent -4.53
    cov_creat_cl <- fixed(0.267); label("Power exponent on (1/CREAT) for the neonatal clearance (unitless)") # Figure 2, exponent 0.267

    # Interindividual variability. Table 1 gives the coefficient of variation
    # of each NPAG (nonparametric) marginal distribution; it is carried here as
    # a log-normal variance omega^2 = log(1 + CV^2), with no correlation (the
    # NPAG covariance matrix is not reported). See the vignette.
    etalcl ~ 0.17403 # Table 1 CL %CV 43.6: log(1 + 0.436^2)
    etalvc ~ 0.22234 # Table 1 V maternal %CV 49.9: log(1 + 0.499^2)
    etalv_fetal ~ 0.14499 # Table 1 V fetal %CV 39.5: log(1 + 0.395^2)
    etalk_central_fetal ~ 0.09575 # Table 1 Kmf %CV 31.7: log(1 + 0.317^2)
    etalk_fetal_central ~ 0.11000 # Table 1 Kfm %CV 34.1: log(1 + 0.341^2)
    # Supplement r_code.R: cliiv <- rnorm(length(vc), 0, 0.216), SD 0.216
    etalcl_neonate ~ fixed(0.046656)

    # Residual error. Pmetrics assay error SD = gamma * (C0 + C1 * Y), with
    # C0, C1 fixed from ERRrun() before the NPAG run (model2.txt #Err block;
    # gamma initial value 1, final value not reported). The negative C1 terms
    # (-0.000863 maternal, -0.00514 fetal) are dropped; see the vignette.
    addSd <- fixed(0.046975); label("Additive residual SD for maternal serum Cc (mg/L)") # model2.txt #Err line 1, C0 = 0.46974999E-01
    addSd_Cfetal <- fixed(0.14394); label("Additive residual SD for cord blood / neonatal serum Cfetal (mg/L)") # model2.txt #Err line 2, C0 = 0.14394176
  })

  model({
    # 1. Switches. R2 of model2.txt: 1 before delivery, 0 after.
    transfer <- 1 - LABOR_POSTPARTUM

    # Neonatal maturation and renal terms of the Frymoyer clearance
    # (Figure 2), PMA taken as GA at birth as in the supplement r_code.R.
    maturation_cl <- 1 / (1 + (GA / tmat50)^(-pma_hill))
    creat_cl <- (1 / CREAT)^cov_creat_cl

    # 2. Individual parameters.
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    v_fetal <- exp(lv_fetal + etalv_fetal)
    k_central_fetal <- exp(lk_central_fetal + etalk_central_fetal)
    k_fetal_central <- exp(lk_fetal_central + etalk_fetal_central)
    cl_neonate <- exp(lcl_neonate + etalcl_neonate) *
      (WT_BIRTH / 2.9)^cov_wt_cl * maturation_cl * creat_cl

    # 3. Micro-constants. The newborn keeps the fetal volume (supplement
    #    r_code.R reuses the Pmetrics VCf as the neonatal volume).
    kel <- cl / vc
    kel_neonate <- cl_neonate / v_fetal

    # 4. ODEs, as fitted in the supplement model2.txt, where the maternal
    #    state X(1) is a CONCENTRATION and the fetal state X(2) an amount:
    #      XP(1) = RATEIV(1)/VCm - K*X(1) - Kmf*X(1)*R2 + Kfm*X(2)*R2
    #      XP(2) = Kmf*X(1)*R2 - Kfm*X(2)*R2
    #    Multiplying the first line by VCm gives the maternal amount
    #    central = VCm * X(1) below; the fetal line is unchanged, so the
    #    fetus gains Kmf * Cc (mg/h) while the mother loses Kmf * central.
    #    Figure 2 prints both states as amounts; the code is what was fitted
    #    and what reproduces the supplement's simulated neonatal amounts.
    Cc <- central / vc
    d/dt(central) <- -kel * central -
      k_central_fetal * central * transfer +
      k_fetal_central * vc * fetal * transfer
    d/dt(fetal) <- (k_central_fetal * Cc - k_fetal_central * fetal) * transfer -
      kel_neonate * fetal * LABOR_POSTPARTUM

    # 6. Observations: Y(1) = X(1), Y(2) = X(2)/VCf. Cfetal is the umbilical
    #    cord blood concentration before birth and the neonatal serum
    #    concentration after it.
    Cfetal <- fetal / v_fetal

    Cc ~ add(addSd)
    Cfetal ~ add(addSd_Cfetal)
  })
}
