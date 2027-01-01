Xu_2012_rivaroxaban <- function() {
  description <- "Population PK/PT model for oral rivaroxaban in patients with acute coronary syndrome (Xu 2012; 2,290 patients with PK and a 1,347-patient subgroup with time-matched prothrombin time from the phase II ATLAS ACS-TIMI 46 trial). One-compartment disposition with first-order absorption and first-order elimination (CL/F, V/F, ka), a three-level step on relative bioavailability by administered dose, age and serum creatinine on CL/F and lean body mass and age on V/F, interindividual variability on CL/F, V/F and ka plus interoccasion variability on CL/F. Prothrombin time (PT) follows the close-to-linear intercept model with a concentration-dependent declining exponent, PT = Base + Slope * Cc^((1 - powdec * Cc) * exp(etapow)), with creatinine clearance on the baseline and on the declining exponent."
  reference <- paste(
    "Xu XS, Moore K, Burton P, Stuyckens K, Mueck W, Rossenu S, Plotnikov A,",
    "Gibson M, Vermeulen A. Population pharmacokinetics and pharmacodynamics",
    "of rivaroxaban in patients with acute coronary syndromes.",
    "Br J Clin Pharmacol. 2012;74(1):86-97.",
    "doi:10.1111/j.1365-2125.2012.04181.x"
  )
  vignette <- "Xu_2012_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # What each ODE state holds, in what amount units, in what biological matrix.
  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  # IIV on the PT declining exponent is declared paper-specific: the exponent
  # 1 - powdec * Cc is a derived structural expression, so its exponential IIV
  # etapow has no own fixed-effect counterpart. Xu 2012 Results p. 89 places the
  # 6.61% CV in 'the exponent on Cp', which this encoding reproduces against the
  # Figure 3 PK-PT visual predictive check (see vignette Errata).
  paper_specific_etas <- c("etapow")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F as a linear centred term 1 - 0.0112 * (AGE - 57) and V/F",
        "as 1 - 0.00707 * (AGE - 57), both centred at the Table 1 median of 57",
        "years. Table 2 reports the CL/F coefficient as -0.0112 (year^-1); the",
        "Table 2 footnote prints it as -0.00112, a typographical dropped digit",
        "contradicted by the Table value and by the Results text ('CL/F ...",
        "decreased 1.1% ... as age increased by 1 year')."
      ),
      source_name = "AGE"
    ),
    CREAT = list(
      description = "Serum creatinine at baseline",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Renal-function covariate on CL/F as the linear centred term",
        "1 - 0.151 * (CREAT - 0.95), centred at the Table 1 median of 0.95",
        "mg/dL. Xu 2012 used age and serum creatinine separately on CL/F in",
        "preference to a single creatinine clearance (the separate form reduced",
        "the objective function by 48 points)."
      ),
      source_name = "SCR"
    ),
    LBM = list(
      description = "Lean body mass at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters V/F as the linear centred term 1 + 0.00833 * (LBM - 60.7),",
        "centred at the Table 1 median of 60.7 kg."
      ),
      source_name = "LBM"
    ),
    CRCL = list(
      description = "Creatinine clearance estimated with the Cockcroft-Gault equation (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min (Table 1 footnote:",
        "'Estimated with the [Cockcroft-Gault] formula'), NOT BSA-normalized.",
        "Used only in the PK-PT model, as a linear percent-per-(mL/min) effect",
        "on the PT baseline (-0.030 %/(mL/min)) and on the PT declining exponent",
        "(+2.33 %/(mL/min)), both centred at the ACS typical-subject value of",
        "96.9 mL/min (Table 1 median; Table 6 rounds it to 97). The PK layer",
        "uses age and serum creatinine instead of creatinine clearance."
      ),
      source_name = "CRCL"
    ),
    OCC = list(
      description = "Occasion index for interoccasion variability on CL/F",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Occasions were defined by visits: day 1, day 30 and day 180 (Methods,",
        "'For estimating IOV, occasions were defined by visits'). Code the three",
        "visits as OCC = 1, 2, 3; the same interoccasion variance applies to",
        "each. For a single-occasion simulation set OCC = 1 throughout."
      ),
      source_name = "OCC"
    ),
    DOSE_RIVAROXABAN_MG = list(
      description = "Administered rivaroxaban dose per administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The dose of a single administration (not the daily total), supplied as",
        "a data column so the three-level step on relative bioavailability can",
        "be evaluated inside model(): F = 1 at the 2.5 mg reference dose,",
        "0.851 for doses above 2.5 and at most 10 mg, and 0.705 for doses above",
        "10 mg (Table 2; Results, '15% for doses <= 10 mg and 29% for doses",
        "above 10 mg, relative to a 2.5 mg dose'). Set it equal to amt on each",
        "dose record."
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2290,
    n_studies = 1,
    age_range = "24-87 years (median 57)",
    weight_range = "36-181 kg (median 84); lean body mass 30.4-90.4 kg (median 60.7)",
    sex_female_pct = 22,
    race_ethnicity = "White 95.8%, Asian 1.7%, Black 0.8%, other 1.7%",
    disease_state = "acute coronary syndrome (STEMI, NSTEMI or unstable angina); phase II ATLAS ACS-TIMI 46, on standard-of-care acetylsalicylic acid with or without a thienopyridine",
    dose_range = "2.5-10 mg twice daily or 5-20 mg once daily (2.5-20 mg per administration); 5, 10, 15 or 20 mg total daily dose",
    regions = "international multicentre (NCT00402597)",
    notes = paste(
      "Serum creatinine median 0.95 mg/dL (range 0.49-3.17); creatinine",
      "clearance (Cockcroft-Gault) median 96.9 mL/min (range 22.4-298). The",
      "PK-PT subgroup had 1,347 patients with 6,644 prothrombin-time",
      "observations matched to PK samples. Plasma rivaroxaban was measured by",
      "LC-MS/MS (LLOQ 0.5 ng/mL); PT with STA Neoplastin CI Plus rabbit-brain",
      "thromboplastin, reported in seconds. Estimation in NONMEM VI, FOCE",
      "without interaction, log-transformed concentrations."
    )
  )

  paper_specific_parameters <- c("lpowdec")

  ini({
    # One-compartment oral PK, typical values for a 57-year-old patient with
    # SCR 0.95 mg/dL, LBM 60.7 kg at the 2.5 mg reference dose (Table 2).
    lka <- log(1.24)
    label("Typical first-order absorption rate constant (1/h)") # Table 2: KA 1.24 1/h (%SE 3.28)
    lcl <- log(6.48)
    label("Typical apparent clearance CL/F (L/h)") # Table 2: CL/F 6.48 L/h (%SE 2.21)
    lvc <- log(57.9)
    label("Typical apparent central volume V/F (L)") # Table 2: V2/F 57.9 L (%SE 1.16)

    # Three-level step on relative bioavailability by administered dose, with
    # the 2.5 mg dose as the reference (F = 1). Named as dose-band strata of the
    # bare registered fdepot parameter.
    fdepot_le10mg <- 0.851
    label("Relative bioavailability for a dose above 2.5 mg and at most 10 mg, vs the 2.5 mg reference (fraction)") # Table 2: F (dose <= 10 mg rel 2.5 mg) 0.851 (%SE 8.91)
    fdepot_gt10mg <- 0.705
    label("Relative bioavailability for a dose above 10 mg, vs the 2.5 mg reference (fraction)") # Table 2: F (dose > 10 mg rel 2.5 mg) 0.705 (%SE 11.2)

    # Covariate effects on CL/F (linear, centred at the Table 1 medians).
    cov_age_cl <- -0.0112
    label("Fractional change in CL/F per year of age above 57 years (1/year)") # Table 2: Age on CL/F -0.0112 (%SE 8.82); footnote '-0.00112' is a dropped-digit typo
    cov_creat_cl <- -0.151
    label("Fractional change in CL/F per mg/dL of serum creatinine above 0.95 mg/dL (dL/mg)") # Table 2: SCR on CL/F -0.151 (%SE 20.3)

    # Covariate effects on V/F (linear, centred at the Table 1 medians).
    cov_lbm_vc <- 0.00833
    label("Fractional change in V/F per kg of lean body mass above 60.7 kg (1/kg)") # Table 2: LBM on V/F 0.00833 (%SE 13.1)
    cov_age_vc <- -0.00707
    label("Fractional change in V/F per year of age above 57 years (1/year)") # Table 2: Age on V/F -0.00707 (%SE 16.3)

    # Interindividual variability. Xu 2012 reports IIV / IOV as %CV equal to the
    # square root of the exponential-model variance (the residual 'variance was
    # 0.35 (59%CV)', and sqrt(0.352) = 0.593), so each variance below is
    # (%CV / 100)^2.
    etalcl ~ 0.097969 # Table 2: IIV CL/F 31.3% CV; 0.313^2
    etalvc ~ 0.01 # Table 2: IIV V2/F 10.0% CV; 0.10^2
    etalka ~ 1.9321 # Table 2: IIV KA 139% CV; 1.39^2
    etaiov_cl_1 ~ 0.104976 # Table 2: IOV on CL 32.4% CV; 0.324^2
    etaiov_cl_2 ~ fixed(0.104976) # same IOV variance on occasion 2
    etaiov_cl_3 ~ fixed(0.104976) # same IOV variance on occasion 3

    # PK residual error: additive on the log scale, variance 0.352, so the SD
    # is sqrt(0.352).
    expSd <- 0.5933
    label("Residual SD on the log scale, rivaroxaban (unitless)") # Table 2: additive error (log domain) 0.352 (59% CV); sqrt(0.352) = 0.5933

    # PK-PT model, PT = Base + Slope * Cc^((1 - powdec * Cc) * exp(etapow)).
    lrbase <- log(13.9)
    label("Baseline prothrombin time before rivaroxaban (s)") # Table 3: Baseline 13.9 s (%SE 0.26)
    lslope <- log(0.032)
    label("Linear slope of prothrombin time on rivaroxaban concentration (s/(ng/mL))") # Table 3: Slope 0.032 s/(ng/mL) (%SE 1.44)
    lpowdec <- log(0.0000593)
    label("Slope describing the decline of the concentration exponent in the PT model (1/(ng/mL))") # Table 3: Slope describing decline of exponent on Cp (n) 0.0000593 (ng/mL)^-1 (%SE 23.3)
    cov_crcl_rbase <- -0.030
    label("Percent change in PT baseline per mL/min of creatinine clearance above 96.9 mL/min (%/(mL/min))") # Table 3: CRCL on baseline -0.030 %/(mL/min); divided by 100 in model()
    cov_crcl_powdec <- 2.33
    label("Percent change in the PT declining-exponent slope per mL/min of creatinine clearance above 96.9 mL/min (%/(mL/min))") # Table 3: CRCL on decline of exponent 2.33 %/(mL/min); divided by 100 in model()

    # PT interindividual variability (%CV as sqrt of variance, as for the PK).
    etalrbase ~ 0.00868624 # Table 3: IIV on baseline 9.32% CV; 0.0932^2
    etapow ~ 0.00436921 # Table 3 / Results p. 89: IIV on the exponent on Cp 6.61% CV; 0.0661^2

    # PT residual error: proportional, final CV 7.6%.
    propSd_PT <- 0.076
    label("Proportional residual SD on prothrombin time (fraction)") # Table 3: CV residual error 7.6% (%SE 12.1)
  })

  model({
    # Interoccasion variability on CL/F over the three study visits (NONMEM
    # IF (OCC==k) multiplexer; the occasion-indicator expansion, not `| OCC`,
    # so the model solves from an rxUi).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl + iov_cl) *
      (1 + cov_age_cl * (AGE - 57) + cov_creat_cl * (CREAT - 0.95))
    vc <- exp(lvc + etalvc) *
      (1 + cov_lbm_vc * (LBM - 60.7) + cov_age_vc * (AGE - 57))

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Three-level dose step on relative bioavailability; the 2.5 mg dose is the
    # reference (F = 1).
    f(depot) <- 1 * (DOSE_RIVAROXABAN_MG <= 2.5) +
      fdepot_le10mg * (DOSE_RIVAROXABAN_MG > 2.5 & DOSE_RIVAROXABAN_MG <= 10) +
      fdepot_gt10mg * (DOSE_RIVAROXABAN_MG > 10)

    # mg / L * 1000 = ng/mL.
    Cc <- central / vc * 1000

    # Close-to-linear PK-PT model with a concentration-dependent declining
    # exponent (Table 3), driven by the error-free individual concentration.
    # Creatinine clearance shifts the baseline and the declining exponent.
    rbase <- exp(lrbase + etalrbase) * (1 + cov_crcl_rbase / 100 * (CRCL - 96.9))
    slope <- exp(lslope)
    powdec <- exp(lpowdec) * (1 + cov_crcl_powdec / 100 * (CRCL - 96.9))
    ptExp <- (1 - powdec * Cc) * exp(etapow)
    PT <- rbase + slope * Cc^ptExp

    Cc ~ lnorm(expSd)
    PT ~ prop(propSd_PT)
  })
}
