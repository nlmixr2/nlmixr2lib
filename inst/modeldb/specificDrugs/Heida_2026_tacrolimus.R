Heida_2026_tacrolimus <- function() {
  description <- "Semi-physiological population PK model for oral tacrolimus in paediatric kidney transplant recipients (Heida 2026 refit of the Schijvens 2020 model with weight and haematocrit only). First-order absorption from a depot through two transit compartments into a well-stirred liver compartment (all at rate ka; ka and relative bioavailability differ between capsules and the oral suspension), hepatic intrinsic clearance with first-pass extraction against a haematocrit-dependent hepatic plasma flow, a two-compartment plasma disposition, and saturable erythrocyte binding converting the plasma concentration to the measured whole-blood concentration. Allometric scaling on body weight (0.75 on clearances and flows, 1 on volumes)."
  reference <- "Heida A, Cornelissen EAM, Aarnoutse RE, de Winter BCM, Keizer RJ, ter Heine R, Jager NGL. Structured Evaluation of Model-Informed Precision Dosing of Mycophenolic Acid and Tacrolimus in Pediatric Patients with Kidney Disease. Clin Pharmacokinet. 2026;65(12):1855-1867. doi:10.1007/s40262-026-01708-3. Structural model from Schijvens AM, de Wildt SN, Cornelissen EAM, van Hesteren FHS, Schreuder MF, ter Heine R. Low bioavailability of oral tacrolimus suspension in pediatric kidney transplant patients. Clin Pharmacokinet. 2020;59(11):1483-1485. doi:10.1007/s40262-020-00908-9."
  vignette <- "Heida_2026_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with reference weight 70 kg: exponent 0.75 on intrinsic clearance, hepatic plasma flow and inter-compartmental clearance; exponent 1 on the central and peripheral volumes. Also sets the liver volume, VL = 0.0437 * WT^0.9 L (ESM S1 control stream, citing Johnson 2005 model 2b).",
      source_name = "WT"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "The source control stream uses HT as a volume fraction (L/L); the model takes the canonical percent column and divides by 100. Haematocrit enters twice: the hepatic plasma flow is 90 * (1 - HT) L/h (allometrically scaled), and the whole-blood concentration is Cplasma * (1 + Bmax * HT / (Cplasma + Kd)). Time-varying in clinical use.",
      source_name = "HT"
    ),
    FORM_SUSPENSION = list(
      description = "Oral tacrolimus suspension indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tacrolimus capsules, Prograf)",
      notes = "FORM in the source control stream ('FORM 1=SUSPENSION 0=CAPSULE'). Selects the suspension absorption rate constant (18 versus 2.83 1/h for capsules) and the relative bioavailability of 0.46 versus capsules (F1 = THETA(7)^FORM). Heida 2026 does not describe how the suspension was prepared; Schijvens 2020 reports the low bioavailability of the oral suspension used in the same centre.",
      source_name = "FORM"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "tacrolimus", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "1-17 years (median 8.5)",
    weight_range = "9.1-78 kg (median 24.7)",
    sex_female_pct = 39.5,
    disease_state = "Paediatric kidney transplant recipients treated at the Radboudumc (Amalia Children's Hospital), Nijmegen, the Netherlands; median 11 days after transplantation.",
    dose_range = "Oral tacrolimus (Prograf capsules or oral suspension) twice daily, median 0.4 (range 0.2-0.6) mg/kg/day.",
    regions = "Netherlands",
    notes = "Model development dataset of Schijvens 2020 (Heida 2026 Table 1, column 'Dataset used for evaluation of limited sampling strategies for tacrolimus'; 38 patients, 7 (3-10) observations per patient, 60.5% male, height 128 (76-183) cm). Heida 2026 refitted the Schijvens model to this dataset without height, because height was not consistently available. External evaluation in 46 paediatric kidney transplant recipients from Erasmus MC (722 concentrations; ESM Figs S8-S9) and prospective MIPD evaluation in 14 tacrolimus-treated children (Table 6)."
  )

  ini({
    # Final estimates of the refitted model: ESM Table S1 'Population
    # pharmacokinetic parameters final model', identical to the $THETA /
    # $OMEGA / $SIGMA blocks of the ESM S1 control stream (which runs with
    # MAXEVAL=0 POSTHOC, i.e. evaluation at these final values).
    lka_capsule <- log(2.83); label("Absorption and transit rate constant ka, capsules (1/h)") # ESM Table S1 THETA 1 'Ka' 2.83; control stream IF (FORM.EQ.0) KA = THETA(1)
    lka_suspension <- log(18); label("Absorption and transit rate constant ka, oral suspension (1/h)") # ESM Table S1 THETA 2 'Ka' 18; control stream IF (FORM.EQ.1) KA = THETA(2)
    lclint <- log(987); label("Hepatic intrinsic clearance CLint at 70 kg (L/h)") # ESM Table S1 THETA 3 'Clint' 987
    lvc <- log(508); label("Central (plasma) volume of distribution V3 at 70 kg (L)") # ESM Table S1 THETA 4 'V3' 508
    lvp <- log(487); label("Peripheral volume of distribution V4 at 70 kg (L)") # ESM Table S1 THETA 5 'V4' 487
    lq <- log(112); label("Inter-compartmental clearance Q at 70 kg (L/h)") # ESM Table S1 THETA 6 'Q' 112
    lfdepot_suspension <- log(0.46); label("Bioavailability of the oral suspension relative to capsules (fraction)") # ESM Table S1 THETA 7 'Form-F' 0.46; control stream F1 = 1 * THETA(7)**FORM

    # Fixed physiological constants written into the ESM S1 control stream
    lq_liver <- fixed(log(90)); label("Hepatic blood flow at 70 kg, multiplied by (1 - haematocrit) to give hepatic plasma flow (L/h)") # control stream QHP = 90*(1-HT)*CLWT
    fu <- fixed(1); label("Fraction unbound in plasma used in the well-stirred liver model (fraction)") # control stream FU = 1
    lbmax <- fixed(log(418)); label("Maximum erythrocyte binding capacity Bmax (ug/L)") # control stream $ERROR BMAX = 418 ; BMAX UG/L
    lkd <- fixed(log(3.8)); label("Plasma concentration at half-maximal erythrocyte binding Kd (ug/L)") # control stream $ERROR KD = 3.8 ; KD UG/L

    # Between-subject variability: diagonal variances on the log scale.
    # The control stream also carries IIV on F as '0 FIX' (ESM Table S1
    # Omega 1 = 0); a zero-variance eta is a no-op and is not encoded.
    etalka ~ 0.644 # ESM Table S1 Omega 2 'IIV Ka' 0.644 (shrinkage 28.2%); applied to both formulation ka values
    etalclint ~ 0.456 # ESM Table S1 Omega 3 'IIV Clint' 0.456 (shrinkage 0.1%)
    etalvc ~ 0.692 # ESM Table S1 Omega 4 'IIV V3' 0.692 (shrinkage 22.7%)

    # Residual error: proportional on whole blood, Y = IPRED + IPRED*ERR(1)
    propSd <- 0.19339; label("Proportional residual error on whole-blood tacrolimus (fraction)") # ESM Table S1 Sigma 1 'Proportional error' variance 0.0374; sqrt(0.0374) = 0.19339
  })

  model({
    # Allometric scaling (reference 70 kg) and haematocrit as a fraction
    clwt <- (WT / 70)^0.75
    vwt <- WT / 70
    hct_frac <- HCT / 100

    # Liver volume (L), control stream VL = 0.0437*(WT**0.9), citing Johnson
    # 2005 (PMID 16315293) model 2b
    v_liver <- 0.0437 * WT^0.9

    # Absorption: depot -> transit1 -> transit2 -> liver, all at rate ka
    # (control stream K15 = K56 = K62 = KA)
    ka <- exp(lka_capsule * (1 - FORM_SUSPENSION) + lka_suspension * FORM_SUSPENSION + etalka)
    fdepot <- exp(lfdepot_suspension * FORM_SUSPENSION)

    # Well-stirred liver model with hepatic plasma flow
    q_liver_plasma <- exp(lq_liver) * (1 - hct_frac) * clwt
    clint <- exp(lclint + etalclint) * clwt
    eh <- clint * fu / (q_liver_plasma + clint * fu)
    cl_hepatic <- eh * q_liver_plasma

    # Disposition
    vc <- exp(lvc + etalvc) * vwt
    vp <- exp(lvp) * vwt
    q <- exp(lq) * clwt

    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(transit2) <- ka * transit1 - ka * transit2
    d/dt(liver) <- ka * transit2 - cl_hepatic / v_liver * liver -
      q_liver_plasma * (1 - eh) / v_liver * liver + q_liver_plasma / vc * central
    d/dt(central) <- q_liver_plasma * (1 - eh) / v_liver * liver -
      q_liver_plasma / vc * central - q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    f(depot) <- fdepot

    # Plasma concentration: mg / L * 1000 = ug/L
    Cplasma <- 1000 * central / vc

    # Whole-blood concentration with saturable erythrocyte binding (control
    # stream $ERROR: CWB = CPL*(1+((BMAX*HT)/(CPL+KD))))
    bmax <- exp(lbmax)
    kd <- exp(lkd)
    Cc <- Cplasma * (1 + bmax * hct_frac / (Cplasma + kd))

    Cc ~ prop(propSd)
  })
}
