Krzyzanski_2021_corticosteroids_glucose <- function() {
  description <- paste(
    "Population pharmacodynamic indirect-response model with meal glucose absorption for",
    "plasma glucose concentrations after single 6 mg intramuscular or oral doses of",
    "dexamethasone phosphate (DEX-P), betamethasone phosphate (BET-P), or 1:1 betamethasone",
    "phosphate/acetate IM suspension (BET-PA, Celestone) in healthy nonpregnant Indian",
    "women (Krzyzanski 2021, Table 6, Eqs. 25-29). Corticosteroids stimulate hepatic",
    "glucose production via a capacity-limited Smax model (shared SmaxG across DEX and BET,",
    "drug-specific SC50G). Postprandial glucose excursions are driven by 75 g (75,000 mg)",
    "glucose boluses into meal-specific gut compartments at lunch (11:00 AM; t = -20, 4,",
    "28, 52, 76 h) and dinner (7:00 PM; t = -12, 12, 36, 60, 84 h); breakfast and snack",
    "effects were not identifiable and excluded. Embeds fixed typical two-compartment PK",
    "parameters from Krzyzanski_2021_dexamethasone and Krzyzanski_2021_betamethasone",
    "switched by TRT_BETAMETHASONE. Model time t = 0 h is 7:00 AM on the Period I dosing",
    "day; pre-dose baseline starts at t = -24 h with initial glucose GLUCbas + GLUC0."
  )
  reference <- paste(
    "Krzyzanski W, Milad MA, Jobe AH, Peppard T, Bies RM, Jusko WJ.",
    "Population pharmacodynamic modeling of intramuscular and oral dexamethasone and",
    "betamethasone effects on six biomarkers with circadian complexities in Indian women.",
    "J Pharmacokinet Pharmacodyn. 2021;48(3):411-438. doi:10.1007/s10928-021-09755-y.",
    "PK structure and typical parameters carried from Krzyzanski et al. (2021)",
    "J Pharmacokinet Pharmacodyn 48(2):261-272, doi:10.1007/s10928-020-09730-z;",
    "see modellib('Krzyzanski_2021_dexamethasone') and",
    "modellib('Krzyzanski_2021_betamethasone')."
  )
  vignette <- "Krzyzanski_2021_corticosteroids_biomarkers"
  units <- list(time = "h", dosing = "mg", concentration = "mg/dL")

  dosing <- c("depot1", "depot2", "depot3", "gut_lunch", "gut_dinner")

  # Meal-specific gut glucose depots (AgutL and AgutD in Eq. 26; dosed with
  # 75,000 mg = 75 g glucose at lunch and dinner times).
  paper_specific_compartments <- c("gut_lunch", "gut_dinner")
  paper_specific_parameters <- c(
    "lgluc0",
    "lsc50_bet",
    "lsc50_dex"
  )

  covariateData <- list(
    TRT_BETAMETHASONE = list(
      description = "Treatment-period corticosteroid indicator (1 = betamethasone, 0 = dexamethasone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dexamethasone)",
      notes = paste(
        "Constant within a treatment period. Selects betamethasone vs dexamethasone",
        "PK parameters from Krzyzanski 2021a and drug-specific glucose SC50",
        "(Table 6: SC50GDEX = 17.9 ng/mL, SC50GBET = 22.8 ng/mL; SmaxG = 1.58 shared)."
      ),
      source_name = "BET"
    )
  )

  compartmentData <- list(
    depot1 = list(
      analyte = "dexamethasone or betamethasone (IM phosphate)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "dexamethasone or betamethasone (oral phosphate)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot3 = list(
      analyte = "betamethasone (IM acetate)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dexamethasone or betamethasone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexamethasone or betamethasone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    gut_lunch = list(
      analyte = "dietary glucose (lunch bolus, 75,000 mg = 75 g)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    gut_dinner = list(
      analyte = "dietary glucose (dinner bolus, 75,000 mg = 75 g)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    glucose = list(
      analyte = "glucose",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "22-39 years",
    weight_range = "47.0-68.7 kg",
    bmi_range = "20.6-25.0 kg/m^2",
    height_range = "144-167 cm",
    sex_female_pct = 100,
    race_ethnicity = c(Indian = 100),
    disease_state = "healthy nonpregnant women of reproductive age",
    dose_range = paste(
      "6 mg free-alcohol equivalent single dose per period: DEX-P IM (n=12),",
      "BET-P IM (n=12), BET-PA IM 3 mg phosphate + 3 mg acetate (n=24),",
      "DEX-P PO (n=24), or BET-P PO (n=24); standardized meals served at 11:00 AM",
      "(lunch) and 7:00 PM (dinner) modeled as 75 g (75,000 mg) glucose boluses"
    ),
    regions = "India (Bangalore)",
    notes = paste(
      "Open-label, randomized, two-period partial crossover in 48 healthy Indian women",
      "(NCT03668860; 3 subjects dropped out after Period I; 10-day washout). Plasma",
      "glucose was measured by the glucose oxidase method. Average baseline plasma",
      "glucose was 98.9 +/- 19.1 mg/dL with lunch peak 130.8 +/- 25.5 mg/dL (-18 h)",
      "and dinner peak 114.1 +/- 24.1 mg/dL (-9 h). Post-dose observed peaks occurred",
      "at 6 h and 30 h (1:00 PM), reaching 185-215 mg/dL (Krzyzanski 2021 Methods",
      "and Results)."
    )
  )

  ini({
    # ---- Embedded typical PK from Krzyzanski 2021a (Tables 3 & 4) ----------
    lcl_dex <- fixed(log(9.29))
    label("Apparent clearance of dexamethasone CL/FIM, from Krzyzanski 2021a (L/h)") # Krzyzanski 2021a Table 3
    lvc_dex <- fixed(log(51.3))
    label("Apparent central volume of dexamethasone Vp/FIM, from Krzyzanski 2021a (L)") # Krzyzanski 2021a Table 3
    lq_dex <- fixed(log(0.538))
    label("Apparent distributional clearance of dexamethasone CLD/FIM, from Krzyzanski 2021a (L/h)") # Krzyzanski 2021a Table 3
    lvp_dex <- fixed(log(5.06))
    label("Apparent peripheral volume of dexamethasone VT/FIM, from Krzyzanski 2021a (L)") # Krzyzanski 2021a Table 3
    lka_im_dex <- fixed(log(0.460))
    label("First-order IM absorption rate constant of DEX-P, from Krzyzanski 2021a (1/h)") # Krzyzanski 2021a Table 3
    lka_oral_dex <- fixed(log(0.936))
    label("First-order oral absorption rate constant of DEX-P, from Krzyzanski 2021a (1/h)") # Krzyzanski 2021a Table 3
    lfdepot_oral_dex <- fixed(log(1.04))
    label("Oral relative bioavailability of DEX-P Fr = FPO/FIM, from Krzyzanski 2021a (fraction)") # Krzyzanski 2021a Table 3

    lcl_bet <- fixed(log(5.95))
    label("Apparent clearance of betamethasone CL/FIM, from Krzyzanski 2021a (L/h)") # Krzyzanski 2021a Table 4
    lvc_bet <- fixed(log(67.5))
    label("Apparent central volume of betamethasone Vp/FIM, from Krzyzanski 2021a (L)") # Krzyzanski 2021a Table 4
    lq_bet <- fixed(log(0.173))
    label("Apparent distributional clearance of betamethasone CLD/FIM, from Krzyzanski 2021a (L/h)") # Krzyzanski 2021a Table 4
    lvp_bet <- fixed(log(4.94))
    label("Apparent peripheral volume of betamethasone VT/FIM, from Krzyzanski 2021a (L)") # Krzyzanski 2021a Table 4
    lka_im_bet <- fixed(log(0.971))
    label("First-order IM absorption rate constant of BET-P, from Krzyzanski 2021a (1/h)") # Krzyzanski 2021a Table 4
    lka_oral_bet <- fixed(log(1.21))
    label("First-order oral absorption rate constant of BET-P, from Krzyzanski 2021a (1/h)") # Krzyzanski 2021a Table 4
    lka_im_acetate <- fixed(log(0.00638))
    label("First-order IM absorption rate constant of BET-PA acetate, from Krzyzanski 2021a (1/h)") # Krzyzanski 2021a Table 4
    lfdepot_oral_bet <- fixed(log(0.935))
    label("Oral relative bioavailability of BET-P Fr = FPO/FIM, from Krzyzanski 2021a (fraction)") # Krzyzanski 2021a Table 4
    lfdepot_im_acetate <- fixed(log(0.819))
    label("IM acetate relative bioavailability of BET-PA Fra = FIMa/FIM, from Krzyzanski 2021a (fraction)") # Krzyzanski 2021a Table 4

    # ---- Glucose PD parameters (Krzyzanski 2021 Table 6, Eqs. 25-29) -------
    lrbase <- log(67.6)
    label("Fasting plasma glucose baseline without food intake GLUCbas (mg/dL)") # Table 6 'GLUCbas' = 67.6 (RSE 1.7%)
    lgluc0 <- log(27.8)
    label("Residual glucose above GLUCbas at start of period GLUC0 (mg/dL)") # Table 6 'GLUC0' = 27.8 (RSE 4.9%)
    lkout <- log(0.198)
    label("First-order plasma glucose disposition rate constant koutG (1/h)") # Table 6 'koutG' = 0.198 (RSE 3.4%)
    lsc50_dex <- log(17.9)
    label("Plasma dexamethasone SC50 for hepatic glucose stimulation SC50GDEX (ng/mL)") # Table 6 'SC50GDEX' = 17.9 (RSE 14.7%)
    lsc50_bet <- log(22.8)
    label("Plasma betamethasone SC50 for hepatic glucose stimulation SC50GBET (ng/mL)") # Table 6 'SC50GBET' = 22.8 (RSE 11.1%)
    lsmax <- log(1.58)
    label("Maximum fractional stimulation of hepatic glucose production SmaxG (unitless)") # Table 6 'SmaxG' = 1.58 (RSE 6.3%), shared for DEX and BET
    lka_lunch <- log(5.44)
    label("First-order gut glucose absorption rate constant after lunch kaGLL (1/h)") # Table 6 'kaGLL' = 5.44 (RSE 5.8%)
    lka_dinner <- log(2.41)
    label("First-order gut glucose absorption rate constant after dinner kaGLD (1/h)") # Table 6 'kaGLD' = 2.41 (RSE 41.5%)
    lv_lunch <- log(1020)
    label("Apparent glucose distribution volume after lunch VGLL/FGLL (dL)") # Table 6 'VGLL/FGLL' = 1020 (RSE 6.6%)
    lv_dinner <- log(1340)
    label("Apparent glucose distribution volume after dinner VGLD/FGLD (dL)") # Table 6 'VGLD/FGLD' = 1340 (RSE 9.5%)

    # ---- Inter-individual variability (Table 6) ----------------------------
    # Variances for GLUC0, SC50GDEX, SC50GBET, kaGLL, and kaGLD were fixed at
    # 0 (Table 6 '0*') and are omitted so OMEGA remains positive definite.
    etalrbase ~ 0.0078 # Table 6 'GLUCbas' omega^2 = 0.0078 (RSE 32.7%, 8.8% CV)
    etalkout ~ 0.0119 # Table 6 'koutG' omega^2 = 0.0119 (RSE 42.5%, 10.9% CV)
    etalsmax ~ 0.0348 # Table 6 'SmaxG' omega^2 = 0.0348 (RSE 33.3%, 18.7% CV)
    etalv_lunch ~ 0.104 # Table 6 'VGLL/FGLL' omega^2 = 0.104 (RSE 30.8%, 32.2% CV)
    etalv_dinner ~ 0.106 # Table 6 'VGLD/FGLD' omega^2 = 0.106 (RSE 49.7%, 32.6% CV)

    # ---- Residual error (Eq. 7; Table 6) -----------------------------------
    expSd_glucose <- sqrt(0.013)
    label("Residual error SD on log plasma glucose concentration (unitless)") # Table 6 sigma^2 = 0.013 (RSE 8.8%)
  })

  model({
    # ---- 1. PK parameters switched by TRT_BETAMETHASONE --------------------
    cl <- exp(lcl_bet) * TRT_BETAMETHASONE + exp(lcl_dex) * (1 - TRT_BETAMETHASONE)
    vc <- exp(lvc_bet) * TRT_BETAMETHASONE + exp(lvc_dex) * (1 - TRT_BETAMETHASONE)
    q <- exp(lq_bet) * TRT_BETAMETHASONE + exp(lq_dex) * (1 - TRT_BETAMETHASONE)
    vp <- exp(lvp_bet) * TRT_BETAMETHASONE + exp(lvp_dex) * (1 - TRT_BETAMETHASONE)
    ka_im <- exp(lka_im_bet) * TRT_BETAMETHASONE + exp(lka_im_dex) * (1 - TRT_BETAMETHASONE)
    ka_oral <- exp(lka_oral_bet) * TRT_BETAMETHASONE + exp(lka_oral_dex) * (1 - TRT_BETAMETHASONE)
    ka_im_acetate <- exp(lka_im_acetate)
    fr <- exp(lfdepot_oral_bet) * TRT_BETAMETHASONE + exp(lfdepot_oral_dex) * (1 - TRT_BETAMETHASONE)
    fra <- exp(lfdepot_im_acetate)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- 2. Glucose PD parameters (Eqs. 25-29; Table 6) --------------------
    rbase <- exp(lrbase + etalrbase)
    gluc0 <- exp(lgluc0)
    kout <- exp(lkout + etalkout)
    sc50 <- exp(lsc50_bet) * TRT_BETAMETHASONE + exp(lsc50_dex) * (1 - TRT_BETAMETHASONE)
    smax <- exp(lsmax + etalsmax)
    ka_lunch <- exp(lka_lunch)
    ka_dinner <- exp(lka_dinner)
    v_lunch <- exp(lv_lunch + etalv_lunch)
    v_dinner <- exp(lv_dinner + etalv_dinner)
    kin_gluc <- kout * rbase

    # ---- 3. PK ODEs (mg doses, L volumes -> Cc in ng/mL) -------------------
    d/dt(depot1) <- -ka_im * depot1
    d/dt(depot2) <- -ka_oral * depot2
    d/dt(depot3) <- -ka_im_acetate * depot3
    d/dt(central) <- ka_im * depot1 + ka_oral * depot2 + ka_im_acetate * depot3 -
      (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot2) <- fr
    f(depot3) <- fra

    Cc <- 1000 * central / vc

    # ---- 4. Meal gut and plasma glucose ODEs (Eqs. 25-29) ------------------
    # Dose 75,000 mg (= 75 g) glucose into gut_lunch at lunch times and
    # gut_dinner at dinner times; gut_i / v_i has units mg / dL = mg/dL.
    d/dt(gut_lunch) <- -ka_lunch * gut_lunch
    d/dt(gut_dinner) <- -ka_dinner * gut_dinner
    d/dt(glucose) <- ka_lunch * (gut_lunch / v_lunch) +
      ka_dinner * (gut_dinner / v_dinner) +
      kin_gluc * (1 + smax * Cc / (sc50 + Cc)) -
      kout * glucose

    glucose(0) <- rbase + gluc0

    # ---- 5. Observation and residual error (Eq. 7) -------------------------
    glucose ~ lnorm(expSd_glucose)
  })
}
