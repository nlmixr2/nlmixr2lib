Krzyzanski_2021_corticosteroids_tcytotoxic <- function() {
  description <- paste(
    "Population pharmacodynamic lymphocyte-trafficking model for blood CD8+ T-cytotoxic",
    "lymphocyte counts after single 6 mg intramuscular or oral doses of dexamethasone",
    "phosphate (DEX-P), betamethasone phosphate (BET-P), or 1:1 betamethasone",
    "phosphate/acetate IM suspension (BET-PA, Celestone) in healthy nonpregnant Indian",
    "women (Krzyzanski 2021, Table 5, Eqs. 22-24, Appendix 2). Identical structure to the",
    "T-helper model: zero-order T-cytotoxic influx from extravascular tissue to blood is",
    "jointly inhibited by exogenous corticosteroid plasma concentration and endogenous",
    "circadian plasma cortisol (Mager 2003). Uses the two-state periodic-baseline",
    "decomposition (tc0, tc1) of Appendix 2 initialized at t = -48 h with switch at",
    "t = -24 h. Embeds fixed typical two-compartment PK parameters from",
    "Krzyzanski_2021_dexamethasone / Krzyzanski_2021_betamethasone and fixed typical",
    "cortisol PD parameters from Krzyzanski_2021_corticosteroids_cortisol, switched by",
    "TRT_BETAMETHASONE. Model time t = 0 h is 7:00 AM on the Period I dosing day;",
    "simulations must start at t = -48 h so tc0 establishes the exact 24-h periodic",
    "baseline over [-48, -24] h before the [-24, 0] h baseline day."
  )
  reference <- paste(
    "Krzyzanski W, Milad MA, Jobe AH, Peppard T, Bies RM, Jusko WJ.",
    "Population pharmacodynamic modeling of intramuscular and oral dexamethasone and",
    "betamethasone effects on six biomarkers with circadian complexities in Indian women.",
    "J Pharmacokinet Pharmacodyn. 2021;48(3):411-438. doi:10.1007/s10928-021-09755-y.",
    "PK structure and typical parameters carried from Krzyzanski et al. (2021)",
    "J Pharmacokinet Pharmacodyn 48(2):261-272, doi:10.1007/s10928-020-09730-z;",
    "see modellib('Krzyzanski_2021_dexamethasone'),",
    "modellib('Krzyzanski_2021_betamethasone'), and",
    "modellib('Krzyzanski_2021_corticosteroids_cortisol')."
  )
  vignette <- "Krzyzanski_2021_corticosteroids_biomarkers"
  units <- list(time = "h", dosing = "mg", concentration = "cells/uL")

  dosing <- c("depot1", "depot2", "depot3")

  # Auxiliary periodic-baseline states (tc0, tc1, Appendix 2 analogue of
  # MOESM3_ESM.txt) and embedded suppressible adrenal cortisol state.
  paper_specific_compartments <- c("tc0", "tc1", "cortisol_adrenal")
  paper_specific_parameters <- c(
    "a2_cort",
    "aa0_cort",
    "b2_cort",
    "la1_cort",
    "lb1_cort",
    "lcort0"
  )

  covariateData <- list(
    TRT_BETAMETHASONE = list(
      description = "Treatment-period corticosteroid indicator (1 = betamethasone, 0 = dexamethasone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dexamethasone)",
      notes = paste(
        "Constant within a treatment period. Selects betamethasone vs dexamethasone",
        "PK parameters from Krzyzanski 2021a, cortisol IC50 from Table 1, and",
        "drug-specific T-cytotoxic IC50 (Table 5: IC50TCDEX = 15.2 ng/mL,",
        "IC50TCBET = 15.1 ng/mL)."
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
    tc0 = list(
      analyte = "CD8+ T-cytotoxic periodic baseline accumulator (Appendix 2 TC0)",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tc1 = list(
      analyte = "CD8+ T-cytotoxic deviation state (Appendix 2 TC1)",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    cortisol_adrenal = list(
      analyte = "endogenous cortisol (corticosteroid-suppressible adrenal pool)",
      units = "ng/mL",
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
      "DEX-P PO (n=24), or BET-P PO (n=24)"
    ),
    regions = "India (Bangalore)",
    notes = paste(
      "Open-label, randomized, two-period partial crossover in 48 healthy Indian women",
      "(NCT03668860; 3 subjects dropped out after Period I; 10-day washout). CD3+CD8+",
      "T-cytotoxic cells were quantified by flow cytometry (Beckman Coulter Navios).",
      "Observed pre-dose baseline ranged from nadir 500 +/- 175 cells/uL (-18 h) to",
      "peak 835 +/- 274 cells/uL (-20 h and -9 h); drug nadirs ranged 219-270 cells/uL",
      "(Krzyzanski 2021 Methods and Results)."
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

    # ---- Embedded typical cortisol PD from Table 1 (MOESM1_ESM.txt) --------
    aa0_cort <- fixed(0)
    label("Non-negativity offset A0 on cortisol baseline, from Table 1 (ng/mL)") # Table 1 'A0' = 0*
    la1_cort <- fixed(log(23.6))
    label("Cosine coefficient of 24-h cortisol harmonic a1, from Table 1 (ng/mL)") # Table 1 'a1' = 23.6
    lb1_cort <- fixed(log(1.70))
    label("Sine coefficient of 24-h cortisol harmonic b1, from Table 1 (ng/mL)") # Table 1 'b1' = 1.70
    a2_cort <- fixed(-2.51)
    label("Cosine coefficient of 12-h cortisol harmonic a2, from Table 1 (ng/mL)") # Table 1 'a2' = -2.51
    b2_cort <- fixed(-7.30)
    label("Sine coefficient of 12-h cortisol harmonic b2, from Table 1 (ng/mL)") # Table 1 'b2' = -7.30
    lkout_cort <- fixed(log(0.378))
    label("First-order cortisol elimination rate constant kout, from Table 1 (1/h)") # Table 1 'kout' = 0.378
    lic50_cort_dex <- fixed(log(0.0549))
    label("Plasma dexamethasone IC50 for cortisol inhibition, from Table 1 (ng/mL)") # Table 1 'IC50DEX' = 0.0549
    lic50_cort_bet <- fixed(log(0.153))
    label("Plasma betamethasone IC50 for cortisol inhibition, from Table 1 (ng/mL)") # Table 1 'IC50BET' = 0.153
    imax_cort <- fixed(1)
    label("Maximum fractional inhibition of cortisol production Imax, from Table 1 (fraction)") # Table 1 / MOESM1_ESM.txt IMAX=1.0
    lcort0 <- fixed(log(3.93))
    label("Non-suppressible baseline plasma cortisol floor Cort0, from Table 1 (ng/mL)") # Table 1 'Cort0' = 3.93

    # ---- T-cytotoxic PD parameters (Krzyzanski 2021 Table 5, Eqs. 22-24) ---
    lkin <- log(326)
    label("Zero-order transfer rate of CD8+ T-cytotoxic cells from extravascular pool to blood kinTC (cells/uL/h)") # Table 5 'kinTC' = 326 (RSE 4.0%)
    lkout <- log(0.356)
    label("First-order transfer rate constant of CD8+ T-cytotoxic cells from blood to extravascular pool kbeTC (1/h)") # Table 5 'kbeTC' = 0.356 (RSE 3.7%)
    lic50_dex <- log(15.2)
    label("Plasma dexamethasone IC50 for CD8+ T-cytotoxic influx inhibition IC50TCDEX (ng/mL)") # Table 5 'IC50TCDEX' = 15.2 (RSE 11.4%)
    lic50_bet <- log(15.1)
    label("Plasma betamethasone IC50 for CD8+ T-cytotoxic influx inhibition IC50TCBET (ng/mL)") # Table 5 'IC50TCBET' = 15.1 (RSE 7.4%)
    lic50_cort <- log(131)
    label("Plasma cortisol IC50 for CD8+ T-cytotoxic influx inhibition IC50CTC (ng/mL)") # Table 5 'IC50CTC' = 131 (RSE 12.0%)

    # ---- Inter-individual variability (Table 5) ----------------------------
    etalkin ~ 0.0410 # Table 5 'kinTC' omega^2 = 0.0410 (RSE 29.0%, 20.2% CV)
    etalkout ~ 0.0254 # Table 5 'kbeTC' omega^2 = 0.0254 (RSE 43.7%, 15.9% CV)
    etalic50_dex ~ 0.184 # Table 5 'IC50TCDEX' omega^2 = 0.184 (RSE 45.8%, 42.9% CV)
    etalic50_bet ~ 0.133 # Table 5 'IC50TCBET' omega^2 = 0.133 (RSE 31.4%, 36.5% CV)
    etalic50_cort ~ 0.203 # Table 5 'IC50CTC' omega^2 = 0.203 (RSE 52.7%, 45.1% CV)

    # ---- Residual error (Eq. 7; Table 5) -----------------------------------
    expSd_blood_cd8_tcells <- sqrt(0.0325)
    label("Residual error SD on log blood CD8+ T-cytotoxic cell count (unitless)") # Table 5 sigma^2 = 0.0325 (RSE 6.2%)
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

    # ---- 2. Embedded cortisol PD parameters (Table 1) ----------------------
    a1_c <- exp(la1_cort)
    b1_c <- exp(lb1_cort)
    kout_c <- exp(lkout_cort)
    ic50_c <- exp(lic50_cort_bet) * TRT_BETAMETHASONE + exp(lic50_cort_dex) * (1 - TRT_BETAMETHASONE)
    cort0 <- exp(lcort0)

    w1 <- 2 * pi / 24
    w2 <- 4 * pi / 24
    rr1 <- sqrt((kout_c * a1_c + w1 * b1_c)^2 + (kout_c * b1_c - w1 * a1_c)^2)
    rr2 <- sqrt((kout_c * a2_cort + w2 * b2_cort)^2 + (kout_c * b2_cort - w2 * a2_cort)^2)
    a0_c <- aa0_cort + (rr1 + rr2) / kout_c

    # ---- 3. T-cytotoxic PD parameters (Table 5) ----------------------------
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    ic50_dex <- exp(lic50_dex + etalic50_dex)
    ic50_bet <- exp(lic50_bet + etalic50_bet)
    ic50_tc <- ic50_bet * TRT_BETAMETHASONE + ic50_dex * (1 - TRT_BETAMETHASONE)
    ic50_cort <- exp(lic50_cort + etalic50_cort)

    # ---- 4. PK ODEs (mg doses, L volumes -> Cc in ng/mL) -------------------
    d/dt(depot1) <- -ka_im * depot1
    d/dt(depot2) <- -ka_oral * depot2
    d/dt(depot3) <- -ka_im_acetate * depot3
    d/dt(central) <- ka_im * depot1 + ka_oral * depot2 + ka_im_acetate * depot3 -
      (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot2) <- fr
    f(depot3) <- fra

    Cc <- 1000 * central / vc

    # ---- 5. Cortisol & T-cytotoxic ODEs (Eqs. 22-24, Appendix 2) -----------
    h1 <- a1_c * cos(w1 * t) + b1_c * sin(w1 * t)
    h2 <- a2_cort * cos(w2 * t) + b2_cort * sin(w2 * t)
    dh1dt <- -w1 * a1_c * sin(w1 * t) + w1 * b1_c * cos(w1 * t)
    dh2dt <- -w2 * a2_cort * sin(w2 * t) + w2 * b2_cort * cos(w2 * t)
    kin_cort <- dh1dt + dh2dt + kout_c * (a0_c + h1 + h2)

    cort_total <- cort0 + cortisol_adrenal
    sw <- 0
    if (t > -24) {
      sw <- 1
    }
    it0 <- 1 - cort_total / (ic50_cort + cort_total)
    it_joint <- 1 - (Cc * ic50_cort / ic50_tc + cort_total) /
      (ic50_cort + Cc * ic50_cort / ic50_tc + cort_total)
    blood_cd8_tcells <- tc0 / (1 - exp(-24 * kout)) + tc1

    d/dt(tc0) <- (1 - sw) * (kin * it0 - kout * tc0)
    d/dt(tc1) <- sw * (kin * it_joint - kout * blood_cd8_tcells)
    d/dt(cortisol_adrenal) <- kin_cort * (1 - imax_cort * Cc / (ic50_c + Cc)) -
      kout_c * cortisol_adrenal

    tc0(0) <- 0
    tc1(0) <- 0
    cortisol_adrenal(0) <- a0_c + a1_c + a2_cort

    # ---- 6. Observation and residual error (Eq. 7) -------------------------
    blood_cd8_tcells ~ lnorm(expSd_blood_cd8_tcells)
  })
}
