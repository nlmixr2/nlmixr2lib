Krzyzanski_2021_corticosteroids_cortisol <- function() {
  description <- paste(
    "Population pharmacodynamic indirect-response model for plasma cortisol suppression",
    "after single 6 mg intramuscular or oral doses of dexamethasone phosphate (DEX-P),",
    "betamethasone phosphate (BET-P), or 1:1 betamethasone phosphate/acetate IM suspension",
    "(BET-PA, Celestone) in healthy nonpregnant Indian women (Krzyzanski 2021, Table 1,",
    "Eqs. 1-7). Circadian adrenal cortisol production is derived from a two-harmonic",
    "(24 h and 12 h) cosine baseline constrained to keep kin(t) >= 0 (Appendix 1) and",
    "inhibited by drug plasma concentration (Imax = 1, drug-specific IC50 for DEX vs BET),",
    "added to a constant non-suppressible cortisol floor (Cort0). Embeds fixed typical",
    "two-compartment PK parameters from the companion PK models",
    "(Krzyzanski_2021_dexamethasone and Krzyzanski_2021_betamethasone) switched by",
    "TRT_BETAMETHASONE. Model time t = 0 h is 7:00 AM on the Period I dosing day; pre-dose",
    "circadian baseline runs from t = -24 h to t = 0 h."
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
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot1", "depot2", "depot3")

  # Suppressible adrenal cortisol pool (A(6) in MOESM1_ESM.txt); total plasma
  # cortisol observation is cortisol = cort0 + cortisol_adrenal.
  paper_specific_compartments <- c("cortisol_adrenal")
  paper_specific_parameters <- c(
    "e0_cortisol_fourier_cos2",
    "e0_offset",
    "lcort0",
    "le0_cortisol_fourier_cos1"
  )

  covariateData <- list(
    TRT_BETAMETHASONE = list(
      description = "Treatment-period corticosteroid indicator (1 = betamethasone, 0 = dexamethasone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dexamethasone)",
      notes = paste(
        "Constant within a treatment period. Selects betamethasone vs dexamethasone",
        "PK parameters from Krzyzanski 2021a and drug-specific cortisol IC50",
        "(MOESM1_ESM.txt: IC50 = IC50_BET*BET + IC50_DEX*(1-BET))."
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
      "(NCT03668860; 3 subjects dropped out after Period I; 10-day washout; 33 women",
      "received both DEX and BET). Pre-dose 24-h baseline samples began at 7:00 AM",
      "(t = -24 h) after an overnight fast; dosing occurred at 7:00 AM (t = 0 h) with",
      "sampling to 96 h. Plasma cortisol was assayed by LC-MS/MS (LLOQ 1.0 ng/mL);",
      "observed baseline peak 88.9 +/- 30.8 ng/mL at -24 h and nadir 18.0 +/- 7.1 ng/mL",
      "at -9 h (Krzyzanski 2021 Methods and Results)."
    )
  )

  ini({
    # ---- Embedded typical PK from Krzyzanski 2021a (Tables 3 & 4) ----------
    # See modellib('Krzyzanski_2021_dexamethasone') and
    # modellib('Krzyzanski_2021_betamethasone').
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

    # ---- Cortisol PD parameters (Krzyzanski 2021 Table 1, MOESM1_ESM.txt) --
    # Note: Table 1 misprints ng/L for ng/mL; MOESM1_ESM.txt (AMT=6000 ug,
    # V=61.5 L -> CP in ug/L = ng/mL; DV = log(CORT) ~ 4.3 -> 75 ng/mL) and
    # Table 7 confirm ng/mL.
    e0_offset <- fixed(0)
    label("Non-negativity offset A0 on mean suppressible cortisol baseline a0 (ng/mL)") # Table 1 'A0' = 0*; MOESM1_ESM.txt $THETA 1 '0 FIX'
    le0_cortisol_fourier_cos1 <- log(23.6)
    label("Cosine coefficient of 24-h cortisol baseline harmonic a1 (ng/mL)") # Table 1 'a1' = 23.6 (RSE 4.2%); MOESM1_ESM.txt $THETA 2
    le0_cortisol_fourier_sin1 <- log(1.70)
    label("Sine coefficient of 24-h cortisol baseline harmonic b1 (ng/mL)") # Table 1 'b1' = 1.70 (RSE 54.0%); MOESM1_ESM.txt $THETA 3
    e0_cortisol_fourier_cos2 <- -2.51
    label("Cosine coefficient of 12-h cortisol baseline harmonic a2 (ng/mL)") # Table 1 'a2' = -2.51 (RSE 21.7%); negative, kept linear; MOESM1_ESM.txt $THETA 4
    e0_cortisol_fourier_sin2 <- -7.30
    label("Sine coefficient of 12-h cortisol baseline harmonic b2 (ng/mL)") # Table 1 'b2' = -7.30 (RSE 11.5%); negative, kept linear; MOESM1_ESM.txt $THETA 5
    lkout <- log(0.378)
    label("First-order cortisol elimination rate constant kout (1/h)") # Table 1 'kout' = 0.378 (RSE 3.1%); MOESM1_ESM.txt $THETA 6
    lic50_dex <- log(0.0549)
    label("Plasma dexamethasone IC50 for cortisol inhibition (ng/mL)") # Table 1 'IC50DEX' = 0.0549 (RSE 22.0%); MOESM1_ESM.txt $THETA 7
    lic50_bet <- log(0.153)
    label("Plasma betamethasone IC50 for cortisol inhibition (ng/mL)") # Table 1 'IC50BET' = 0.153 (RSE 10.2%); MOESM1_ESM.txt $THETA 8
    imax <- fixed(1)
    label("Maximum fractional inhibition of circadian cortisol production Imax (fraction)") # Results p. 415 'We set Imax = 1.0 both for DEX and BET'; MOESM1_ESM.txt IMAX=1.0
    lcort0 <- log(3.93)
    label("Non-suppressible baseline plasma cortisol floor Cort0 (ng/mL)") # Table 1 'Cort0' = 3.93 (RSE 3.9%); MOESM1_ESM.txt $THETA 9

    # ---- Inter-individual variability (Table 1; MOESM1_ESM.txt $OMEGA) -----
    # Variances for A0, a2, and kout were fixed at 0 (Table 1 '0*'; $OMEGA
    # '0 FIX') and are omitted so OMEGA remains positive definite.
    etale0_cortisol_fourier_cos1 ~ 0.0686 # Table 1 'a1' omega^2 = 0.0686 (RSE 28.3%, 26.2% CV)
    etale0_cortisol_fourier_sin1 ~ 1.03 # Table 1 'b1' omega^2 = 1.03 (RSE 73.2%, 101% CV)
    etae0_cortisol_fourier_sin2 ~ 0.329 # Table 1 'b2' omega^2 = 0.329 (RSE 26.7%, 57.4% CV); applied multiplicatively as b2 * exp(etab2)
    etalic50_dex ~ 0.892 # Table 1 'IC50DEX' omega^2 = 0.892 (RSE 52.6%, 94.4% CV)
    etalic50_bet ~ 0.297 # Table 1 'IC50BET' omega^2 = 0.297 (RSE 34.7%, 54.5% CV)
    etalcort0 ~ 0.0616 # Table 1 'Cort0' omega^2 = 0.0616 (RSE 25.6%, 24.8% CV)

    # ---- Residual error (Eq. 7; Table 1; MOESM1_ESM.txt $SIGMA) ------------
    # Additive on log(Cort), i.e., lnorm(expSd) with expSd = sqrt(0.142).
    expSd_cortisol <- sqrt(0.142)
    label("Residual error SD on log plasma cortisol (unitless)") # Table 1 sigma^2 = 0.142 (RSE 6.6%); MOESM1_ESM.txt $SIGMA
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

    # ---- 2. Cortisol PD parameters (MOESM1_ESM.txt $PK) --------------------
    e0_cortisol_fourier_cos1 <- exp(le0_cortisol_fourier_cos1 + etale0_cortisol_fourier_cos1)
    e0_cortisol_fourier_sin1 <- exp(le0_cortisol_fourier_sin1 + etale0_cortisol_fourier_sin1)
    e0_cortisol_fourier_cos2_i <- e0_cortisol_fourier_cos2
    e0_cortisol_fourier_sin2_i <- e0_cortisol_fourier_sin2 * exp(etae0_cortisol_fourier_sin2)
    kout <- exp(lkout)
    ic50_dex <- exp(lic50_dex + etalic50_dex)
    ic50_bet <- exp(lic50_bet + etalic50_bet)
    ic50 <- ic50_bet * TRT_BETAMETHASONE + ic50_dex * (1 - TRT_BETAMETHASONE)
    cort0 <- exp(lcort0 + etalcort0)

    # Appendix 1 constraint ensuring kin(t) >= 0 for all t
    w1 <- 2 * pi / 24
    w2 <- 4 * pi / 24
    rr1 <- sqrt((kout * e0_cortisol_fourier_cos1 + w1 * e0_cortisol_fourier_sin1)^2 + (kout * e0_cortisol_fourier_sin1 - w1 * e0_cortisol_fourier_cos1)^2)
    rr2 <- sqrt((kout * e0_cortisol_fourier_cos2_i + w2 * e0_cortisol_fourier_sin2_i)^2 + (kout * e0_cortisol_fourier_sin2_i - w2 * e0_cortisol_fourier_cos2_i)^2)
    e0 <- e0_offset + (rr1 + rr2) / kout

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

    # ---- 4. Cortisol ODE (Eqs. 1-5; MOESM1_ESM.txt $DES) -------------------
    h1 <- e0_cortisol_fourier_cos1 * cos(w1 * t) + e0_cortisol_fourier_sin1 * sin(w1 * t)
    h2 <- e0_cortisol_fourier_cos2_i * cos(w2 * t) + e0_cortisol_fourier_sin2_i * sin(w2 * t)
    dh1dt <- -w1 * e0_cortisol_fourier_cos1 * sin(w1 * t) + w1 * e0_cortisol_fourier_sin1 * cos(w1 * t)
    dh2dt <- -w2 * e0_cortisol_fourier_cos2_i * sin(w2 * t) + w2 * e0_cortisol_fourier_sin2_i * cos(w2 * t)
    cort_bas <- e0 + h1 + h2
    kin_cort <- dh1dt + dh2dt + kout * cort_bas

    d/dt(cortisol_adrenal) <- kin_cort * (1 - imax * Cc / (ic50 + Cc)) - kout * cortisol_adrenal
    cortisol_adrenal(0) <- e0 + e0_cortisol_fourier_cos1 + e0_cortisol_fourier_cos2_i

    # ---- 5. Observation and residual error (Eq. 7; MOESM1_ESM.txt $ERROR) --
    cortisol <- cort0 + cortisol_adrenal
    cortisol ~ lnorm(expSd_cortisol)
  })
}
