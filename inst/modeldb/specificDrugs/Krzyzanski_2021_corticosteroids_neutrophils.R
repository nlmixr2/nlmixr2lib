Krzyzanski_2021_corticosteroids_neutrophils <- function() {
  description <- paste(
    "Population pharmacodynamic circadian indirect-response model for absolute neutrophil",
    "counts (ANC) after single 6 mg intramuscular or oral doses of dexamethasone phosphate",
    "(DEX-P), betamethasone phosphate (BET-P), or 1:1 betamethasone phosphate/acetate IM",
    "suspension (BET-PA, Celestone) in healthy nonpregnant Indian women (Krzyzanski 2021,",
    "Table 3, Eqs. 13-18). Circadian neutrophil production is derived from an unconstrained",
    "two-harmonic (24 h and 12 h) cosine baseline with between-occasion variability (BOV)",
    "on a0ANC and b1ANC across three study occasions (pre-treatment, Period I, Period II).",
    "Corticosteroids stimulate neutrophil production via a capacity-limited Smax model with",
    "drug-specific SC50 and Smax for DEX vs BET. Embeds fixed typical two-compartment PK",
    "parameters from the companion PK models (Krzyzanski_2021_dexamethasone and",
    "Krzyzanski_2021_betamethasone) switched by TRT_BETAMETHASONE. Model time t = 0 h is",
    "7:00 AM on the Period I dosing day; pre-dose baseline runs from t = -24 h to t = 0 h."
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
  units <- list(time = "h", dosing = "mg", concentration = "cells/uL")

  dosing <- c("depot1", "depot2", "depot3")

  covariateData <- list(
    TRT_BETAMETHASONE = list(
      description = "Treatment-period corticosteroid indicator (1 = betamethasone, 0 = dexamethasone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dexamethasone)",
      notes = paste(
        "Constant within a treatment period. Selects betamethasone vs dexamethasone",
        "PK parameters from Krzyzanski 2021a and drug-specific ANC SC50 and Smax",
        "(Table 3: SC50ANCDEX = 4.92, SC50ANCBET = 13.5 ng/mL; SmaxANCDEX = 2.44,",
        "SmaxANCBET = 2.91)."
      ),
      source_name = "BET"
    ),
    OCC = list(
      description = "Study occasion indicator for ANC baseline between-occasion variability (1 = pre-treatment, 2 = Period I, 3 = Period II)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Maps source PER (0 = pre-treatment, 1 = Period I 0 <= t <= 96 h, 2 = Period II",
        "t >= 336 h; Eqs. 17-18) to canonical 1-based OCC = PER + 1. Decomposed inside",
        "model() into binary indicators oc1, oc2, oc3 that multiplex three identically",
        "distributed BOV etas on a0ANC (omega^2 = 0.134) and b1ANC (omega^2 = 0.539);",
        "the shift from 0-based PER to 1-based OCC is a label relabelling only."
      ),
      source_name = "PER"
    )
  )

  paper_specific_parameters <- c(
    "e0_anc_fourier_cos2",
    "le0_anc_fourier_cos1"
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
    anc = list(
      analyte = "neutrophils (absolute neutrophil count)",
      units = "cells/uL",
      specimen = "whole blood",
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
      "(NCT03668860; 3 subjects dropped out after Period I; 10-day washout). Blood",
      "neutrophils were counted on a Sysmex XN 1000 hematology analyzer. Observed",
      "pre-dose ANC peaked at -18 h (1:00 PM, 6341 +/- 1490 cells/uL) and reached nadir",
      "at -22 h (9:00 AM, 4386 +/- 1010 cells/uL); observed counts at t = -24, 0, and",
      "336 h were 4965 +/- 1342, 5034 +/- 1204, and 5300 +/- 1419 cells/uL (Krzyzanski",
      "2021 Methods and Results)."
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

    # ---- Neutrophil PD parameters (Krzyzanski 2021 Table 3, Eqs. 13-18) ----
    # Note: Table 3 misprints ng/L for ng/mL on SC50ANCDEX and SC50ANCBET;
    # Table 7 and Figure 10 simulations confirm ng/mL.
    le0 <- log(4900)
    label("Mean circadian baseline ANC a0ANC (cells/uL)") # Table 3 'a0ANC' = 4900 (RSE 3.1%)
    le0_anc_fourier_cos1 <- log(112)
    label("Cosine coefficient of 24-h ANC baseline harmonic a1ANC (cells/uL)") # Table 3 'a1ANC' = 112 (RSE 28.3%)
    le0_anc_fourier_sin1 <- log(178)
    label("Sine coefficient of 24-h ANC baseline harmonic b1ANC (cells/uL)") # Table 3 'b1ANC' = 178 (RSE 21.1%)
    e0_anc_fourier_cos2 <- -237
    label("Cosine coefficient of 12-h ANC baseline harmonic a2ANC (cells/uL)") # Table 3 'a2ANC' = -237 (RSE 11.1%); negative, kept linear
    e0_anc_fourier_sin2 <- -59.7
    label("Sine coefficient of 12-h ANC baseline harmonic b2ANC (cells/uL)") # Table 3 'b2ANC' = -59.7 (RSE 53.3%); negative, kept linear
    lkout <- log(0.0924)
    label("First-order neutrophil removal rate constant koutANC (1/h)") # Table 3 'koutANC' = 0.0924 (RSE 3.7%)
    lsc50_dex <- log(4.92)
    label("Plasma dexamethasone SC50 for ANC production stimulation (ng/mL)") # Table 3 'SC50ANCDEX' = 4.92 (RSE 10%)
    lsc50_bet <- log(13.5)
    label("Plasma betamethasone SC50 for ANC production stimulation (ng/mL)") # Table 3 'SC50ANCBET' = 13.5 (RSE 8.9%)
    lsmax_dex <- log(2.44)
    label("Maximum fractional stimulation of ANC production by dexamethasone SmaxANCDEX (unitless)") # Table 3 'SmaxANCDEX' = 2.44 (RSE 6.6%)
    lsmax_bet <- log(2.91)
    label("Maximum fractional stimulation of ANC production by betamethasone SmaxANCBET (unitless)") # Table 3 'SmaxANCBET' = 2.91 (RSE 6.3%)

    # ---- Inter-individual variability (Table 3) ----------------------------
    # IIV variance for b1ANC was fixed at 0 (Table 3 '0*') and is omitted.
    etale0 ~ 0.0277 # Table 3 'a0ANC' IIV omega^2 = 0.0277 (RSE 27.0%, 16.6% CV)
    etale0_anc_fourier_cos1 ~ 0.581 # Table 3 'a1ANC' IIV omega^2 = 0.581 (RSE 50.8%, 76.2% CV)
    etae0_anc_fourier_cos2 ~ 0.135 # Table 3 'a2ANC' IIV omega^2 = 0.135 (RSE 58.0%, 37.7% CV); applied multiplicatively as a2 * exp(etaa2)
    etae0_anc_fourier_sin2 ~ 1.12 # Table 3 'b2ANC' IIV omega^2 = 1.12 (RSE 51.0%, 103% CV); applied multiplicatively as b2 * exp(etab2)
    etalkout ~ 0.0316 # Table 3 'koutANC' IIV omega^2 = 0.0316 (RSE 41.8%, 17.8% CV)
    etalsc50_dex ~ 0.156 # Table 3 'SC50ANCDEX' IIV omega^2 = 0.156 (RSE 55.6%, 39.5% CV)
    etalsc50_bet ~ 0.114 # Table 3 'SC50ANCBET' IIV omega^2 = 0.114 (RSE 67.9%, 37.8% CV)
    etalsmax_dex ~ 0.0454 # Table 3 'SmaxANCDEX' IIV omega^2 = 0.0454 (RSE 39.9%, 21.3% CV)
    etalsmax_bet ~ 0.0439 # Table 3 'SmaxANCBET' IIV omega^2 = 0.0439 (RSE 58.3%, 21.0% CV)

    # ---- Between-occasion variability (Table 3; Eqs. 17-18) ----------------
    # Shared BOV across 3 occasions (OCC = 1, 2, 3); occasions 2-3 fixed to
    # match occasion 1 (NONMEM OMEGA BLOCK(1) SAME). BOV on a1ANC, a2ANC, and
    # b2ANC was fixed at 0 (Table 3 '0*') and is omitted.
    etaiov_le0_1 ~ 0.134 # Table 3 'a0ANC' BOV omega^2 = 0.134 (RSE 8.7%, 36.6% CV)
    etaiov_le0_2 ~ fixed(0.134) # Table 3 'a0ANC' BOV shared across occasions
    etaiov_le0_3 ~ fixed(0.134) # Table 3 'a0ANC' BOV shared across occasions
    etaiov_le0_anc_fourier_sin1_1 ~ 0.539 # Table 3 'b1ANC' BOV omega^2 = 0.539 (RSE 14.0%, 73.4% CV)
    etaiov_le0_anc_fourier_sin1_2 ~ fixed(0.539) # Table 3 'b1ANC' BOV shared across occasions
    etaiov_le0_anc_fourier_sin1_3 ~ fixed(0.539) # Table 3 'b1ANC' BOV shared across occasions

    # ---- Residual error (Eq. 7; Table 3) -----------------------------------
    # Additive on log(ANC), i.e., lnorm(expSd) with expSd = sqrt(0.0271).
    expSd_anc <- sqrt(0.0271)
    label("Residual error SD on log absolute neutrophil count (unitless)") # Table 3 sigma^2 = 0.0271 (RSE 6.6%)
  })

  model({
    # ---- 1. Occasion multiplexing for BOV (Eqs. 17-18) ---------------------
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_e0 <- oc1 * etaiov_le0_1 + oc2 * etaiov_le0_2 + oc3 * etaiov_le0_3
    iov_e0_anc_fourier_sin1 <- oc1 * etaiov_le0_anc_fourier_sin1_1 + oc2 * etaiov_le0_anc_fourier_sin1_2 + oc3 * etaiov_le0_anc_fourier_sin1_3

    # ---- 2. PK parameters switched by TRT_BETAMETHASONE --------------------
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

    # ---- 3. Neutrophil PD parameters (Eqs. 13-18) --------------------------
    e0 <- exp(le0 + etale0 + iov_e0)
    e0_anc_fourier_cos1 <- exp(le0_anc_fourier_cos1 + etale0_anc_fourier_cos1)
    e0_anc_fourier_sin1 <- exp(le0_anc_fourier_sin1 + iov_e0_anc_fourier_sin1)
    e0_anc_fourier_cos2_i <- e0_anc_fourier_cos2 * exp(etae0_anc_fourier_cos2)
    e0_anc_fourier_sin2_i <- e0_anc_fourier_sin2 * exp(etae0_anc_fourier_sin2)
    kout <- exp(lkout + etalkout)
    sc50_dex <- exp(lsc50_dex + etalsc50_dex)
    sc50_bet <- exp(lsc50_bet + etalsc50_bet)
    sc50 <- sc50_bet * TRT_BETAMETHASONE + sc50_dex * (1 - TRT_BETAMETHASONE)
    smax_dex <- exp(lsmax_dex + etalsmax_dex)
    smax_bet <- exp(lsmax_bet + etalsmax_bet)
    smax <- smax_bet * TRT_BETAMETHASONE + smax_dex * (1 - TRT_BETAMETHASONE)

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

    # ---- 5. Neutrophil ODE (Eqs. 13-16) ------------------------------------
    w1 <- 2 * pi / 24
    w2 <- 4 * pi / 24
    h1 <- e0_anc_fourier_cos1 * cos(w1 * t) + e0_anc_fourier_sin1 * sin(w1 * t)
    h2 <- e0_anc_fourier_cos2_i * cos(w2 * t) + e0_anc_fourier_sin2_i * sin(w2 * t)
    dh1dt <- -w1 * e0_anc_fourier_cos1 * sin(w1 * t) + w1 * e0_anc_fourier_sin1 * cos(w1 * t)
    dh2dt <- -w2 * e0_anc_fourier_cos2_i * sin(w2 * t) + w2 * e0_anc_fourier_sin2_i * cos(w2 * t)
    anc_bas <- e0 + h1 + h2
    kin_anc <- dh1dt + dh2dt + kout * anc_bas

    d/dt(anc) <- kin_anc * (1 + smax * Cc / (sc50 + Cc)) - kout * anc
    anc(0) <- e0 + e0_anc_fourier_cos1 + e0_anc_fourier_cos2_i

    # ---- 6. Observation and residual error (Eq. 7) -------------------------
    anc ~ lnorm(expSd_anc)
  })
}
