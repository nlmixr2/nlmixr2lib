Krzyzanski_2021_corticosteroids_basophils <- function() {
  description <- paste(
    "Population pharmacodynamic precursor-pool indirect-response model for absolute blood",
    "basophil counts after single 6 mg intramuscular or oral doses of dexamethasone",
    "phosphate (DEX-P), betamethasone phosphate (BET-P), or 1:1 betamethasone",
    "phosphate/acetate IM suspension (BET-PA, Celestone) in healthy nonpregnant Indian",
    "women (Krzyzanski 2021, Table 2, Eqs. 8-12). Corticosteroids inhibit first-order",
    "basophil release from the bone-marrow precursor pool to blood (Imax = 1, drug-specific",
    "IC50 for DEX vs BET), producing transient depletion followed by a post-nadir rebound.",
    "No circadian baseline rhythm. Embeds fixed typical two-compartment PK parameters from",
    "the companion PK models (Krzyzanski_2021_dexamethasone and",
    "Krzyzanski_2021_betamethasone) switched by TRT_BETAMETHASONE."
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
        "PK parameters from Krzyzanski 2021a and drug-specific basophil IC50",
        "(Table 2: IC50BASODEX = 4.34 ng/mL, IC50BASOBET = 6.66 ng/mL)."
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
    precursor = list(
      analyte = "basophil bone-marrow precursor pool",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    blood_basophils = list(
      analyte = "basophils",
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
      "basophils were counted on a Sysmex XN 1000 hematology analyzer in increments of",
      "10 cells/uL (range 0-130 cells/uL, treated as continuous data). Individual",
      "average baseline counts ranged 13-61 cells/uL with no detected circadian rhythm",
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

    # ---- Basophil PD parameters (Krzyzanski 2021 Table 2, Eqs. 8-12) -------
    # Note: Table 2 misprints ng/L for ng/mL on IC50BASODEX and IC50BASOBET;
    # Table 7 and Figure 7 simulations confirm ng/mL.
    lrbase <- log(31.4)
    label("Baseline blood basophil count BASO0 (cells/uL)") # Table 2 'BASO0' = 31.4 (RSE 6.3%)
    lkout_precursor <- log(0.0463)
    label("First-order basophil precursor release rate constant kp (1/h)") # Table 2 'kp' = 0.0463 (RSE 20.7%)
    lkout <- log(0.137)
    label("First-order blood basophil removal rate constant koutBASO (1/h)") # Table 2 'koutBASO' = 0.137 (RSE 7.2%)
    lic50_dex <- log(4.34)
    label("Plasma dexamethasone IC50 for basophil release inhibition (ng/mL)") # Table 2 'IC50BASODEX' = 4.34 (RSE 25.3%)
    lic50_bet <- log(6.66)
    label("Plasma betamethasone IC50 for basophil release inhibition (ng/mL)") # Table 2 'IC50BASOBET' = 6.66 (RSE 22.1%)
    imax <- fixed(1)
    label("Maximum fractional inhibition of basophil release ImaxBASO (fraction)") # Table 2 'ImaxBASODEX' = 1.0*, 'ICmaxBASOBET' (typo for ImaxBASOBET) = 1.0*

    # ---- Inter-individual variability (Table 2) ----------------------------
    # Variances for kp and koutBASO were fixed at 0 (Table 2 '0*') and are
    # omitted so OMEGA remains positive definite.
    etalrbase ~ 0.148 # Table 2 'BASO0' omega^2 = 0.148 (RSE 18.9%, 38.5% CV)
    etalic50_dex ~ 0.820 # Table 2 'IC50BASODEX' omega^2 = 0.820 (RSE 38.7%, 90.6% CV)
    etalic50_bet ~ 0.373 # Table 2 'IC50BASOBET' omega^2 = 0.373 (RSE 35.4%, 61.1% CV)

    # ---- Residual error (Eq. 12; Table 2) ----------------------------------
    # Constant additive error on untransformed basophil counts; SD = sqrt(71.9).
    addSd_blood_basophils <- sqrt(71.9)
    label("Additive residual error SD on blood basophil count (cells/uL)") # Table 2 sigma_BASO^2 = 71.9 (cells/uL)^2 (RSE 7.6%)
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

    # ---- 2. Basophil PD parameters (Eqs. 8-11) -----------------------------
    rbase <- exp(lrbase + etalrbase)
    kout_precursor <- exp(lkout_precursor)
    kout <- exp(lkout)
    ic50_dex <- exp(lic50_dex + etalic50_dex)
    ic50_bet <- exp(lic50_bet + etalic50_bet)
    ic50 <- ic50_bet * TRT_BETAMETHASONE + ic50_dex * (1 - TRT_BETAMETHASONE)
    kin_prec <- kout * rbase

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

    # ---- 4. Basophil precursor-pool ODEs (Eqs. 8-10) -----------------------
    inh <- 1 - imax * Cc / (ic50 + Cc)
    d/dt(precursor) <- kin_prec - kout_precursor * inh * precursor
    d/dt(blood_basophils) <- kout_precursor * inh * precursor - kout * blood_basophils

    precursor(0) <- (kout / kout_precursor) * rbase
    blood_basophils(0) <- rbase

    # ---- 5. Observation and residual error (Eq. 12) ------------------------
    blood_basophils ~ add(addSd_blood_basophils)
  })
}
