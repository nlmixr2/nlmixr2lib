deRouw_2021_pemetrexed <- function() {
  description <- "Three-compartment population PK model for intravenous pemetrexed in adult cancer patients with a wide range of renal function (de Rouw 2021), with total clearance the sum of an allometrically weight-scaled non-renal clearance and a renal clearance linear in the BSA-de-indexed CKD-EPI eGFR (mL/min) centred at 75 mL/min; volumes (exponent 1) and intercompartmental clearances (exponent 0.75) scaled to 70 kg. The 10-minute infusion duration is part of the model (dose records need rate = -2)."
  reference <- "de Rouw N, Boosman RJ, Huitema ADR, Hilbrands LB, Svensson EM, Derijks HJ, van den Heuvel MM, Burger DM, ter Heine R. Rethinking the Application of Pemetrexed for Patients with Renal Impairment: A Pharmacokinetic Analysis. Clin Pharmacokinet. 2021;60(5):649-654. doi:10.1007/s40262-020-00972-1"
  vignette <- "deRouw_2021_pemetrexed"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine-based CKD-EPI estimated glomerular filtration rate, de-indexed to the patient's Du Bois body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "RAW, NOT BSA-normalized (mL/min, not mL/min/1.73 m^2). Supplement section 1.1: 'we calculated the individual eGFR for each individual by multiplying the calculated normalized eGFR by (BSA/1.73), where BSA is the calculated body surface area of the respective individual using the DuBois & DuBois formula'. Enters the renal arm linearly, CLR x CKD-EPI / 75, with 75 mL/min the dataset median used in the NONMEM code (Table 1 prints 73.4 mL/min, range 14.4-145.6). The renal arm is not weight-scaled because the eGFR already carries body size.",
      source_name = "CKDEPI"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to 70 kg: exponent 0.75 on the non-renal clearance and both intercompartmental clearances, exponent 1 on all three volumes (supplement section 1.1 and NONMEM $PK ALLOCL / ALLOV). Cohort median 79.3 kg (range 48.1-124.3), Table 1.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 47,
    n_studies = 1,
    n_observations = 548,
    age_range = "25-79 years (median 62)",
    weight_range = "48.1-124.3 kg (median 79.3)",
    bsa_range = "1.44-2.47 m^2 (median 1.95)",
    sex_female_pct = 23,
    disease_state = "adult cancer patients in the manufacturer's phase I renal-impairment study of pemetrexed (Mita et al.)",
    dose_range = "500 mg/m^2 median (range 150-600 mg/m^2) as a 10-minute intravenous infusion",
    renal_function = "CKD-EPI eGFR (BSA-de-indexed) median 73.4 mL/min (range 14.4-145.6); 5 patients below 45 mL/min. Cockcroft-Gault CRCL median 69.4 mL/min (range 16.8-202.4). Table 1.",
    regions = "Data obtained from the manufacturer through the Clinical Study Data Request platform",
    notes = "Rich sampling over 0-72 h after the dose. Aspirin and other NSAIDs were withheld around dosing. Baseline characteristics are Table 1; 36 of 47 patients (77%) were male."
  )

  ini({
    # Final estimates from the NONMEM control stream at the end of the
    # supplement ($THETA / $OMEGA / $SIGMA), which agree with Table S1
    # 'CKD-EPI (final model)' and the main-text Results to the printed digits.
    # Time is in hours (D1 = 0.16667 h = 10 min), so Q and Q2 are in L/h;
    # Table S1 labels them 'mL/min', which is inconsistent with the code.
    lcl_nonrenal <- log(0.664); label("Non-renal clearance CLNR for 70 kg (L/h)") # $THETA(1) 0.664 'CL BASE'; Table S1 final 0.66 L/h [0.24-1.13]
    lcl_renal <- log(3.42); label("Renal clearance CLR at CKD-EPI eGFR 75 mL/min (L/h)") # $THETA(2) 3.42 'CL RENAL'; Table S1 final 3.42 L/h [2.80-3.99]
    lvc <- log(6.7); label("Central volume V1 for 70 kg (L)") # $THETA(3) 6.7; Table S1 final 6.70 L
    lq <- log(6.56); label("Intercompartmental clearance Q (central-peripheral1) for 70 kg (L/h)") # $THETA(4) 6.56; Table S1 final Q1 6.56
    lvp <- log(8.01); label("First peripheral volume V2 for 70 kg (L)") # $THETA(5) 8.01; Table S1 final 8.01 L
    lq2 <- log(0.0415); label("Intercompartmental clearance Q2 (central-peripheral2) for 70 kg (L/h)") # $THETA(6) 0.0415; Table S1 final Q2 0.04
    lvp2 <- log(1.23); label("Second peripheral volume V3 for 70 kg (L)") # $THETA(7) 1.23; Table S1 final 1.23 L

    crcl_ref <- fixed(75); label("Reference CKD-EPI eGFR for the renal clearance (mL/min)") # $PK TVCL = CLBASE + CLRENAL * (CKDEPI/75); supplement 1.1 '75 is the median CKD-EPI'
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CLNR, Q and Q2 (unitless)") # $PK ALLOCL = (WT/70)**0.75; supplement 1.1
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V1, V2 and V3 (unitless)") # $PK ALLOV = (WT/70); supplement 1.1
    ld1 <- fixed(log(0.16667)); label("Infusion duration D1 (h)") # $PK D1 = 0.16667 (10 min)

    # IIV as omega^2; Table S1 reports sqrt(omega^2) x 100 (0.0442 -> 21.0%).
    etalcl ~ 0.0442 # $OMEGA 0.0442 'IIV CL'; Table S1 final 21.0%
    etalvc + etalvp + etalvp2 ~ c(
      0.110,
      0.035, 0.102,
      0.097, 0.095, 0.219
    ) # $OMEGA BLOCK(3) V1 / V2 / V3; Table S1 final 33.2 / 31.9 / 46.8 %, correlations 33.2 / 62.6 / 63.4 %

    propSd <- 0.2352; label("Proportional residual error (fraction)") # $SIGMA 0.0553 = 0.2352^2; Table S1 final 23.5%
  })

  model({
    # Total clearance: weight-scaled non-renal arm plus renal arm linear in the
    # absolute CKD-EPI eGFR; IIV on the total ($PK TVCL / CL = TVCL*EXP(ETA(1))).
    cl_nonrenal <- exp(lcl_nonrenal) * (WT / 70)^cov_wt_cl
    cl_renal <- exp(lcl_renal) * (CRCL / crcl_ref)
    cl <- (cl_nonrenal + cl_renal) * exp(etalcl)

    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc
    vp2 <- exp(lvp2 + etalvp2) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    q2 <- exp(lq2) * (WT / 70)^cov_wt_cl

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Model-defined 10-minute infusion ($PK D1); dose with rate = -2.
    d1 <- exp(ld1)
    dur(central) <- d1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
