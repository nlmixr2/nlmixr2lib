deRouw_2022_pemetrexed <- function() {
  description <- "Three-compartment population PK model for intravenous pemetrexed in adult cancer patients receiving pemetrexed with or without cisplatin and hyperhydration (de Rouw 2022), refitting the de Rouw 2021 model to a pooled dataset of 133 patients (981 observations). Total clearance is the sum of an allometrically weight-scaled non-renal clearance and a renal clearance linear in BSA-de-indexed CKD-EPI eGFR (mL/min) centred at 75 mL/min; volumes (exponent 1) and intercompartmental clearances (exponent 0.75) are scaled to 70 kg. Hyperhydration with cisplatin did not significantly alter clearance (P = 0.196) or relevantly alter central volume (+7%, P = 0.002) and was not retained in the final model. Three stratum-specific proportional residual errors are switched by STUDY_DEROUW2022 (1, 2, or 3)."
  reference <- paste(
    "de Rouw N, Derijks HJ, Hilbrands LB, Boosman RJ, Piet B, Koolen SLW, Burgers JA, Dingemans AC, van den Heuvel MM, Hendriks LEL, Aerts JGJV, Croes S, Mathijssen RHJ, Huitema ADR, Burger DM, Biesma B, ter Heine R.",
    "Hyperhydration with cisplatin does not influence pemetrexed exposure.",
    "Br J Clin Pharmacol. 2022;88(2):871-876. doi:10.1111/bcp.15031.",
    "Base three-compartment allometric structure adapted from de Rouw N et al. Clin Pharmacokinet. 2021;60(5):649-654. doi:10.1007/s40262-020-00972-1; see modellib('deRouw_2021_pemetrexed')."
  )
  vignette <- "deRouw_2022_pemetrexed"
  paper_specific_residual_sds <- c("propSdStdy1", "propSdStdy2", "propSdStdy3")
  paper_specific_parameters <- c(
    "propSdStdy1",
    "propSdStdy2",
    "propSdStdy3"
  )

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine-based CKD-EPI estimated glomerular filtration rate, de-indexed to the patient's body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "RAW, NOT BSA-normalized (mL/min, not mL/min/1.73 m^2). Supplement: 'CKD-EPI was the baseline eGFR, corrected for the individual BSA' (i.e., BSA-normalized CKD-EPI multiplied by BSA / 1.73, matching de Rouw 2021). Enters the renal arm linearly, CLR * (CKD-EPI / 75). Table 1 reports BSA-indexed baseline CKD-EPI median 87.9 mL/min/1.73 m^2 (range 7.5-197.3); Discussion reports de-indexed median eGFR 5.7 L/h (95 mL/min).",
      source_name = "CKD-EPI"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to 70 kg: exponent 0.75 on non-renal clearance CLNR and intercompartmental clearances Q1 and Q2, exponent 1 on volumes V1, V2, and V3 (Supplement clearance equation and de Rouw 2021 base model). Weight was collected for each subject (Methods 'Data') but its summary range was not printed in Table 1.",
      source_name = "WT"
    ),
    STUDY_DEROUW2022 = list(
      description = "Residual-error stratum identifier (1, 2, or 3) selecting among the three proportional residual-error estimates in Supplementary Table S1",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Integer 1, 2, or 3 (time-fixed per subject). Supplementary Table S1 lists three unlabelled proportional residual-error variances: stratum 1 = 0.019 (13% RSE; SD 0.1378), stratum 2 = 0.029 (18% RSE; SD 0.1703), stratum 3 = 0.064 (8% RSE; SD 0.2530). The paper pools four datasets (NL6889, NCT03655821/NCT03656549, PERSONAL, Manufacturer Phase I) and does not specify the mapping of strata 1-3 to datasets/assays; stratum 3 closely matches the Manufacturer Phase I sigma^2 = 0.0553 in deRouw_2021_pemetrexed.",
      source_name = "Residual prop. error 1/2/3"
    )
  )

  covariatesDataExcluded <- list(
    HYDRA1 = list(
      description = "Binary indicator of cisplatin co-administration with hyperhydration regimen (1 = hyperhydration, 0 = no hyperhydration)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Primary covariate evaluated in de Rouw 2022 (36 of 140 dosing events with hyperhydration vs 104 without; Table 1, Fig S2 facet label 'HYDRA1'). Tested on CL (unchanged, P = 0.196; posthoc power >99% to detect a +25% change) and on central volume V1 (+7% change, P = 0.002, no reduction in IIV, judged clinically irrelevant and not retained in the final model; main text Results 'PK analysis').",
      source_name = "HYDRA1"
    )
  )

  compartmentData <- list(
    central = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 133,
    n_studies = 4,
    n_observations = 981,
    age_range = "25-82 years (median 65)",
    disease_state = "adult cancer patients treated with pemetrexed monotherapy, carboplatin, or cisplatin plus hyperhydration",
    dose_range = "130-610 mg/m^2 (median 500 mg/m^2) intravenous infusion",
    renal_function = "Baseline CKD-EPI eGFR median 87.9 mL/min/1.73 m^2 (range 7.5-197.3; Table 1); de-indexed median eGFR 5.7 L/h (95 mL/min; Discussion).",
    co_medication = "36 of 140 dosing events (25.7%) combined with cisplatin and hyperhydration (2000-6000 mL NaCl 0.9% or glucose 2.5%-NaCl 0.45% over 4-18 h); 104 events (74.3%) monotherapy or with carboplatin without hyperhydration (Table 1).",
    notes = "Pooled dataset of 133 individuals with 140 dose events and 981 paired plasma concentrations across NL6889 (n=4, 5 events), NCT03655821/NCT03656549 (n=67, 68 events), PERSONAL (n=15, 19 events), and Manufacturer Phase I (n=47, 48 events). Baseline demographics are in Table 1; body weight, height, BSA, and sex were recorded in the dataset (Methods 'Data') but not summarised in Table 1."
  )

  ini({
    # Final estimates from Supplementary Table S1 (NONMEM V7.4 refit of de Rouw
    # 2021 three-compartment model). Time is in hours, volumes in L, clearances
    # in L/h. Supplementary Table S1 labels Q1 and Q2 'mL/min', repeating the
    # same table-template unit typo present in de Rouw 2021 Table S1; both are
    # L/h as verified against the de Rouw 2021 control stream and Figure S2.
    lcl_nonrenal <- log(0.79); label("Non-renal clearance CLNR for 70 kg (L/h)") # Supplement Table S1 'CLnon-renal (L/h)' = 0.79 (24% RSE); main text Results
    lcl_renal <- log(3.32); label("Renal clearance CLR at CKD-EPI eGFR 75 mL/min (L/h)") # Supplement Table S1 'CLrenal (L/h)' = 3.32 (6% RSE); main text Results
    lvc <- log(7.73); label("Central volume V1 for 70 kg (L)") # Supplement Table S1 'V1 (L)' = 7.73 (5% RSE)
    lq <- log(4.81); label("Intercompartmental clearance Q1 (central-peripheral1) for 70 kg (L/h)") # Supplement Table S1 'Q1 (mL/min)' = 4.81 (11% RSE); L/h per de Rouw 2021 code and Fig S2
    lvp <- log(5.92); label("First peripheral volume V2 for 70 kg (L)") # Supplement Table S1 'V2 (L)' = 5.92 (5% RSE)
    lq2 <- log(0.06); label("Intercompartmental clearance Q2 (central-peripheral2) for 70 kg (L/h)") # Supplement Table S1 'Q2 (mL/min)' = 0.06 (13% RSE); L/h per de Rouw 2021 code and Fig S2
    lvp2 <- log(1.17); label("Second peripheral volume V3 for 70 kg (L)") # Supplement Table S1 'V3 (L)' = 1.17 (7% RSE)

    crcl_ref <- fixed(75); label("Reference CKD-EPI eGFR for renal clearance (mL/min)") # Supplement equation CL = CLNR*(WT/70)^0.75 + CLR*(CKD-EPI/75)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CLNR, Q1 and Q2 (unitless)") # Supplement clearance equation (WT/70)^0.75 and de Rouw 2021 base allometry
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V1, V2 and V3 (unitless)") # Supplement allometric scaling adapted from de Rouw 2021 (exponent 1 on volumes)

    # IIV variances on the log scale. Following de Rouw 2021 (where published
    # $OMEGA values match (CV%/100)^2, e.g. 21.0% <-> 0.0442) and de Rouw 2024,
    # each variance is (pct/100)^2 and each off-diagonal covariance is
    # r * (pct_i/100) * (pct_j/100).
    etalcl ~ 0.041616 # Supplement Table S1 'IIVCL (%)' = 20.4; 0.204^2 = 0.041616
    etalvc + etalvp + etalvp2 ~ c(
      0.078961,
      0.012339, 0.136161,
      0.041039, 0.041257, 0.091809
    ) # Supplement Table S1 IIV V1 28.1%, V2 36.9%, V3 30.3% and correlations V1-V2 11.9%, V1-V3 48.2%, V2-V3 36.9%

    # Proportional residual error for the three unlabelled strata in Table S1.
    # Reported numbers (0.019, 0.029, 0.064) are NONMEM $SIGMA variances
    # (comparable to de Rouw 2021 $SIGMA = 0.0553 -> 23.5% SD), converted to SD
    # via sqrt().
    propSdStdy1 <- sqrt(0.019); label("Proportional residual SD for residual-error stratum 1 (fraction)") # Supplement Table S1 'Residual prop. error (%) 1' = 0.019 (13% RSE), variance scale
    propSdStdy2 <- sqrt(0.029); label("Proportional residual SD for residual-error stratum 2 (fraction)") # Supplement Table S1 'Residual prop. error (%) 2' = 0.029 (18% RSE), variance scale
    propSdStdy3 <- sqrt(0.064); label("Proportional residual SD for residual-error stratum 3 (fraction)") # Supplement Table S1 'Residual prop. error (%) 3' = 0.064 (8% RSE), variance scale
  })

  model({
    # Total clearance: weight-scaled non-renal arm plus renal arm linear in the
    # BSA-de-indexed CKD-EPI eGFR; exponential IIV on total clearance.
    cl_nonren <- exp(lcl_nonrenal) * (WT / 70)^cov_wt_cl
    cl_renal <- exp(lcl_renal) * (CRCL / crcl_ref)
    cl <- (cl_nonren + cl_renal) * exp(etalcl)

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

    Cc <- central / vc
    propSd_eff <-
      propSdStdy1 * (STUDY_DEROUW2022 == 1) +
      propSdStdy2 * (STUDY_DEROUW2022 == 2) +
      propSdStdy3 * (STUDY_DEROUW2022 == 3)
    Cc ~ prop(propSd_eff)
  })
}
