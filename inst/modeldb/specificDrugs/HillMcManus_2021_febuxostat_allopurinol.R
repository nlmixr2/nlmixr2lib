HillMcManus_2021_febuxostat_allopurinol <- function() {
  description <- "Semi-mechanistic PKPD clinical-trial-simulation model of serum uric acid lowering by febuxostat 80-120 mg or allopurinol 300-600 mg once daily in gout: 2-compartment febuxostat PK, 1-compartment apparent oxypurinol PK after allopurinol dosing, and a 4-compartment xanthine / uric-acid indirect-response system (Hill-McManus 2021)"
  reference <- "Hill-McManus D, Hughes DA. Combining Model-Based Clinical Trial Simulation, Pharmacoeconomics, and Value of Information to Optimize Trial Design. CPT Pharmacometrics Syst Pharmacol. 2021;10(1):75-83. doi:10.1002/psp4.12579. Xanthine / uric-acid system parameters from Hill-McManus D, Marshall S, Soto E, Lane S, Hughes DA. Impact of non-adherence and flare resolution on the cost effectiveness of treatments for gout: application of a linked pharmacometric/pharmacoeconomic model. Value Health. 2018;21(12):1373-1381. doi:10.1016/j.jval.2018.06.002 (Supplementary Table 7)"
  vignette <- "HillMcManus_2021_febuxostat_allopurinol"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/dL"
  )
  dosing <- c("depot_febx", "depot_oxy")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Additive modifier of febuxostat CL/F (theta_WT = 0.155 (dL/h) per kg, no reference subtraction); power modifier of apparent oxypurinol CL/F (exponent 0.74, reference 70 kg) and linear scaling of apparent oxypurinol V/F (WT / 70). Supplement Tables 2-3 and the subject-specific parameter equations beneath them. Simulated cohort: log-normal around 100 kg (supplement Table 1).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, raw mL/min, not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Additive modifier of febuxostat CL/F (theta_CRCL = 0.142 (dL/h) per mL/min, no reference subtraction) and power modifier of apparent oxypurinol CL/F (exponent 0.587, reference 100). The supplement Table 2 prints the reference as '100 dL/h'; the exponent and reference are those of Wright 2016 (oxypurinol CL normalised to 6 L/h = 100 mL/min), so the reference is read as 100 mL/min. The 2021 paper does not print how CrCl was derived from the sampled age and weight; the predecessor cost-effectiveness analysis (Hill-McManus 2018 Value Health, ref 31) used Cockcroft-Gault reduced by 15 mL/min with values below 30 mL/min excluded.",
      source_name = "CRCL"
    ),
    URIC_ACID = list(
      description = "Baseline (pretreatment) serum uric acid concentration",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline. Sets the subject's baseline serum urate amount BUA = URIC_ACID * VUA_i, which in turn sets the urate-formation rate constant k1 = k3 * BUA / (BX * r) so that the drug-free system sits at this baseline. Simulated cohort: log-normal around 8.34 mg/dL (supplement Table 1); the trial designs apply an inclusion threshold of > 6 or > 8 mg/dL (paper Table 1).",
      source_name = "sUA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Sampled as a cohort attribute (log-normal around 60 years, supplement Table 1) and listed in the paper as a PK/PD covariate, but it enters only through creatinine clearance; it is not referenced directly in model(). Supply CRCL instead."
    )
  )

  paper_specific_parameters <- c("bua_ref")

  compartmentData <- list(
    depot_febx = list(analyte = "febuxostat", units = "mg", specimen = "administration site", verified = TRUE),
    central_febx = list(analyte = "febuxostat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_febx = list(analyte = "febuxostat", units = "mg", specimen = "not applicable", verified = TRUE),
    depot_oxy = list(analyte = "allopurinol", units = "mg", specimen = "administration site", verified = TRUE),
    central_oxy = list(analyte = "oxypurinol", units = "mg", specimen = "plasma", verified = TRUE),
    xanthine = list(analyte = "xanthine", units = "mg", specimen = "serum", verified = TRUE),
    urate = list(analyte = "urate", units = "mg", specimen = "serum", verified = TRUE),
    xanthine_urine = list(analyte = "xanthine", units = "mg", specimen = "urine", verified = TRUE),
    urate_urine = list(analyte = "urate", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "Simulated gout cohort: age log-normal around 60 years (omega 0.252)",
    weight_range = "Simulated gout cohort: weight log-normal around 100 kg (omega 0.1)",
    sex_female_pct = NA_real_,
    disease_state = "Simulated phase III trial cohort of patients with gout and hyperuricaemia (baseline sUA log-normal around 8.34 mg/dL; inclusion threshold > 6 or > 8 mg/dL)",
    dose_range = "Febuxostat 80 or 120 mg PO QD; allopurinol 300 or 600 mg PO QD; 182-day trials",
    regions = NA_character_,
    notes = "Clinical-trial-simulation model, not fitted to new data. Hill-McManus 2021 linked previously published models: febuxostat PK (Khosravan 2006, via Hill-McManus 2018 Br J Clin Pharmacol, ref 30), apparent oxypurinol PK after allopurinol dosing (Wright 2016, via Hill-McManus 2018 Value Health, ref 31) and the semi-mechanistic xanthine / uric-acid indirect-response system (ref 30), with the allopurinol indirect-response parameters derived in ref 31 by matching the Wright 2016 direct-effect model. Each simulated trial used 1,000 subjects per arm; parameter values carried a constant-CV uncertainty (20% base case, 5% PK / 10% PD reduced-uncertainty scenario) sampled once per trial replicate. The xanthine / uric-acid system parameters are not reprinted in the 2021 supplement and are taken from ref 31 Supplementary Table 7 (identical to ref 30 Table 1)."
  )

  ini({
    # ============================================================
    # Febuxostat 2-compartment PK, first-order absorption, no lag
    # Hill-McManus 2021 supplement Table 3 (base case; Table 8 for the
    # reduced-uncertainty scenario has the same means). Subject equation
    # beneath Table 3:
    #   CLF_i = (CLF + CRCL_i * theta_CRCL + WT_i * theta_WT) * exp(eta_CLF_i)
    #   KAF_i = KAF * exp(eta_KAF_i)
    # ============================================================
    lcl_febx <- log(49.3); label("Febuxostat apparent clearance intercept CL/F (dL/h)") # Supplement Table 3: CL_F 49.3 dL/h
    lka_febx <- log(13.7); label("Febuxostat absorption rate constant (1/h)") # Supplement Table 3: KA_F 13.7 h^-1
    lvc_febx <- log(322); label("Febuxostat apparent central volume Vc/F (dL)") # Supplement Table 3: VC_F 322 dL
    lvp_febx <- log(222); label("Febuxostat apparent peripheral volume Vp/F (dL)") # Supplement Table 3: VP_F 222 dL
    lq_febx <- log(55.7); label("Febuxostat apparent intercompartmental clearance Q/F (dL/h)") # Supplement Table 3: Q_F 55.7 dL/h
    cov_crcl_cl_febx <- 0.142; label("Additive CrCl effect on febuxostat CL/F ((dL/h)/(mL/min))") # Supplement Table 3: theta_CRCL 0.142
    cov_wt_cl_febx <- 0.155; label("Additive body-weight effect on febuxostat CL/F ((dL/h)/kg)") # Supplement Table 3: theta_WT 0.155

    # ============================================================
    # Apparent oxypurinol 1-compartment PK after oral allopurinol
    # Hill-McManus 2021 supplement Table 2 ('allopurinol (1-compartment
    # model)'). The values are the Wright 2016 oxypurinol estimates
    # (CL/F 1.32 L/h, V/F 41.6 L, Ka 1.09 1/h, CrCl exponent 0.587), which
    # Hill-McManus 2018 Value Health Appendix A describes as the plasma
    # concentration of oxypurinol following administration of allopurinol.
    # Subject equations beneath Table 2:
    #   CLA_i = CLA * (CRCL_i / CRCL_ref)^tau_CRCL * (WT_i / WT_ref)^tau_WT * exp(eta_CL_i)
    #   VCA_i = VCA * (WT_i / WT_ref)
    #   KAA_i = KAA * exp(eta_KA_i)
    # ============================================================
    lcl_oxy <- log(13.2); label("Apparent oxypurinol clearance CL/F at CrCl 100 mL/min and 70 kg (dL/h)") # Supplement Table 2: CL_A 13.2 dL/h
    lvc_oxy <- log(416); label("Apparent oxypurinol volume V/F at 70 kg (dL)") # Supplement Table 2: VC_A 416 dL
    lka_oxy <- log(1.09); label("Absorption rate constant for the allopurinol dose (1/h)") # Supplement Table 2: KA_A 1.09 h^-1
    cov_crcl_cl_oxy <- 0.587; label("Power exponent of CrCl / 100 on apparent oxypurinol CL/F (unitless)") # Supplement Table 2: tau_CRCL 0.587 (CRCL_ref 100)
    cov_wt_cl_oxy <- 0.74; label("Power exponent of WT / 70 on apparent oxypurinol CL/F (unitless)") # Supplement Table 2: tau_WT 0.74 (WT_ref 70 kg)
    cov_wt_vc_oxy <- fixed(1); label("Power exponent of WT / 70 on apparent oxypurinol V/F (unitless)") # Supplement equation VCA_i = VCA * (WT_i / WT_ref): linear, no exponent printed

    # ============================================================
    # Xanthine / uric-acid system (not reprinted in the 2021 supplement;
    # Hill-McManus 2018 Value Health Supplementary Table 7, 'System PD
    # Parameter', identical to Hill-McManus 2018 Br J Clin Pharmacol
    # Table 1). VUA is the 2021 cohort-recruitment mean (supplement
    # Table 1, mu_VUA 154 dL) and varies between subjects (etalvua).
    # The baseline urate amount is per subject: BUA = URIC_ACID * VUA_i.
    # ============================================================
    rbase_xanthine <- 8.94; label("Baseline amount of xanthine in serum BX (mg)") # Value Health 2018 Suppl. Table 7: BX 8.94 mg (Estimated)
    v_xanthine <- 333; label("Volume of xanthine distribution VX (dL)") # Value Health 2018 Suppl. Table 7: VX 333 dL (Estimated)
    cl_renal_x <- fixed(10.6); label("Renal clearance of xanthine CLX (dL/h)") # Value Health 2018 Suppl. Table 7: CLX 10.6 dL/h (Literature)
    lv_urate <- log(154); label("Volume of uric acid distribution VUA (dL)") # Supplement Table 1: mu_VUA 154 dL (= Value Health 2018 Suppl. Table 7 VUA 154)
    cl_renal_ua <- fixed(4.11); label("Renal clearance of uric acid CLUA in a subject with the reference urate amount (dL/h)") # Value Health 2018 Suppl. Table 7: CLUA 4.11 dL/h (Literature)
    bua_ref <- fixed(703); label("Reference (healthy-subject) baseline amount of uric acid BUA (mg)") # Value Health 2018 Suppl. Table 7: BUA 703 mg (Estimated); under-excreter scaling of CLUA by BUA_ref / BUA_i as in Hill-McManus 2018 Br J Clin Pharmacol

    # ============================================================
    # Allopurinol (oxypurinol) PD: sigmoid inhibition with a shared Hill
    # coefficient. Supplement section 1.3:
    #   INH1 = 1 - IMAX_A * C_A^lambda / (IC50_1A^lambda + C_A^lambda)  (on k1, xanthine -> UA)
    #   INH2 = 1 - IMAX_A * C_A^lambda / (IC50_2A^lambda + C_A^lambda)  (on k0, xanthine production)
    # ============================================================
    imax_oxy <- fixed(0.7231); label("Maximum fractional inhibition by oxypurinol IMAX_A (unitless)") # Supplement Table 4: IMAX_A 0.7231 (CV 0, no uncertainty)
    lic50_1_oxy <- log(0.0129); label("Oxypurinol IC50 of INH1 on xanthine-to-urate conversion k1 (mg/dL)") # Supplement Table 4: IC50_1A 0.0129 mg/dL
    lic50_2_oxy <- log(1.5068); label("Oxypurinol IC50 of INH2 on xanthine production k0 (mg/dL)") # Supplement Table 4: IC50_2A 1.5068 mg/dL
    lhill_oxy <- log(1.3652); label("Hill coefficient of the oxypurinol inhibition functions (unitless)") # Supplement Table 4: lambda 1.3652

    # ============================================================
    # Febuxostat PD. Supplement section 1.3:
    #   INH1  = 1 - IMAX_F * C_F / (IC50_1F + C_F)  (on k1)
    #   INH2  = 1 - IMAX_F * C_F / (IC50_2F + C_F)  (on k0)
    #   STIM1 = 1 + EMAX * C_F / (EC50 + C_F)       (on k2, xanthine renal excretion)
    # ============================================================
    emax_febx <- fixed(3); label("Febuxostat maximum stimulation of xanthine renal excretion EMAX (unitless)") # Supplement Table 5: EMAX 3 (CV 0)
    lec50_febx <- log(0.001); label("Febuxostat EC50 of STIM1 on xanthine renal excretion (mg/dL)") # Supplement Table 5: EC50 0.001 mg/dL
    imax_febx <- fixed(1); label("Febuxostat maximum fractional inhibition IMAX_F (unitless)") # Supplement Table 5: IMAX_F 1 (CV 0)
    lic50_1_febx <- log(0.0011); label("Febuxostat IC50 of INH1 on xanthine-to-urate conversion k1 (mg/dL)") # Supplement Table 5: IC50_1F 0.0011 mg/dL
    lic50_2_febx <- log(0.132); label("Febuxostat IC50 of INH2 on xanthine production k0 (mg/dL)") # Supplement Table 5: IC50_2F 0.132 mg/dL

    # ============================================================
    # Between-subject variability. The supplement writes eta_X ~ N(0, omega_X)
    # in the same notation as LogNormal(A, B) with B a standard deviation,
    # and the cohort-attribute omegas (age 0.252, weight 0.1, sUA 0.258) are
    # plausible only as log-scale SDs, so every printed omega is read as a
    # log-scale SD and its variance omega^2 is encoded here. Reading the
    # omegas as variances instead under-predicts the febuxostat response
    # rates of the paper's Table 3 by 10-15 percentage points. The febuxostat
    # PK values 0.033 and 1.41 equal log(1 + CV^2) of the upstream CVs
    # (18.3% and 176%); they are nonetheless kept here as printed, as SDs,
    # because the febuxostat PK variability barely moves the sUA response.
    # ============================================================
    etalcl_febx ~ 0.001089 # Supplement Table 3: omega_CL_F 0.033 -> 0.033^2
    etalka_febx ~ 1.9881 # Supplement Table 3: omega_KA_F 1.41 -> 1.41^2
    etalcl_oxy ~ 0.063504 # Supplement Table 2: omega_CL_A 0.252 -> 0.252^2
    etalka_oxy ~ 0.346921 # Supplement Table 2: omega_KA_A 0.589 -> 0.589^2
    etalic50_1_oxy ~ 0.04 # Supplement Table 4: omega_IC50_1A 0.2 -> 0.2^2
    etalic50_2_oxy ~ 0.04 # Supplement Table 4: omega_IC50_2A 0.2 -> 0.2^2
    etalic50_1_febx ~ 0.04 # Supplement Table 5: omega_IC50_1F 0.2 -> 0.2^2
    etalic50_2_febx ~ 0.04 # Supplement Table 5: omega_IC50_2F 0.2 -> 0.2^2
    etalv_urate ~ 0.01 # Supplement Table 1: omega_VUA 0.1 -> 0.1^2
  })

  model({
    # Covariate reference values (supplement Table 2)
    ref_crcl <- 100
    ref_wt <- 70

    # --- Febuxostat PK ---
    cl_febx <- (exp(lcl_febx) + cov_crcl_cl_febx * CRCL + cov_wt_cl_febx * WT) * exp(etalcl_febx)
    ka_febx <- exp(lka_febx + etalka_febx)
    vc_febx <- exp(lvc_febx)
    vp_febx <- exp(lvp_febx)
    q_febx <- exp(lq_febx)
    kel_febx <- cl_febx / vc_febx
    k12_febx <- q_febx / vc_febx
    k21_febx <- q_febx / vp_febx

    # --- Apparent oxypurinol PK after allopurinol ---
    cl_oxy <- exp(lcl_oxy + etalcl_oxy) * (CRCL / ref_crcl)^cov_crcl_cl_oxy * (WT / ref_wt)^cov_wt_cl_oxy
    vc_oxy <- exp(lvc_oxy) * (WT / ref_wt)^cov_wt_vc_oxy
    ka_oxy <- exp(lka_oxy + etalka_oxy)
    kel_oxy <- cl_oxy / vc_oxy

    d/dt(depot_febx) <- -ka_febx * depot_febx
    d/dt(central_febx) <- ka_febx * depot_febx - kel_febx * central_febx - k12_febx * central_febx + k21_febx * peripheral1_febx
    d/dt(peripheral1_febx) <- k12_febx * central_febx - k21_febx * peripheral1_febx
    d/dt(depot_oxy) <- -ka_oxy * depot_oxy
    d/dt(central_oxy) <- ka_oxy * depot_oxy - kel_oxy * central_oxy

    Cc_febx <- central_febx / vc_febx
    Cc_oxy <- central_oxy / vc_oxy

    # --- Drug functions (supplement section 1.3) ---
    ic50_1_oxy <- exp(lic50_1_oxy + etalic50_1_oxy)
    ic50_2_oxy <- exp(lic50_2_oxy + etalic50_2_oxy)
    hill_oxy <- exp(lhill_oxy)
    ic50_1_febx <- exp(lic50_1_febx + etalic50_1_febx)
    ic50_2_febx <- exp(lic50_2_febx + etalic50_2_febx)
    ec50_febx <- exp(lec50_febx)

    # max(Cc_oxy, 0): past washout, integration noise can take the concentration
    # slightly negative, where the non-integer Hill power is NaN.
    cc_oxy_pos <- max(Cc_oxy, 0)
    inh1_oxy <- 1 - imax_oxy * cc_oxy_pos^hill_oxy / (ic50_1_oxy^hill_oxy + cc_oxy_pos^hill_oxy)
    inh2_oxy <- 1 - imax_oxy * cc_oxy_pos^hill_oxy / (ic50_2_oxy^hill_oxy + cc_oxy_pos^hill_oxy)
    inh1_febx <- 1 - imax_febx * Cc_febx / (ic50_1_febx + Cc_febx)
    inh2_febx <- 1 - imax_febx * Cc_febx / (ic50_2_febx + Cc_febx)
    stim1 <- 1 + emax_febx * Cc_febx / (ec50_febx + Cc_febx)

    # Each trial arm receives one drug; the drug-free function of the other
    # drug is exactly 1, so the products reduce to the printed single-drug
    # equations.
    inh1 <- inh1_oxy * inh1_febx
    inh2 <- inh2_oxy * inh2_febx

    # --- System rate constants at the drug-free steady state ---
    # r = M_UA / M_X (Value Health 2018 Appendix A: 168.1103 / 152.1109)
    r_ua_x <- 168.1103 / 152.1109
    v_urate <- exp(lv_urate + etalv_urate)
    bua <- URIC_ACID * v_urate
    k2 <- cl_renal_x / v_xanthine
    # Hyperuricaemia as renal under-excretion: urate clearance falls in
    # proportion to the raised baseline (Hill-McManus 2018 Br J Clin
    # Pharmacol phenotype scaling), so k1 stays at its healthy value and the
    # fractional sUA reduction does not depend on the baseline. The 2021
    # supplement prints k3 = CLUA / VUA without this factor; with it the model
    # reproduces the paper's Table 3 response rates (see the vignette).
    k3 <- cl_renal_ua * (bua_ref / bua) / v_urate
    k1 <- k3 * bua / (rbase_xanthine * r_ua_x)
    k0 <- k1 * rbase_xanthine + k2 * rbase_xanthine

    d/dt(xanthine) <- k0 * inh2 - k1 * inh1 * xanthine - k2 * stim1 * xanthine
    d/dt(urate) <- k1 * inh1 * xanthine * r_ua_x - k3 * urate
    d/dt(xanthine_urine) <- k2 * stim1 * xanthine
    d/dt(urate_urine) <- k3 * urate

    xanthine(0) <- rbase_xanthine
    urate(0) <- bua

    sUA <- urate / v_urate
    sX <- xanthine / v_xanthine
  })
}
