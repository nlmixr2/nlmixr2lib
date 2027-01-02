Zhang_2015_zgpdox_cosolvent_rat_pbpk <- function() {
  description <- paste0(
    "Preclinical (rat). PBPK (whole-body, perfusion-limited, 8 compartments, ",
    "coded in MATLAB). Disposition of Z-GP-Dox (an FAP-alpha-activated ",
    "doxorubicin prodrug) after an intravenous bolus (10 mg/kg) of a 45% ",
    "propylene-glycerol cosolvent control solution in male Sprague-Dawley ",
    "rats (Zhang et al. 2015, Int J Nanomedicine, Eqs 1-8 and Table 2). ",
    "Plasma, heart, spleen, intestine, kidney, liver, lung, and remaining ",
    "tissue ('other'); spleen and intestine drain into the liver, and liver, ",
    "heart, kidney, and remaining tissue drain into the lung, which returns to ",
    "plasma at the plasma cardiac output (Qco = 2.69 L/h). Elimination occurs ",
    "via kidney (CLR * Ckd) and liver (CLH * Cli). Deterministic: no ",
    "inter-individual or residual variance magnitude is reported. WARNING: ",
    "the published Table 2 parameter set does not reproduce the paper's own ",
    "tissue profiles -- the fitted Kp,lu (0.0537) pins simulated lung ",
    "concentrations about 50-fold below measured values, systemic plasma ",
    "exposure is over-predicted about 1.9-fold, and Table 2 Kp,ht (2.627) ",
    "greatly exceeds the observed heart:plasma AUC ratio (~0.26); see the ",
    "vignette before using absolute predictions."
  )
  reference <- paste0(
    "Zhang Y, Zhang X, Liu H, Cai S, Wu B. Mixed nanomicelles as potential ",
    "carriers for systemic delivery of Z-GP-Dox, an FAP-alpha-based ",
    "doxorubicin prodrug: formulation and pharmacokinetic evaluation. Int J ",
    "Nanomedicine. 2015;10:1625-1636. doi:10.2147/IJN.S75954. Physiological ",
    "organ flows and volumes inherited from Kagan L, Gershkovich P, Wasan KM, ",
    "Mager DE. AAPS J. 2011;13(2):255-264. doi:10.1208/s12248-011-9267-8; ",
    "rat plasma volume from Davies B, Morris T. Pharm Res. 1993;10(7):1093-1095."
  )
  vignette <- "Zhang_2015_zgpdox"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )
  dosing <- "plasma"

  # Every ODE state is an AMOUNT of Z-GP-Dox in mg; model() divides by the
  # organ volume in L to obtain concentration in mg/L = ug/mL.
  compartmentData <- list(
    plasma = list(analyte = "Z-GP-Dox", units = "mg", specimen = "plasma", verified = TRUE),
    heart = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    intestine = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    other = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "Z-GP-Dox", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = NULL,
    weight_range = "180-220 g (experimental rats); physiological parameters correspond to a 250 g rat (Kagan 2011, Ref 27)",
    sex_female_pct = 0,
    disease_state = "Healthy rats.",
    dose_range = "10 mg/kg Z-GP-Dox intravenous bolus in 45% propylene-glycerol cosolvent (2.5 mg for the 250 g physiological rat).",
    regions = "Jinan University, Guangzhou, China",
    notes = paste0(
      "Destructive sampling: n = 5 rats per time point at 5, 15, and 30 min ",
      "and 1, 2, 4, 6, and 8 h (40 rats in the control arm), with plasma, ",
      "heart, liver, spleen, lung, kidney, and intestine assayed by UPLC-QTOF/MS. ",
      "Fitted simultaneously in MATLAB with 1/y^2 weighting (Methods 'PBPK ",
      "modeling and fitting', Table 2). The mixed-nanomicelle PBPK arm and ",
      "two-compartment plasma PK fits are separate models."
    )
  )

  ini({
    # ----------------------------------------------------------------
    # Plasma flows (L/h) -- Qco = 2.69 L/h (Zhang 2015 Methods) multiplied
    # by Kagan 2011 (Ref 27) Table I rat % of cardiac output: liver 18.3%,
    # kidney 14.1%, spleen 1.0%, GI/intestine 14.3%, heart 4.9%. Hepatic
    # artery (Qha) and remaining tissue (Qrm) follow exact mass balance of
    # Figure 2A and Eqs 1-8.
    # ----------------------------------------------------------------
    qc <- fixed(2.69)
    label("Plasma cardiac output Qco (L/h)") # Methods 'PBPK modeling and fitting': 'The plasma cardiac output (Qco) for rats was calculated as 2.69 L/hour.'
    q_liver <- fixed(0.49227)
    label("Total liver plasma flow Qli (L/h)") # inherited from Kagan 2011 (Ref 27) Table I rat: 18.3% of Qco = 0.183 * 2.69 L/h
    q_hepatic_artery <- fixed(0.0807)
    label("Hepatic artery plasma flow Qha (L/h)") # derived from Kagan 2011 Table I and Fig 2A mass balance: Qli - Qin - Qsp = (18.3 - 14.3 - 1.0)% * 2.69 = 3.0% * 2.69 L/h
    q_kidney <- fixed(0.37929)
    label("Kidney plasma flow Qkd (L/h)") # inherited from Kagan 2011 (Ref 27) Table I rat: 14.1% of Qco = 0.141 * 2.69 L/h
    q_spleen <- fixed(0.0269)
    label("Spleen plasma flow Qsp (L/h)") # inherited from Kagan 2011 (Ref 27) Table I rat: 1.0% of Qco = 0.010 * 2.69 L/h
    q_intestine <- fixed(0.38467)
    label("Intestine plasma flow Qin (L/h)") # inherited from Kagan 2011 (Ref 27) Table I rat: 14.3% of Qco = 0.143 * 2.69 L/h
    q_heart <- fixed(0.13181)
    label("Heart plasma flow Qht (L/h)") # inherited from Kagan 2011 (Ref 27) Table I rat: 4.9% of Qco = 0.049 * 2.69 L/h
    q_other <- fixed(1.68663)
    label("Remaining-tissue plasma flow Qrm (L/h)") # derived from Kagan 2011 Table I and Eq 8 mass balance: Qco - (Qli + Qkd + Qht) = (100 - 18.3 - 14.1 - 4.9)% * 2.69 = 62.7% * 2.69 L/h

    # ----------------------------------------------------------------
    # Organ volumes (L) -- 250 g rat (Kagan 2011 Methods: 'mean rat body
    # weight was assumed to be 250 gr', density = 1) multiplied by Kagan
    # 2011 Table I rat % of body weight: liver 3.66%, kidney 0.73%, spleen
    # 0.20%, GI/intestine 2.70%, lung 0.50%, heart 0.33%. Plasma volume is
    # not printed in Zhang 2015 or Kagan 2011 and takes the canonical rat
    # literature value 31.2 mL/kg (Davies & Morris 1993, Kagan 2011 Ref 22).
    # ----------------------------------------------------------------
    v_plasma <- fixed(0.0078)
    label("Plasma volume Vpl; literature value from Davies and Morris 1993 (L)") # not reported in Zhang 2015 or Kagan 2011; literature value 31.2 mL/kg * 0.250 kg = 0.0078 L (Davies & Morris 1993, Kagan 2011 Ref 22)
    v_liver <- fixed(0.00915)
    label("Liver volume Vli (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 3.66% of 0.250 kg
    v_kidney <- fixed(0.001825)
    label("Kidney volume Vkd (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 0.73% of 0.250 kg
    v_spleen <- fixed(0.0005)
    label("Spleen volume Vsp (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 0.20% of 0.250 kg
    v_intestine <- fixed(0.00675)
    label("Intestine volume Vin (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 2.70% of 0.250 kg
    v_lung <- fixed(0.00125)
    label("Lung volume Vlu (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 0.50% of 0.250 kg
    v_heart <- fixed(0.000825)
    label("Heart volume Vht (L)") # inherited from Kagan 2011 (Ref 27) Table I rat: 0.33% of 0.250 kg
    v_other <- fixed(0.2219)
    label("Remaining-tissue volume Vrm (L)") # derived residual of 0.250 kg rat: 0.250 - 0.0078 (plasma) - 0.02030 (6 organs) = 0.2219 L

    # ----------------------------------------------------------------
    # Tissue-to-plasma partition coefficients -- Table 2, 'Cosolvent
    # (control)' column (all estimated simultaneously in MATLAB).
    # ----------------------------------------------------------------
    lkp_kidney <- log(10.6)
    label("Log kidney-to-plasma partition coefficient Kp,kd (unitless)") # Table 2, row 'Kp,kd', Cosolvent = 10.6 +/- 1.34
    lkp_spleen <- log(4.44)
    label("Log spleen-to-plasma partition coefficient Kp,sp (unitless)") # Table 2, row 'Kp,sp', Cosolvent = 4.44 +/- 0.654
    lkp_intestine <- log(2.32)
    label("Log intestine-to-plasma partition coefficient Kp,in (unitless)") # Table 2, row 'Kp,in', Cosolvent = 2.32 +/- 0.368
    lkp_heart <- log(2.627)
    label("Log heart-to-plasma partition coefficient Kp,ht (unitless)") # Table 2, row 'Kp,ht', Cosolvent = 2.627 +/- 0.105
    lkp_lung <- log(0.0537)
    label("Log lung-to-plasma partition coefficient Kp,lu (unitless)") # Table 2, row 'Kp,lu', Cosolvent = 0.0537 +/- 0.0283
    lkp_other <- log(4.84)
    label("Log remaining-tissue-to-plasma partition coefficient Kp,rm (unitless)") # Table 2, row 'Kp,rm', Cosolvent = 4.84 +/- 0.967
    lkp_liver <- log(10.2)
    label("Log liver-to-plasma partition coefficient Kp,li (unitless)") # Table 2, row 'Kp,li', Cosolvent = 10.2 +/- 1.08

    # ----------------------------------------------------------------
    # Renal and hepatic clearances -- Table 2, 'Cosolvent (control)' column.
    # Table 2 omits units; dimensional consistency with Eqs 6-7 and Qco in
    # L/h establishes L/h. Eqs 6 and 7 apply CLR and CLH to the tissue
    # concentrations Ckd and Cli directly.
    # ----------------------------------------------------------------
    lcl_renal <- log(0.0026)
    label("Log apparent renal clearance CLR acting on kidney tissue concentration (L/h)") # Table 2, row 'CLR', Cosolvent = 0.0026 +/- 0.00022 (L/h from Eqs 1-8)
    lcl_hepatic <- log(0.0155)
    label("Log apparent hepatic clearance CLH acting on liver tissue concentration (L/h)") # Table 2, row 'CLH', Cosolvent = 0.0155 +/- 0.00140 (L/h from Eqs 1-8)

    # Residual error -- fitted with 1/y^2 weighting in MATLAB, magnitude
    # not reported; encoded as zero for typical-value simulation.
    propSd <- fixed(0)
    label("Proportional residual error; zero because not reported in source (fraction)") # Methods: 1/y^2 weighting in MATLAB; residual error magnitude unreported
  })

  model({
    kp_kidney <- exp(lkp_kidney)
    kp_spleen <- exp(lkp_spleen)
    kp_intestine <- exp(lkp_intestine)
    kp_heart <- exp(lkp_heart)
    kp_lung <- exp(lkp_lung)
    kp_other <- exp(lkp_other)
    kp_liver <- exp(lkp_liver)
    cl_renal <- exp(lcl_renal)
    cl_hepatic <- exp(lcl_hepatic)

    # Concentrations (ug/mL = mg/L) = amount (mg) / volume (L).
    c_plasma <- plasma / v_plasma
    c_heart <- heart / v_heart
    c_spleen <- spleen / v_spleen
    c_intestine <- intestine / v_intestine
    c_other <- other / v_other
    c_kidney <- kidney / v_kidney
    c_liver <- liver / v_liver
    c_lung <- lung / v_lung

    # Eq 1: Vpl dCpl/dt = Qco (Clu / Kp,lu - Cpl)
    d/dt(plasma) <- qc * (c_lung / kp_lung - c_plasma)
    # Eq 2: Vht dCht/dt = Qht (Cpl - Cht / Kp,ht)
    d/dt(heart) <- q_heart * (c_plasma - c_heart / kp_heart)
    # Eq 3: Vsp dCsp/dt = Qsp (Cpl - Csp / Kp,sp)
    d/dt(spleen) <- q_spleen * (c_plasma - c_spleen / kp_spleen)
    # Eq 4: Vin dCin/dt = Qin (Cpl - Cin / Kp,in)
    d/dt(intestine) <- q_intestine * (c_plasma - c_intestine / kp_intestine)
    # Eq 5: Vrm dCrm/dt = Qrm (Cpl - Crm / Kp,rm)
    d/dt(other) <- q_other * (c_plasma - c_other / kp_other)
    # Eq 6: Vkd dCkd/dt = Qkd (Cpl - Ckd / Kp,kd) - CLR * Ckd
    d/dt(kidney) <- q_kidney * (c_plasma - c_kidney / kp_kidney) - cl_renal * c_kidney
    # Eq 7: Vli dCli/dt = Qha * Cpl + Qin * Cin / Kp,in + Qsp * Csp / Kp,sp
    #   - Qli * Cli / Kp,li - CLH * Cli (note: printed Eq 7 typesets Qpl for Cpl)
    d/dt(liver) <- q_hepatic_artery * c_plasma +
      q_intestine * c_intestine / kp_intestine +
      q_spleen * c_spleen / kp_spleen -
      q_liver * c_liver / kp_liver -
      cl_hepatic * c_liver
    # Eq 8: Vlu dClu/dt = Qli * Cli / Kp,li + Qht * Cht / Kp,ht
    #   + Qrm * Crm / Kp,rm + Qkd * Ckd / Kp,kd - Qco * Clu / Kp,lu
    d/dt(lung) <- q_liver * c_liver / kp_liver +
      q_heart * c_heart / kp_heart +
      q_other * c_other / kp_other +
      q_kidney * c_kidney / kp_kidney -
      qc * c_lung / kp_lung

    Cc <- c_plasma
    Cc ~ prop(propSd)
  })
}
