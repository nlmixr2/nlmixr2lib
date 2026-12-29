Yamazaki_2010_nicotine_human_pbpk <- function() {
  description <- paste(
    "Simplified PBPK (gut / liver / central) for nicotine with its primary",
    "metabolite cotinine in humans, scaled up from the rat model of",
    "Yamazaki_2010_nicotine_rat_pbpk. Nicotine has a gut chemical-receptor",
    "depot (complete absorption, FaFg = 1), a metabolising liver and a",
    "systemic-circulation central (blood) compartment; cotinine has the",
    "matching liver and central compartments and is formed in the liver at",
    "the full rate of hepatic nicotine metabolism (fm = 1 on a mass basis).",
    "Hepatic elimination is written on the unbound liver-outflow",
    "concentration (CLh,int * fu,p * Ch / Kp,h). The central state holds the",
    "blood concentration; the plotted observable is plasma = blood / Rb",
    "(here Rb = 1). The human metabolic and physiological parameters were",
    "obtained by a rat-to-human scale-up (Appendix C): CLr by body-weight^(2/3),",
    "V1 by the Appendix C volume equations, ka = 0.744 * ka,rat, and the",
    "human in-vivo CLh,int from the human in-vitro intrinsic clearance times",
    "the rat in-vivo/in-vitro ratio; the physicochemical properties (fu,p,",
    "Kp,h, Rb) are assumed identical to the rat. The model reproduces the",
    "biomonitoring observation that a 43.4 mg single oral nicotine intake",
    "gives about 17 ng/mL nicotine and 150 ng/mL cotinine in plasma 1 h",
    "later in Japanese smokers. Deterministic typical-value model: no",
    "between-subject variability and no residual-error model are reported."
  )
  reference <- paste(
    "Yamazaki H, Horiuchi K, Takano R, Nagano T, Shimizu M, Kamataki T,",
    "Murayama N, Shono F.",
    "Human Blood Concentrations of Cotinine, a Biomonitoring Marker for",
    "Tobacco Smoke, Extrapolated from Nicotine Metabolism in Rats and Humans",
    "and Physiologically Based Pharmacokinetic Modeling.",
    "Int J Environ Res Public Health. 2010;7(9):3406-3421.",
    "doi:10.3390/ijerph7093406. PMCID PMC2954553.",
    "The differential equations are the 'For nicotine' and 'For cotinine'",
    "systems in the Estimation of Nicotine/Cotinine Concentrations section;",
    "parameter values are Table 2 (human PBPK model), with fu,p, Kp,h and Rb",
    "carried over from Table 1 ('Other parameters are the same as ... Table 1').",
    sep = " "
  )
  vignette <- "Yamazaki_2010_nicotine_pbpk"

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL",
    amount = "ug"
  )

  # Oral nicotine enters the gut chemical-receptor depot (Figure 2).
  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "nicotine", units = "ug", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "nicotine", units = "ug", specimen = "tissue", verified = TRUE),
    central = list(analyte = "nicotine", units = "ug", specimen = "whole blood", verified = TRUE),
    a_urine = list(analyte = "nicotine", units = "ug", specimen = "urine", verified = TRUE),
    liver_cot = list(analyte = "cotinine", units = "ug", specimen = "tissue", verified = TRUE),
    central_cot = list(analyte = "cotinine", units = "ug", specimen = "whole blood", verified = TRUE),
    a_urine_cot = list(analyte = "cotinine", units = "ug", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "22-44 years (pooled smokers for biomonitoring)",
    sex_female_pct = 0,
    disease_state = "healthy adult male smokers (biomonitoring validation)",
    dose_range = paste(
      "single oral nicotine 1.0 mg/kg (70 mg per 70 kg) for Figure 6;",
      "single oral nicotine 43.4 mg for the smoker biomonitoring check"
    ),
    notes = paste(
      "The human model is a rat-to-human scale-up (Appendix C), not a fit to",
      "human in-vivo data. It was checked against pooled plasma from five",
      "male Japanese smokers (daily intake 43.4 mg nicotine): measured 15.6",
      "ng/mL nicotine and 110 ng/mL cotinine, model 17 and 150 ng/mL, 1 h",
      "after smoking. The estimated human nicotine CLtot (81.5 L/h) matched",
      "the reported 79.1 L/h."
    )
  )

  ini({
    # =====================================================================
    # NICOTINE -- Table 2 (human PBPK model); fu,p, Kp,h and Rb are the
    # Table 1 values ('Other parameters are the same as ... Table 1'). The
    # human parameters are rat-to-human scale-ups (Appendix C) with no
    # reported uncertainty, so every value is encoded as fixed().
    # =====================================================================
    lka <- fixed(log(0.795))
    label("Nicotine absorption rate constant (1/h)") # Table 2 'Absorption rate constant ka' nicotine = 0.795 /h (= 0.744 * 1.07, Eq C5)
    lvc <- fixed(log(209))
    label("Nicotine volume of systemic circulation V1 (L)") # Table 2 'Volume of systemic circulation V1' nicotine = 209 L
    lclint <- fixed(log(755))
    label("Nicotine hepatic intrinsic clearance CLh,int (L/h)") # Table 2 'Hepatic intrinsic clearance CLh,int' nicotine = 755 L/h
    lcl_renal <- fixed(log(4.25))
    label("Nicotine renal clearance CLr (L/h)") # Table 2 'Renal clearance CLr' nicotine = 4.25 L/h
    lkp_liver <- fixed(log(0.797))
    label("Nicotine liver-plasma concentration ratio Kp,h (unitless)") # Table 1 'Liver-plasma concentration ratio Kp,h' nicotine = 0.797 (same as rat)
    fu <- fixed(0.688)
    label("Nicotine plasma unbound fraction fu,p (unitless)") # Table 1 'Plasma unbound fraction fu,p' nicotine = 0.688 (same as rat)
    bpr <- fixed(1.00)
    label("Nicotine blood-to-plasma concentration ratio Rb (unitless)") # Table 1 'Ratio of the blood to plasma concentration Rb' nicotine = 1.00 (same as rat)
    fm <- fixed(1)
    label("Fraction of hepatic nicotine metabolism forming cotinine (unitless)") # 'For cotinine' formation term carries the full nicotine CLh,int, no fm factor; fm = 1 on a mass basis

    # =====================================================================
    # COTININE -- Table 2 (human PBPK model); fu,p, Kp,h and Rb from Table 1.
    # =====================================================================
    lvc_cot <- fixed(log(127))
    label("Cotinine volume of systemic circulation V1 (L)") # Table 2 'Volume of systemic circulation V1' cotinine = 127 L
    lclint_cot <- fixed(log(20.6))
    label("Cotinine hepatic intrinsic clearance CLh,int (L/h)") # Table 2 'Hepatic intrinsic clearance CLh,int' cotinine = 20.6 L/h
    lcl_renal_cot <- fixed(log(0.180))
    label("Cotinine renal clearance CLr (L/h)") # Table 2 'Renal clearance CLr' cotinine = 0.180 L/h
    lkp_liver_cot <- fixed(log(0.680))
    label("Cotinine liver-plasma concentration ratio Kp,h (unitless)") # Table 1 'Liver-plasma concentration ratio Kp,h' cotinine = 0.680 (same as rat)
    fu_cot <- fixed(0.743)
    label("Cotinine plasma unbound fraction fu,p (unitless)") # Table 1 'Plasma unbound fraction fu,p' cotinine = 0.743 (same as rat)
    bpr_cot <- fixed(1.00)
    label("Cotinine blood-to-plasma concentration ratio Rb (unitless)") # Table 1 'Ratio of the blood to plasma concentration Rb' cotinine = 1.00 (same as rat)
  })

  model({
    # ---------------------------------------------------------------------
    # Shared physiology (Table 2, human): hepatic volume Vh and hepatic
    # blood flow Qh are anatomy, not fitted parameters, so hardcoded.
    # ---------------------------------------------------------------------
    v_liver <- 1.50 # Table 2 'Hepatic volume Vh' = 1.50 L (human)
    qh <- 96.6 # Table 2 'Hepatic blood flow rate Qh' = 96.6 L/h (human)

    ka <- exp(lka)
    vc <- exp(lvc)
    clint <- exp(lclint)
    cl_renal <- exp(lcl_renal)
    kp_liver <- exp(lkp_liver)
    vc_cot <- exp(lvc_cot)
    clint_cot <- exp(lclint_cot)
    cl_renal_cot <- exp(lcl_renal_cot)
    kp_liver_cot <- exp(lkp_liver_cot)

    # Concentrations (ug/L = ng/mL) from the amount states.
    ch <- liver / v_liver
    cb <- central / vc
    ch_cot <- liver_cot / v_liver
    cb_cot <- central_cot / vc_cot

    # Hepatic metabolism on the unbound liver-outflow concentration
    # (well-stirred): CLh,int * fu,p * Ch / Kp,h (ug/h). fm = 1.
    r_hep <- clint * fu * ch / kp_liver
    r_hep_cot <- clint_cot * fu_cot * ch_cot / kp_liver_cot

    # Nicotine ('For nicotine' system). Absorbed drug enters the liver
    # (first pass); blood leaving the liver is at concentration Ch * Rb / Kp,h.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- qh * cb - qh * ch * bpr / kp_liver + ka * depot - r_hep
    d/dt(central) <- -qh * cb + qh * ch * bpr / kp_liver - cl_renal * cb
    d/dt(a_urine) <- cl_renal * cb

    # Cotinine ('For cotinine' system). Formed in the liver at fm * r_hep.
    d/dt(liver_cot) <- qh * cb_cot - qh * ch_cot * bpr_cot / kp_liver_cot + fm * r_hep - r_hep_cot
    d/dt(central_cot) <- -qh * cb_cot + qh * ch_cot * bpr_cot / kp_liver_cot - cl_renal_cot * cb_cot
    d/dt(a_urine_cot) <- cl_renal_cot * cb_cot

    # Observations: plasma = blood / Rb (Figure 6 plots blood, Rb = 1).
    Cc <- cb / bpr
    Cc_cot <- cb_cot / bpr_cot
  })
}
