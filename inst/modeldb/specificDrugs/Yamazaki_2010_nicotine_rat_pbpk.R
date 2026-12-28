Yamazaki_2010_nicotine_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). Simplified PBPK (gut / liver / central), nicotine",
    "with its primary metabolite cotinine, after repeated oral nicotine",
    "dosing (1.0 mg/kg/day, a no-observed-adverse-effect level) in male",
    "Sprague-Dawley rats. Nicotine has three compartments: a gut",
    "chemical-receptor depot (complete absorption, FaFg = 1), a metabolising",
    "liver and a systemic-circulation central (blood) compartment. Cotinine",
    "has the matching liver and central compartments and is formed in the",
    "liver at the full rate of hepatic nicotine metabolism (the printed",
    "cotinine equation carries no fm factor and no molecular-weight ratio, so",
    "fm = 1 on a mass basis). Hepatic elimination is written on the unbound",
    "liver-outflow concentration (CLh,int * fu,p * Ch / Kp,h), which is the",
    "well-stirred form consistent with the paper's Appendix B derivation.",
    "Renal clearance removes drug from the blood to a urine accumulator. The",
    "central state holds the blood concentration; the plotted observable is",
    "plasma = blood / Rb (here Rb = 1, so plasma = blood). Metabolic",
    "parameters (CLh,int, V1, ka) were fitted to the rat in-vivo data with",
    "the user model in WinNonlin; physiological volumes and flows are from",
    "the literature and the physicochemical properties (fu,p, Kp,h, Rb) are",
    "in-silico estimates. Deterministic typical-value model: the source",
    "reports no between-subject variability and no residual-error model.",
    "The companion human scale-up is Yamazaki_2010_nicotine_human_pbpk."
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
    "parameter values are Table 1 (rat PBPK model).",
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

  # Every ODE state. Analyte / specimen checked against the Figure 2 model
  # diagram and the two differential-equation systems.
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
    species = "rat (Sprague-Dawley)",
    n_subjects = 5L,
    age_range = "7 weeks old at start",
    sex_female_pct = 0,
    disease_state = "healthy male rats",
    dose_range = "nicotine 1.0 mg/kg/day orally for 14 days (0.25 mg per 250 g rat)",
    notes = paste(
      "Blood and urine nicotine and cotinine were measured by LC/MS in five",
      "male Sprague-Dawley rats after the final dose of 14 daily oral doses",
      "of nicotine (1.0 mg/kg). The metabolic parameters CLh,int, V1 and ka",
      "were obtained with a one-compartment fit in WinNonlin followed by a",
      "user-model PBPK fit; see Figure 5 for the measured versus estimated",
      "blood curves."
    )
  )

  ini({
    # =====================================================================
    # NICOTINE -- Table 1 (rat PBPK model). Metabolic parameters (ka,
    # CLh,int, V1) were fitted in WinNonlin; the physicochemical properties
    # (fu,p, Kp,h, Rb) are in-silico (SimCYP / ChemDraw) estimates. No
    # uncertainty is reported, so every value is encoded as fixed().
    # =====================================================================
    lka <- fixed(log(1.07))
    label("Nicotine absorption rate constant (1/h)") # Table 1 'Absorption rate constant ka' nicotine = 1.07 /h
    lvc <- fixed(log(0.746))
    label("Nicotine volume of systemic circulation V1 (L)") # Table 1 'Volume of systemic circulation V1' nicotine = 0.746 L
    lclint <- fixed(log(5.44))
    label("Nicotine hepatic intrinsic clearance CLh,int (L/h)") # Table 1 'Hepatic intrinsic clearance CLh,int' nicotine = 5.44 L/h
    lcl_renal <- fixed(log(0.0994))
    label("Nicotine renal clearance CLr (L/h)") # Table 1 'Renal clearance CLr' nicotine = 0.0994 L/h
    lkp_liver <- fixed(log(0.797))
    label("Nicotine liver-plasma concentration ratio Kp,h (unitless)") # Table 1 'Liver-plasma concentration ratio Kp,h' nicotine = 0.797
    fu <- fixed(0.688)
    label("Nicotine plasma unbound fraction fu,p (unitless)") # Table 1 'Plasma unbound fraction fu,p' nicotine = 0.688
    bpr <- fixed(1.00)
    label("Nicotine blood-to-plasma concentration ratio Rb (unitless)") # Table 1 'Ratio of the blood to plasma concentration Rb' nicotine = 1.00
    fm <- fixed(1)
    label("Fraction of hepatic nicotine metabolism forming cotinine (unitless)") # 'For cotinine' formation term carries the full nicotine CLh,int, no fm factor; fm = 1 on a mass basis

    # =====================================================================
    # COTININE -- Table 1 (rat PBPK model). The liver volume Vh and the
    # hepatic blood flow Qh are shared with nicotine (hardcoded in model);
    # only the central volume, clearances and physicochemistry differ.
    # =====================================================================
    lvc_cot <- fixed(log(0.451))
    label("Cotinine volume of systemic circulation V1 (L)") # Table 1 'Volume of systemic circulation V1' cotinine = 0.451 L
    lclint_cot <- fixed(log(0.208))
    label("Cotinine hepatic intrinsic clearance CLh,int (L/h)") # Table 1 'Hepatic intrinsic clearance CLh,int' cotinine = 0.208 L/h
    lcl_renal_cot <- fixed(log(0.00421))
    label("Cotinine renal clearance CLr (L/h)") # Table 1 'Renal clearance CLr' cotinine = 0.00421 L/h
    lkp_liver_cot <- fixed(log(0.680))
    label("Cotinine liver-plasma concentration ratio Kp,h (unitless)") # Table 1 'Liver-plasma concentration ratio Kp,h' cotinine = 0.680
    fu_cot <- fixed(0.743)
    label("Cotinine plasma unbound fraction fu,p (unitless)") # Table 1 'Plasma unbound fraction fu,p' cotinine = 0.743
    bpr_cot <- fixed(1.00)
    label("Cotinine blood-to-plasma concentration ratio Rb (unitless)") # Table 1 'Ratio of the blood to plasma concentration Rb' cotinine = 1.00
  })

  model({
    # ---------------------------------------------------------------------
    # Shared physiology (Table 1, rat): hepatic volume Vh and hepatic blood
    # flow Qh are anatomy, not fitted parameters, so they are hardcoded.
    # ---------------------------------------------------------------------
    v_liver <- 0.00850 # Table 1 'Hepatic volume Vh' = 0.00850 L (rat)
    qh <- 0.853 # Table 1 'Hepatic blood flow rate Qh' = 0.853 L/h (rat)

    ka <- exp(lka)
    vc <- exp(lvc)
    clint <- exp(lclint)
    cl_renal <- exp(lcl_renal)
    kp_liver <- exp(lkp_liver)
    vc_cot <- exp(lvc_cot)
    clint_cot <- exp(lclint_cot)
    cl_renal_cot <- exp(lcl_renal_cot)
    kp_liver_cot <- exp(lkp_liver_cot)

    # Concentrations (ug/L = ng/mL) from the amount states. Ch is the total
    # liver concentration; Cb is the blood concentration of the central
    # (systemic-circulation) compartment.
    ch <- liver / v_liver
    cb <- central / vc
    ch_cot <- liver_cot / v_liver
    cb_cot <- central_cot / vc_cot

    # Hepatic metabolism on the unbound liver-outflow concentration
    # (well-stirred): CLh,int * fu,p * Ch / Kp,h (ug/h). The whole nicotine
    # rate forms cotinine (fm = 1).
    r_hep <- clint * fu * ch / kp_liver
    r_hep_cot <- clint_cot * fu_cot * ch_cot / kp_liver_cot

    # Nicotine ('For nicotine' system). Absorbed drug enters the liver
    # (first pass); the liver exchanges with blood at flow Qh and the blood
    # leaving the liver is at concentration Ch * Rb / Kp,h.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- qh * cb - qh * ch * bpr / kp_liver + ka * depot - r_hep
    d/dt(central) <- -qh * cb + qh * ch * bpr / kp_liver - cl_renal * cb
    d/dt(a_urine) <- cl_renal * cb

    # Cotinine ('For cotinine' system). Formed in the liver at fm * r_hep;
    # no gut input (cotinine is not dosed).
    d/dt(liver_cot) <- qh * cb_cot - qh * ch_cot * bpr_cot / kp_liver_cot + fm * r_hep - r_hep_cot
    d/dt(central_cot) <- -qh * cb_cot + qh * ch_cot * bpr_cot / kp_liver_cot - cl_renal_cot * cb_cot
    d/dt(a_urine_cot) <- cl_renal_cot * cb_cot

    # Observations: plasma = blood / Rb (Figures 3 and 5 plot blood, Rb = 1).
    Cc <- cb / bpr
    Cc_cot <- cb_cot / bpr_cot
  })
}
