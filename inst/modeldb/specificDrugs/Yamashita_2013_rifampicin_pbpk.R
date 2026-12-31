Yamashita_2013_rifampicin_pbpk <- function() {
  description <- paste(
    "PBPK (simplified blood-liver recirculation, NONMEM ADVAN9). Rifampicin",
    "clinical pharmacokinetics following repeated oral dosing, with the",
    "nonlinear, time-dependent auto-induction of its own hepatic elimination",
    "written as a turnover of the maximum hepatic elimination rate Vmax.",
    "The disposition model is the simplified PBPK of Yamashita 2009 (Ref. 7):",
    "an abstracted systemic (blood) compartment that recirculates with a liver",
    "compartment, with oral drug absorbed first order into the liver and renal",
    "clearance acting on blood (Eqs. 15-16). Hepatic elimination is",
    "Michaelis-Menten (Vmax, Km) on the unbound liver concentration, and Vmax",
    "itself follows a turnover driven by the unbound liver concentration",
    "(Eq. 17: dVmax/dt = kin*(1 + F*fup*Ch/Kp_h) - kout*Vmax), which reproduces",
    "the accelerating clearance seen over repeated dosing. Fitted jointly to",
    "the 300 mg b.i.d., 600 mg q.d. and 900 mg q.d. profiles of Acocella",
    "(Ref. 41). This file is the inducer (perpetrator) PBPK model; the CYP3A4",
    "induction dynamics it drives are the companion file",
    "Yamashita_2013_cyp3a4_induction.R, and the full PHML/SBML hybrid DDI model",
    "is described in the validation vignette. The transcription/translation",
    "induction model of the same paper (Eqs. 6-8) is NOT packaged because its",
    "mRNA degradation rate constant krna,deg is not reported anywhere in the",
    "paper or its supplements; see the vignette Errata.",
    sep = " "
  )

  reference <- paste(
    "Yamashita F, Sasa Y, Yoshida S, Hisaka A, Asai Y, Kitano H, Hashida M,",
    "Suzuki H. Modeling of rifampicin-induced CYP3A4 activation dynamics for",
    "the prediction of clinical drug-drug interactions from in vitro data.",
    "PLoS One. 2013;8(9):e70330. doi:10.1371/journal.pone.0070330.",
    "PMID: 24086247. PMCID: PMC3782498.",
    "Mass-balance equations: Eqs. 15-17 (Materials and Methods, 'Modeling of",
    "the clinical pharmacokinetics of rifampicin following repeated oral",
    "dosing'). Estimated parameters (ka, V1, Km, Kp_h, kin, kout, F): Results,",
    "'Modeling of the clinical pharmacokinetics of rifampicin'. Fixed",
    "physiological constants (CLr, fup from Ref. 47; Qh, Vh from the simplified",
    "PBPK of Ref. 7; FaFg and Rb assumed unity): Materials and Methods, same",
    "section. Clinical blood-concentration data fitted: Acocella et al.",
    "(Ref. 41), Figures 3 and 4.",
    sep = " "
  )

  vignette <- "Yamashita_2013_rifampicin_cyp3a4_ddi"

  paper_specific_parameters <- c("lf_ind")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  covariateData <- list()

  paper_specific_compartments <- c("vmax_hep")

  compartmentData <- list(
    depot = list(
      analyte = "Rifampicin amount in the gut (oral absorption compartment)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "Rifampicin amount in the systemic blood compartment; blood concentration is central / V1",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    liver = list(
      analyte = "Rifampicin amount in the liver compartment; liver concentration is liver / Vh",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    vmax_hep = list(
      analyte = paste(
        "Maximum hepatic elimination rate for rifampicin (the Vmax of the",
        "Michaelis-Menten hepatic clearance), carried as a turnover state so",
        "that it rises with repeated dosing (auto-induction). Not a mass or a",
        "concentration."
      ),
      units = "mg/h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Healthy adults (clinical pharmacokinetic study of oral rifampicin).",
    dose_range = "Oral rifampicin 300 mg b.i.d., 600 mg q.d. and 900 mg q.d. (Acocella, Ref. 41).",
    regions = NA_character_,
    notes = paste(
      "Parameters were estimated by simultaneous (naive-pooled) curve-fitting",
      "to the mean blood concentration-time profiles of three repeated-dosing",
      "regimens with the ADVAN9 routine of NONMEM 7.2; no between-subject",
      "variability was estimated for the rifampicin PBPK model, so this file",
      "carries no omega. The model is deterministic.",
      "Hepatic elimination is a saturable (Michaelis-Menten) process whose",
      "capacity Vmax auto-induces: at baseline (before any dose) the liver",
      "concentration is zero, so dVmax/dt = 0 gives the baseline capacity",
      "Vmax(0) = kin/kout.",
      "FaFg (product of fraction absorbed and intestinal availability) and Rb",
      "(blood-to-plasma ratio) were both assumed to be unity; CLr = 1.8 L/h",
      "and fup = 0.2 were fixed from Ref. 47; Qh = 96.6 L/h and Vh = 1.4 L were",
      "fixed from the simplified PBPK framework of Ref. 7."
    )
  )

  ini({
    # =====================================================================
    # Estimated parameters (Results, 'Modeling of the clinical
    # pharmacokinetics of rifampicin'):
    #   ka = 0.963 /h, V1 = 17.2 L, Km = 0.370 mg/L, Kp_h = 10.6,
    #   kin = 0.0193 mg/h, kout = 5.75e-4 /h, F = 8.64 L/mg.
    # No uncertainty or between-subject variability was reported for the
    # rifampicin PBPK model (naive-pooled fit), so each is a point value.
    # =====================================================================
    lka <- log(0.963)
    label("Log first-order oral absorption rate constant into liver (1/h)") # Results: 'estimated ka ... values were 0.963 h-1'

    lvc <- log(17.2)
    label("Log volume of the systemic (blood) circulation compartment (L)") # Results: 'V1 ... 17.2 L'

    lkm <- log(0.370)
    label("Log Michaelis-Menten constant for hepatic elimination (mg/L)") # Results: 'Km ... 0.370 mg/L'

    lkp_liver <- log(10.6)
    label("Log liver-to-plasma distribution ratio Kp,h (unitless)") # Results: 'Kp,h ... 10.6'

    lkin <- log(0.0193)
    label("Log synthesis rate of hepatic elimination capacity Vmax (mg/h)") # Results: 'kin ... 0.0193 mg/h'

    lkout <- log(5.75e-4)
    label("Log first-order decay rate of hepatic elimination capacity Vmax (1/h)") # Results: 'kout ... 5.75x10-4 h-1'

    lf_ind <- log(8.64)
    label("Log auto-induction coefficient F on unbound liver concentration (L/mg)") # Results: 'F ... 8.64 L/mg'

    # =====================================================================
    # Fixed physiological constants.
    #   CLr = 1.8 L/h, fup = 0.2 (Ref. 47); Qh = 96.6 L/h, Vh = 1.4 L
    #   (simplified PBPK of Ref. 7); FaFg = 1 and Rb = 1 (assumed).
    # =====================================================================
    lcl_renal <- fixed(log(1.8))
    label("Log renal clearance from blood (L/h)") # Methods: 'CLr ... assumed to be 1.8 L/h ... [47]'

    lfu_plasma <- fixed(log(0.2))
    label("Log fraction unbound in plasma (fraction)") # Methods: 'fup ... 0.2 [47]'

    lq_liver <- fixed(log(96.6))
    label("Log hepatic plasma flow rate (L/h)") # Methods: 'Qh ... assumed to be 96.6 L/h ... [7]'

    lv_liver <- fixed(log(1.4))
    label("Log volume of the liver compartment (L)") # Methods: 'Vh ... 1.4 L ... [7]'

    fafg <- fixed(1)
    label("Product of fraction absorbed and intestinal availability FaFg (fraction)") # Methods: 'Assuming that FaFg and Rb were both at unity'

    bpr <- fixed(1)
    label("Blood-to-plasma concentration ratio Rb (unitless)") # Methods: 'Assuming that FaFg and Rb were both at unity'

    # =====================================================================
    # Residual error was not reported (deterministic naive-pooled PBPK fit).
    # Per the standing policy on unreported residual error it is fixed at
    # zero so the model returns the published deterministic curve. Flagged
    # in the vignette Errata.
    # =====================================================================
    propSd <- fixed(0)
    label("Proportional residual SD of blood concentration; ZERO because the source reports no residual-error model (fraction)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    km <- exp(lkm)
    kp_liver <- exp(lkp_liver)
    kin <- exp(lkin)
    kout <- exp(lkout)
    f_ind <- exp(lf_ind)
    cl_renal <- exp(lcl_renal)
    fu_plasma <- exp(lfu_plasma)
    q_liver <- exp(lq_liver)
    v_liver <- exp(lv_liver)

    # Concentrations derived from compartment amounts.
    cb <- central / vc # blood concentration (mg/L)
    ch <- liver / v_liver # liver concentration (mg/L)
    # Unbound liver concentration (mg/L); this is the quantity (Eq. 22) that
    # drives both the auto-induction of Vmax and, in the companion induction
    # model, CYP3A4 induction. Exposed so the vignette can couple the models.
    c_liver_unbound <- fu_plasma * ch / kp_liver

    # First-order oral absorption from gut into the liver (Eq. 16 absorption
    # term, written here as ka * depot with the dose placed in depot). The
    # absorbed fraction of the oral dose is FaFg (fixed at unity).
    f(depot) <- fafg
    d/dt(depot) <- -ka * depot

    # Systemic blood compartment (Eq. 15): recirculation with liver plus
    # renal clearance. No absorption term enters blood directly.
    d/dt(central) <- -q_liver * cb + q_liver * ch * bpr / kp_liver - cl_renal * cb

    # Liver compartment (Eq. 16): recirculation with blood, saturable
    # (Michaelis-Menten) hepatic elimination on the unbound liver
    # concentration, and first-order absorption of oral drug.
    d/dt(liver) <- q_liver * cb - q_liver * ch * bpr / kp_liver -
      vmax_hep * c_liver_unbound / (km + c_liver_unbound) + ka * depot

    # Auto-induction of hepatic elimination capacity (Eq. 17): a turnover of
    # Vmax driven by the unbound liver concentration. Baseline (Ch = 0)
    # steady state is Vmax(0) = kin / kout.
    vmax_hep(0) <- kin / kout
    d/dt(vmax_hep) <- kin * (1 + f_ind * c_liver_unbound) - kout * vmax_hep

    Cc <- cb
    Cc ~ prop(propSd)
  })
}
