Bahrami_2022_fentanyl_pd <- function() {
  description <- paste(
    "Deterministic two-effect-compartment biophase pharmacodynamic model of",
    "fentanyl-induced analgesia (Visual Analog Scale pain score, 0-10) and",
    "respiratory depression (minute ventilation, L/min) in adult humans",
    "(Bahrami 2022, Table 3, Equations 12-13 and 22). Plasma fentanyl",
    "concentration Cc (ng/mL) is supplied externally and equilibrates with",
    "two independent effect compartments: effect1 for ventilation rate",
    "(ke,rd = 7e-4 1/s, from Yassen 2007) and effect2 for VAS pain relief",
    "(ke,VAS = 2e-3 1/s, from Encinas 2013). Each effect-site concentration",
    "drives an inhibitory sigmoidal Emax equation E_i = E0_i - Emax_i *",
    "Ce_i^hill_i / (EC50_i^hill_i + Ce_i^hill_i). The VAS potency and",
    "steepness (EC50,VAS = 1.35 ng/mL, gamma_VAS = 2.7) were fitted by the",
    "authors to average IV-fentanyl pain scores from Sandler 1992 (RMSD =",
    "0.471); all ventilation parameters and ke,VAS were carried from prior",
    "literature and EVAS0 = EVASmax = 7 were assumed. Table 3 values are",
    "encoded directly; discrepancies between Table 3 and Equation 16",
    "(age-dependent EC50,VAS) and Figures 11-14 (ventilation Emax) are",
    "documented in the vignette Errata. There is no PK or transdermal skin",
    "diffusion layer in this file because the paper's 5-compartment PBPK",
    "ODEs (Equations 7-11, Table 2) are mathematically unstable as printed",
    "and their underlying flow/clearance parameterisation (Supplement",
    "Figure S1b) is unpublished. Deterministic typical-value model with no",
    "IIV and residual SDs fixed at 0.",
    sep = " "
  )

  reference <- paste(
    "Bahrami F, Rossi RM, Defraeye T (2022).",
    "Predicting transdermal fentanyl delivery using physics-based",
    "simulations for tailored therapy based on the age.",
    "Drug Delivery 29(1):950-969.",
    "doi:10.1080/10717544.2022.2050846. PMID 35319323. PMCID PMC8956318.",
    "PD equations in Section 2.1.3 (Equations 12-13) and Section 3.2",
    "(Equation 22); parameters in Table 3 (ventilation parameters from",
    "Yassen et al. 2007, Clin Pharmacol Ther 81:50-58; analgesia ke,VAS",
    "from Encinas et al. 2013, Paediatr Drugs 15:247-257; VAS EC50 and",
    "Hill coefficient fitted to Sandler et al. 1992, Anesthesiology",
    "77:626-634).",
    sep = " "
  )

  vignette <- "Bahrami_2022_fentanyl_pd"

  units <- list(
    time = "s",
    dosing = "none (PD-only; plasma fentanyl concentration Cc in ng/mL is supplied externally via depends)",
    concentration = "ng/mL (driving plasma concentration Cc and effect-site states effect1, effect2); L/min (vent); unitless 0-10 score (vas)"
  )

  # Plasma fentanyl concentration Cc (ng/mL) is supplied by an upstream PK
  # model or as a time-varying column in the event table (0 before dosing).
  depends <- c("Cc")
  dosing <- character(0)

  paper_specific_parameters <- c(
    "lke0_ventilation",
    "le0_ventilation",
    "lemax_ventilation",
    "lec50_ventilation",
    "hill_ventilation",
    "lke0_vas",
    "le0_vas",
    "lemax_vas",
    "lec50_vas",
    "hill_vas"
  )

  compartmentData <- list(
    effect1 = list(
      analyte = "fentanyl",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "fentanyl",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "18-80 years (Sandler 1992 VAS calibration cohort); 20-80 years (Bahrami 2022 virtual male patient simulations)",
    weight_range = "< 100 kg (Sandler 1992 VAS calibration cohort)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Post-thoracotomy pain (Sandler 1992 VAS calibration); chronic pain management on transdermal fentanyl (Bahrami 2022 virtual male patient); healthy volunteers (Yassen 2007 ventilation literature parameters)",
    dose_range = "IV fentanyl infusion 1.0 ug/kg/h (Sandler 1992 VAS calibration); Duragesic transdermal patches 50-100 ug/h (Bahrami 2022 simulations)",
    regions = "Switzerland (Empa, St. Gallen; in-silico study using published clinical data from Canada [Sandler 1992] and the Netherlands [Yassen 2007])",
    notes = paste(
      "VAS pain-score potency (EC50,VAS = 1.35 ng/mL) and Hill coefficient",
      "(gamma_VAS = 2.7) were calibrated by Bahrami 2022 (Section 2.1.4.2,",
      "Figure 6, Table 3) against average VAS pain scores from 29 adult",
      "patients aged 18-80 years weighing < 100 kg receiving IV fentanyl",
      "at 1.0 ug/kg/h (Sandler et al. 1992; RMSD = 0.471, percentage error",
      "within 8.9%). All five minute-ventilation parameters were taken from",
      "Yassen et al. 2007, and ke,VAS was taken from Encinas et al. 2013",
      "(Table 3). Virtual-patient simulations in Bahrami 2022 modelled a",
      "single male patient across ages 20-80 years."
    )
  )

  ini({
    # ---- Minute ventilation / respiratory depression (Table 3, Yassen 2007) ----
    # All five ventilation parameters were carried from Yassen et al. (2007)
    # without re-estimation in Bahrami 2022, so all five are wrapped in fixed().
    lke0_ventilation <- fixed(log(7e-4))
    label("Effect-site equilibration rate constant for ventilation rate, ke,rd (1/s)") # Table 3, Ventilation rate, First-order equilibrium rate constant = 7e-4 s^-1 (Yassen et al., 2007)

    le0_ventilation <- fixed(log(20))
    label("Baseline minute ventilation rate, Erd0 (L/min)") # Table 3, Ventilation rate, Baseline effect = 20 L min^-1 (Yassen et al., 2007)

    # Table 3 prints Erdmax = 12 * 0.91 L/min (= 10.92 L/min); Figures 11, 13c,
    # and 14d reflect 20 * 0.91 = 18.2 L/min. Table 3 is encoded verbatim here
    # and the discrepancy is documented in the vignette Errata.
    lemax_ventilation <- fixed(log(12 * 0.91))
    label("Maximum reduction in minute ventilation rate, Erdmax (L/min)") # Table 3, Ventilation rate, Maximum effect = 12 * 0.91 L min^-1 (Yassen et al., 2007)

    lec50_ventilation <- fixed(log(1.14))
    label("Effect-site fentanyl concentration for half-maximal ventilation reduction, EC50,rd (ng/mL)") # Table 3, Ventilation rate, Half maximal effective concentration = 1.14 ng mL^-1 (Yassen et al., 2007)

    hill_ventilation <- fixed(2.68)
    label("Hill coefficient for ventilation rate, gamma_rd (unitless)") # Table 3, Ventilation rate, Hill coefficient = 2.68 (Yassen et al., 2007)

    # ---- VAS pain score / analgesia (Table 3, Encinas 2013 & Sandler 1992) ----
    lke0_vas <- fixed(log(2e-3))
    label("Effect-site equilibration rate constant for VAS analgesia, ke,VAS (1/s)") # Table 3, VAS pain score, First-order equilibrium rate constant = 2e-3 s^-1 (Encinas et al., 2013)

    le0_vas <- fixed(log(7))
    label("Baseline VAS pain score before fentanyl, EVAS0; assumed (unitless)") # Table 3, VAS pain score, Baseline effect = 7, Note 'Assumed'

    lemax_vas <- fixed(log(7))
    label("Maximum reduction in VAS pain score, EVASmax; assumed equal to baseline (unitless)") # Table 3, VAS pain score, Maximum effect = 7, Note 'Assumed' (Section 2.1.4.2: Emax equal to E0)

    # Fitted by Bahrami 2022 to average Sandler et al. (1992) IV fentanyl VAS
    # data (Section 2.1.4.2, Figure 6, RMSD = 0.471). Table 3 is encoded
    # verbatim here; Equation 16 (-1.148e-2 * Age + 1.96) yields 1.7304 ng/mL
    # at Age = 20 and 1.35 ng/mL at Age = 53.1, documented in vignette Errata.
    lec50_vas <- log(1.35)
    label("Effect-site fentanyl concentration for half-maximal VAS pain relief, EC50,VAS (ng/mL)") # Table 3, VAS pain score, Half maximal effective concentration = 1.35 ng mL^-1 (fitted to Sandler et al., 1992)

    hill_vas <- 2.7
    label("Hill coefficient for VAS pain score, gamma_VAS (unitless)") # Table 3, VAS pain score, Hill coefficient = 2.7 (fitted to Sandler et al., 1992)

    # ---- Residual error (deterministic model; no residual SD reported) ----
    addSd_vent <- fixed(0)
    label("Additive residual SD on minute ventilation; not reported in Bahrami 2022 (L/min)") # Deterministic simulation model; no residual SD reported

    addSd_vas <- fixed(0)
    label("Additive residual SD on VAS pain score; not reported in Bahrami 2022 (unitless)") # Section 2.1.4.2 reports calibration RMSD = 0.471 only; deterministic simulation model
  })

  model({
    # Back-transformed structural PD parameters
    ke0_ventilation <- exp(lke0_ventilation)
    e0_ventilation <- exp(le0_ventilation)
    emax_ventilation <- exp(lemax_ventilation)
    ec50_ventilation <- exp(lec50_ventilation)

    ke0_vas <- exp(lke0_vas)
    e0_vas <- exp(le0_vas)
    emax_vas <- exp(lemax_vas)
    ec50_vas <- exp(lec50_vas)

    # Biophase (effect-site) equilibration ODEs (Equation 12, Section 2.1.3):
    #   d(c_{e,i})/dt = k_{e,i} * (c_p - c_{e,i})
    # effect1 = c_{e,rd} (ventilation); effect2 = c_{e,VAS} (analgesia).
    d/dt(effect1) <- ke0_ventilation * (Cc - effect1)
    d/dt(effect2) <- ke0_vas * (Cc - effect2)

    # Guard against tiny negative numerical undershoot before raising to
    # non-integer Hill exponents (2.68 and 2.7).
    ce_ventilation <- max(effect1, 0)
    ce_vas <- max(effect2, 0)

    # Inhibitory sigmoidal Emax drug effects (Equation 13, Section 2.1.3.1;
    # Equation 22, Section 3.2):
    #   E_i = E_i^0 - E_i^max * c_{e,i}^{gamma_i} / (EC_{50,i}^{gamma_i} + c_{e,i}^{gamma_i})
    vent <- e0_ventilation - emax_ventilation *
      (ce_ventilation^hill_ventilation /
        (ec50_ventilation^hill_ventilation + ce_ventilation^hill_ventilation))

    vas <- e0_vas - emax_vas *
      (ce_vas^hill_vas /
        (ec50_vas^hill_vas + ce_vas^hill_vas))

    vent ~ add(addSd_vent)
    vas ~ add(addSd_vas)
  })
}
