Eissing_2021_aflibercept_brolucizumab_ranibizumab <- function() {
  description <- "Deterministic one-compartment vitreous PK model of three intravitreal anti-VEGF agents (aflibercept 2 mg, brolucizumab 6 mg, ranibizumab 0.5 mg) with literature-fixed vitreous half-lives (9.1, 5.1 and 7.2 days) and a 4 mL vitreous volume, reporting molar vitreous concentrations against VEGF-suppression threshold concentrations (Eissing 2021). The aflibercept and ranibizumab thresholds are the vitreous molar concentrations at their published aqueous VEGF-suppression durations (71 and 36 days); the brolucizumab threshold is a binding-affinity (KD) weighted interpolation between them. No IIV, no residual error, no target-mediated disposition."
  reference <- "Eissing T, Stewart MW, Qian CX, Rittenhouse KD. Durability of VEGF Suppression With Intravitreal Aflibercept and Brolucizumab: Using Pharmacokinetic Modeling to Understand Clinical Outcomes. Transl Vis Sci Technol. 2021;10(4):9. doi:10.1167/tvst.10.4.9. PMID: 34003985; PMCID: PMC8054631."
  vignette <- "Eissing_2021_aflibercept_brolucizumab_ranibizumab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "nmol/L (molar vitreous concentration; the paper plots mol/L, 1 nmol/L = 1e-9 mol/L)"
  )
  dosing <- c(
    "vitreous_aflibercept",
    "vitreous_brolucizumab",
    "vitreous_ranibizumab"
  )

  compartmentData <- list(
    vitreous_aflibercept = list(
      analyte = "aflibercept",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    ),
    vitreous_brolucizumab = list(
      analyte = "brolucizumab",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    ),
    vitreous_ranibizumab = list(
      analyte = "ranibizumab",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NULL,
    n_studies = NULL,
    disease_state = "Neovascular (wet) age-related macular degeneration (choroidal neovascularization secondary to nAMD).",
    dose_range = "Labelled single intravitreal doses: aflibercept 2 mg, brolucizumab 6 mg, ranibizumab 0.5 mg; multiple-dose simulations follow the OSPREY (aflibercept 2 mg and brolucizumab 6 mg, 3 monthly loading doses then q8w, brolucizumab q12w from week 32) and HAWK/HARRIER (3 monthly loading doses, then aflibercept q8w and brolucizumab q12w to week 96) schedules.",
    notes = "Not fitted to individual data. All parameters are fixed from the literature (Eissing 2021 Tables 1-2): vitreous half-lives were taken from aqueous-humour (aflibercept, Do 2020; ranibizumab, Krohne 2012) or serum (brolucizumab, Holz 2016) concentration-time data under a flip-flop assumption, and VEGF-suppression durations from aqueous VEGF measurements (aflibercept, Fauser 2014; ranibizumab, Muether 2013). OSPREY (n = 89) visual-acuity data were overlaid on the simulations, not used to fit them."
  )

  ini({
    # Vitreous volume (Eissing 2021 Methods, Model Development: 'based on a
    # vitreous volume of 4 mL'). Shared by all three agents.
    lv_vitreous <- fixed(log(0.004)); label("Vitreous volume (L)") # Methods 'Model Development': vitreous volume 4 mL, fixed

    # First-order vitreous elimination rate constants, kel = log(2) / t1/2, from
    # the 'Representative vitreous half-life used in the model' row of Table 1
    # (also Table 2, 'Selected ... half-life for model').
    lkel_aflibercept <- fixed(log(log(2) / 9.1)); label("Aflibercept vitreous elimination rate constant (1/day)") # Table 1 'Representative vitreous half-life used in the model' IVT-AFL = 9.1 days
    lkel_brolucizumab <- fixed(log(log(2) / 5.1)); label("Brolucizumab vitreous elimination rate constant (1/day)") # Table 1 'Representative vitreous half-life used in the model' IVT-BRO = 5.1 days
    lkel_ranibizumab <- fixed(log(log(2) / 7.2)); label("Ranibizumab vitreous elimination rate constant (1/day)") # Table 1 'Representative vitreous half-life used in the model' IVT-RAN = 7.2 days

    # Molecular weights convert the mass dose to a molar vitreous concentration.
    mw_aflibercept <- fixed(115000); label("Aflibercept molecular weight (g/mol)") # Table 1 'Molecular weight, kDa' IVT-AFL = 115
    mw_brolucizumab <- fixed(26000); label("Brolucizumab molecular weight (g/mol)") # Table 1 'Molecular weight, kDa' IVT-BRO = 26
    mw_ranibizumab <- fixed(48000); label("Ranibizumab molecular weight (g/mol)") # Table 1 'Molecular weight, kDa' IVT-RAN = 48

    # VEGF165 equilibrium dissociation constants, used only in the brolucizumab
    # threshold weighting (aspect ratio AR). Entered in nmol/L (1 pM = 0.001 nM).
    kd_aflibercept <- fixed(0.00057); label("Aflibercept VEGF165 equilibrium dissociation constant KD (nmol/L)") # Table 1 'VEGF165 binding affinity (KD), pM' IVT-AFL = 0.57
    kd_brolucizumab <- fixed(0.288); label("Brolucizumab VEGF165 equilibrium dissociation constant KD (nmol/L)") # Table 1 'VEGF165 binding affinity (KD), pM' IVT-BRO = 288
    kd_ranibizumab <- fixed(0.467); label("Ranibizumab VEGF165 equilibrium dissociation constant KD (nmol/L)") # Table 1 'VEGF165 binding affinity (KD), pM' IVT-RAN = 467

    # VEGF-suppression thresholds for aflibercept and ranibizumab: the vitreous
    # molar concentration at which the simulated single labelled dose crosses
    # the published aqueous VEGF-suppression duration (Methods, paragraph after
    # Table 1; Figure 1 horizontal dashed lines). Derived from printed Table 1
    # values as C0 * exp(-log(2) / t1/2 * duration):
    #   aflibercept: 4348 nM (2 mg / 115 kDa / 4 mL) * exp(-log(2)/9.1 * 71) = 19.48 nM
    #   ranibizumab: 2604 nM (0.5 mg / 48 kDa / 4 mL) * exp(-log(2)/7.2 * 36) = 81.38 nM
    # (ranibizumab: 36 days is exactly 5 half-lives, so 2604.2 / 32 = 81.38 nM).
    lcthres_aflibercept <- fixed(log(19.48)); label("Aflibercept vitreous VEGF-suppression threshold (nmol/L)") # Derived: Table 1 initial molar concentration 4.348e-6 mol/L, half-life 9.1 days, aqueous VEGF suppression duration 71 days; Figure 1 purple dashed line ~2e-8 mol/L
    lcthres_ranibizumab <- fixed(log(81.38)); label("Ranibizumab vitreous VEGF-suppression threshold (nmol/L)") # Derived: Table 1 initial molar concentration 2.604e-6 mol/L, half-life 7.2 days, aqueous VEGF suppression duration 36 days; Figure 1 pink dashed line ~8e-8 mol/L
  })
  model({
    v_vitreous <- exp(lv_vitreous)
    kel_aflibercept <- exp(lkel_aflibercept)
    kel_brolucizumab <- exp(lkel_brolucizumab)
    kel_ranibizumab <- exp(lkel_ranibizumab)
    cthres_aflibercept <- exp(lcthres_aflibercept)
    cthres_ranibizumab <- exp(lcthres_ranibizumab)

    # Brolucizumab VEGF-suppression threshold (Eissing 2021 Methods equation):
    # Threshold_BRO = (AR * Threshold_RAN + Threshold_AFL) / (1 + AR), with the
    # aspect ratio AR = (KD_BRO - KD_AFL) / (KD_RAN - KD_BRO). The printed
    # '/1+AR' is read as '/(1 + AR)', the only reading that keeps the
    # brolucizumab threshold between the aflibercept (lower) and ranibizumab
    # (upper) bounds as the Methods state, and that reproduces the 51-day
    # representative duration.
    ar_kd <- (kd_brolucizumab - kd_aflibercept) / (kd_ranibizumab - kd_brolucizumab)
    cthres_brolucizumab <- (ar_kd * cthres_ranibizumab + cthres_aflibercept) / (1 + ar_kd)

    # Linear one-compartment vitreous elimination (flip-flop: the vitreous exit
    # is the rate-limiting step, so the aqueous or serum half-life is the
    # vitreous half-life). Multiple doses superpose linearly.
    d/dt(vitreous_aflibercept) <- -kel_aflibercept * vitreous_aflibercept
    d/dt(vitreous_brolucizumab) <- -kel_brolucizumab * vitreous_brolucizumab
    d/dt(vitreous_ranibizumab) <- -kel_ranibizumab * vitreous_ranibizumab

    # Molar vitreous concentration in nmol/L: mg / (g/mol) / L = mmol/L, times 1e6.
    C_vitreous_aflibercept <- vitreous_aflibercept / mw_aflibercept / v_vitreous * 1e6
    C_vitreous_brolucizumab <- vitreous_brolucizumab / mw_brolucizumab / v_vitreous * 1e6
    C_vitreous_ranibizumab <- vitreous_ranibizumab / mw_ranibizumab / v_vitreous * 1e6

    # 1 while the vitreous concentration is at or above the agent's
    # VEGF-suppression threshold, 0 once it falls below.
    vegf_supp_aflibercept <- 0
    if (C_vitreous_aflibercept >= cthres_aflibercept) vegf_supp_aflibercept <- 1
    vegf_supp_brolucizumab <- 0
    if (C_vitreous_brolucizumab >= cthres_brolucizumab) vegf_supp_brolucizumab <- 1
    vegf_supp_ranibizumab <- 0
    if (C_vitreous_ranibizumab >= cthres_ranibizumab) vegf_supp_ranibizumab <- 1
  })
}
