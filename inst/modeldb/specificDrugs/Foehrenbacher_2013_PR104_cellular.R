Foehrenbacher_2013_PR104_cellular <- function() {
  description <- paste(
    "QSP. In vitro / preclinical (SiHa cervical carcinoma and HCT116 colon",
    "carcinoma cells, plus a POR-overexpressing HCT116/sPOR#6 subline; nude-mouse",
    "xenograft tissue parameterization). Foehrenbacher 2013 cellular",
    "pharmacokinetic/pharmacodynamic model for the hypoxia-activated pre-prodrug",
    "PR-104, acting through its systemically-generated prodrug PR-104A. Eight ODEs",
    "carry three chemical species -- the prodrug PR-104A and its two cytotoxic",
    "reduced metabolites PR-104H (hydroxylamine) and PR-104M (amine) -- each in an",
    "extracellular and an intracellular compartment coupled by first-order",
    "membrane transfer. Intracellular bioreductive activation of PR-104A to",
    "PR-104H is oxygen-inhibited through a hyperbolic term (equation 3) that",
    "interpolates between an anoxic maximum kmetA,max and an aerobic minimum",
    "kmetA,min, so activation is near-maximal under anoxia and largely switched",
    "off in well-oxygenated cells; PR-104H is then metabolised onward to PR-104M.",
    "Two alternative cell-kill readouts are computed side by side from",
    "intracellular AUC: a 'bystander' model driven by PR-104H + PR-104M exposure",
    "(equation 4) and a 'no bystander' model driven by PR-104A exposure scaled by",
    "its oxygen-dependent rate of reduction (equation 5). The paper's conclusion",
    "is that bystander effects contribute ~30% (SiHa) to ~50% (HCT116) of PR-104",
    "antitumor activity. Deterministic: no IIV and no residual error are carried.",
    "SCOPE -- this is the WELL-MIXED (no-gradient) limit of the paper's equations",
    "(1) and (2). The published headline model is spatially resolved: the same",
    "equations are solved with a Laplacian diffusion term by Green's function",
    "methods over a digitized FaDu tumor microvascular network, which rxode2",
    "cannot express and whose geometry was not available when this model was",
    "built. Tissue diffusion coefficients are therefore NOT parameters of this",
    "file. Defaults are the SiHa parameter set of Table S1; the vignette gives",
    "the HCT116/WT and HCT116/sPOR#6 sets. See the vignette for what this scope",
    "does and does not reproduce.",
    sep = " "
  )
  reference <- paste(
    "Foehrenbacher A, Patel K, Abbattista MR, Guise CP, Secomb TW, Wilson WR,",
    "Hicks KO (2013). The role of bystander effects in the antitumor activity of",
    "the hypoxia-activated prodrug PR-104. Front Oncol 3:263.",
    "doi:10.3389/fonc.2013.00263. PMCID: PMC3791487.",
    "Model equations from main-text equations (1)-(5); parameter values from",
    "Supplementary Table S1 (SiHa and HCT116 columns) and the main-text result",
    "for the HCT116/sPOR#6 subline.",
    sep = " "
  )
  vignette <- "Foehrenbacher_2013_PR104"

  # Every state is a chemical species of the PR-104A activation cascade held in
  # one of two subcellular spaces. None maps onto a canonical PK compartment
  # role: `central` / `peripheral1` describe a body-level disposition model,
  # whereas these are the extracellular medium and the cytosol of one cell
  # population. The canonical `int_tumor` / `is_tumor` PBPK sub-compartment pair
  # carries only ONE species per organ and so cannot hold three. Suffixes:
  # `_ec` extracellular, `_ic` intracellular. Mirrors the sibling extraction
  # Hong_2019_evofosfamide_cellular, of which this paper is the predecessor.
  paper_specific_compartments <- c(
    "pr104a_ec",
    "pr104a_ic",
    "pr104h_ec",
    "pr104h_ic",
    "pr104m_ec",
    "pr104m_ic",
    "auc_pr104a_ic",
    "auc_metab_ic"
  )

  paper_specific_parameters <- c(
    "auc10_pr104a",
    "kinstab_pr104a",
    "kinstab_pr104h",
    "kinstab_pr104m",
    "kmemin_pr104a",
    "kmemin_pr104h",
    "kmemin_pr104m",
    "kmemout_pr104a",
    "kmemout_pr104h",
    "kmemout_pr104m",
    "kmetamax",
    "kmetamin",
    "kmeth",
    "kmetm"
  )
  units <- list(
    time = "h",
    dosing = paste(
      "uM (the states are CONCENTRATIONS, not amounts; an rxode2 dose record",
      "into pr104a_ec sets the initial extracellular prodrug concentration, so",
      "amt = 60 means 60 uM PR-104A in the medium as in Figure 3A)",
      sep = " "
    ),
    concentration = "uM"
  )
  dosing <- c("pr104a_ec", "pr104h_ec")

  covariateData <- list(
    STIM_OXYGEN_UM = list(
      description = paste(
        "Oxygen concentration in the medium / tissue surrounding the cells.",
        "Sets the degree of inhibition of bioreductive PR-104A activation",
        "through equation (3) and, in the 'no bystander' cell-kill model, scales",
        "exposure to cell kill through equation (5).",
        sep = " "
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-record covariate; constant within an experimental arm. Anchors used",
        "by the source: 0 uM = anoxia (95% N2 gas phase, < 10 ppm O2); 180 uM =",
        "humidified 20% O2 in the gas phase; < 1 uM is the source's definition of",
        "the tumor hypoxic fraction (threshold for 2-nitroimidazole binding).",
        "KO2 for PR-104A activation is 0.126 uM; this model works in uM",
        "throughout.",
        sep = " "
      ),
      source_name = "[O2]"
    )
  )

  # Every species state holds a CONCENTRATION (uM) rather than an amount,
  # because equations (1) and (2) are written per unit volume of the respective
  # phase. `specimen` is "tumor" for the species states: the cells are SiHa
  # cervical / HCT116 colon carcinoma cells, whether grown as single-cell
  # suspensions, as multicellular layers, or as a xenograft microregion. The two
  # AUC states are bookkeeping integrators feeding the PD readouts.
  compartmentData <- list(
    pr104a_ec = list(analyte = "PR-104A (prodrug)", units = "uM", specimen = "tumor", verified = TRUE),
    pr104a_ic = list(analyte = "PR-104A (prodrug)", units = "uM", specimen = "tumor", verified = TRUE),
    pr104h_ec = list(
      analyte = "PR-104H (hydroxylamine reduced metabolite)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    pr104h_ic = list(
      analyte = "PR-104H (hydroxylamine reduced metabolite)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    pr104m_ec = list(
      analyte = "PR-104M (amine reduced metabolite)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    pr104m_ic = list(
      analyte = "PR-104M (amine reduced metabolite)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    auc_pr104a_ic = list(
      analyte = "cumulative intracellular PR-104A exposure",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_metab_ic = list(
      analyte = "cumulative intracellular PR-104H + PR-104M exposure",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = paste(
      "in vitro (SiHa human cervical carcinoma and HCT116 human colon carcinoma",
      "cell lines; HCT116/sPOR#6 POR-overexpressing subline) + mouse",
      "(CD-1 nude and NIH-III nude xenograft tissue parameterization)",
      sep = " "
    ),
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = paste(
      "SiHa cervical carcinoma and HCT116 colon carcinoma; hypoxic tumor",
      "microenvironment",
      sep = " "
    ),
    dose_range = paste(
      "10-300 uM PR-104A (SiHa) or 2-40 uM PR-104A (HCT116) added to single-cell",
      "suspensions / multicellular-layer donor compartments in vitro;",
      "562 umol/kg i.p. PR-104 in nude mice for the in vivo xenograft data",
      sep = " "
    ),
    notes = paste(
      "Not a patient population. Cellular PK parameters (kmetN, keiN, kieN) were",
      "fitted simultaneously to single-cell-suspension concentration-time data",
      "by nonlinear mixed effects (NONMEM 7, FOCE-I, ADVAN13), allowing for",
      "intra- and inter-experiment variability; residual unexplained variation",
      "was 24% (SiHa) and 16.5% (HCT116). Diffusion coefficients DN and the",
      "intracellular volume fraction phicell were then determined from",
      "multicellular-layer transport data with the cellular PK parameters fixed.",
      "The SR-PK/PD model used the population mean of each parameter with no IIV.",
      "The HCT116/sPOR#6 subline shares the HCT116/WT parameter set apart from a",
      "20.4-fold higher anoxic activation rate kmetA,max (0.0159 x 1.133 ... see",
      "the vignette). phicell is 0.313 (SiHa) or 0.465 (HCT116) in tumors and",
      "MCLs; single-cell suspensions have a smaller cell volume fraction set per",
      "experiment from cell number and median cell volume.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Foehrenbacher 2013 Supplementary Table S1 lists every parameter. The
    # source reports all rate constants in SECONDS^-1; this file keeps the
    # printed s^-1 values here so each number is a literal source trace, and
    # converts to h^-1 with an explicit * 3600 in model(). AUC10 is printed in
    # uM*h and the model time unit is h, so the PD equations need no conversion.
    #
    # Defaults are the SiHa column of Table S1. Every parameter is fixed(): none
    # is estimated by this file. The source fitted the cellular-PK constants by
    # NONMEM and fixed the instability constants from cell-free medium decay;
    # either way they enter here as published point estimates of a deterministic
    # mechanistic model.
    #
    # NOT included: the tissue diffusion coefficients DN (SiHa: 4.42e-7 PR-104A,
    # 6.24e-7 PR-104H, 4.29e-7 PR-104M cm^2/s; HCT116: 1.44e-7 for all three)
    # and the systemic inflow AUCs (boundary values for the spatial solve).
    # They multiply the Laplacian term of equation (1), which is identically
    # zero in this well-mixed scope, so carrying them would imply a spatial
    # capability this file does not have.
    # =====================================================================

    # --- Volume fraction -------------------------------------------------
    f_volume_intracellular <- fixed(0.313); label("Intracellular volume fraction of the tissue or culture (unitless)") # Table S1 'phi_i' SiHa = 0.313 +/- 28% (HCT116 0.465)

    # --- Oxygen-dependent bioreductive activation of PR-104A -------------
    #     Equation (3): kmetA = kmetamin + (kmetamax - kmetamin) * ko2/(ko2+[O2])
    ic50_oxygen <- fixed(0.126); label("Oxygen concentration for half-maximum PR-104A activation (uM)") # Table S1 'KO2' = 0.126 uM +/- 17% (common to SiHa and HCT116)
    kmetamax <- fixed(0.0159); label("Maximum (anoxic) rate constant for intracellular PR-104A reduction to PR-104H (1/s)") # Table S1 'kmetA,max' SiHa = 0.0159 +/- 36% (HCT116/WT 9.00e-4; HCT116/sPOR#6 1.8e-2)
    kmetamin <- fixed(9.70e-4); label("Minimum (aerobic) rate constant for intracellular PR-104A reduction to PR-104H (1/s)") # Table S1 'kmetA,min' SiHa = 9.70e-4 (assumed 0.061 x kmetA,max; HCT116 2.07e-5)

    # --- Downstream intracellular metabolism of the reduced metabolites --
    kmeth <- fixed(5.17e-3); label("Rate constant for intracellular metabolism of PR-104H to PR-104M (1/s)") # Table S1 'kmetH' SiHa = 5.17e-3 +/- 23% (HCT116 1.5e-2)
    kmetm <- fixed(0.0120); label("Rate constant for intracellular metabolism of PR-104M to downstream products (1/s)") # Table S1 'kmetM' SiHa = 0.0120 +/- 37% (HCT116 3.0e-3)

    # --- Non-enzymatic instability (loss in BOTH compartments) -----------
    #     Source symbol kinstabN; measured in cell-free medium, O2-independent.
    kinstab_pr104a <- fixed(1.83e-5); label("Non-enzymatic loss rate constant of PR-104A, both compartments (1/s)") # Table S1 'kinstabA' = 1.83e-5 s^-1
    kinstab_pr104h <- fixed(9.33e-4); label("Non-enzymatic loss rate constant of PR-104H, both compartments (1/s)") # Table S1 'kinstabH' = 9.33e-4 s^-1
    kinstab_pr104m <- fixed(1.67e-3); label("Non-enzymatic loss rate constant of PR-104M, both compartments (1/s)") # Table S1 'kinstabM' = 1.67e-3 s^-1

    # --- Membrane transfer rate constants --------------------------------
    #     Named kmemin_/kmemout_ rather than kin/kout because the canonical
    #     nlmixr2lib kin/kout are indirect-response turnover constants, a
    #     different quantity from a plasma-membrane transfer rate. kmemin = keiN
    #     (extracellular -> intracellular, into the cell); kmemout = kieN
    #     (intracellular -> extracellular).
    kmemin_pr104a <- fixed(0.0348); label("PR-104A extracellular-to-intracellular transfer rate constant keiA (1/s)") # Table S1 'keiA' SiHa = 0.0348 +/- 32% (HCT116 5.0e-2)
    kmemout_pr104a <- fixed(0.0348); label("PR-104A intracellular-to-extracellular transfer rate constant kieA (1/s)") # Table S1 'kieA' SiHa = 0.0348 +/- 32% (HCT116 1.0e-2; keiN:kieN = 1 assumed for SiHa)
    kmemin_pr104h <- fixed(0.0160); label("PR-104H extracellular-to-intracellular transfer rate constant keiH (1/s)") # Table S1 'keiH' SiHa = 0.0160 +/- 20% (HCT116 1.5e-2)
    kmemout_pr104h <- fixed(0.0160); label("PR-104H intracellular-to-extracellular transfer rate constant kieH (1/s)") # Table S1 'kieH' SiHa = 0.0160 +/- 20% (HCT116 5.0e-3)
    kmemin_pr104m <- fixed(0.0160); label("PR-104M extracellular-to-intracellular transfer rate constant keiM (1/s)") # Table S1 'keiM' SiHa = 0.0160 +/- 20% (HCT116 1.5e-2; keiH = keiM assumed)
    kmemout_pr104m <- fixed(0.0160); label("PR-104M intracellular-to-extracellular transfer rate constant kieM (1/s)") # Table S1 'kieM' SiHa = 0.0160 +/- 20% (HCT116 5.0e-3; kieH = kieM assumed)

    # --- Pharmacodynamics: intracellular AUC giving 10% clonogenic survival
    auc10_metabolite <- fixed(9.20); label("Intracellular PR-104H + PR-104M AUC giving 10% clonogenic survival (uM*h)") # Table S1 'AUC10 H+M' SiHa = 9.20 +/- 28% uM.h (equation 4; HCT116 7.64)
    auc10_pr104a <- fixed(9.67); label("Intracellular PR-104A AUC giving 10% clonogenic survival under anoxia (uM*h)") # Table S1 'AUC10 A' SiHa = 9.67 +/- 6.4% uM.h (equation 5; HCT116 76.9)
  })

  model({
    # ===================================================================
    # 0. Unit conversion. All source rate constants are per SECOND; the model
    #    time unit is h. AUC10 is already in uM*h.
    # ===================================================================
    sPerH <- 3600 # s/h, converts every published rate constant to the model time unit

    kmInA <- kmemin_pr104a * sPerH
    kmOutA <- kmemout_pr104a * sPerH
    kmInH <- kmemin_pr104h * sPerH
    kmOutH <- kmemout_pr104h * sPerH
    kmInM <- kmemin_pr104m * sPerH
    kmOutM <- kmemout_pr104m * sPerH

    kdegA <- kinstab_pr104a * sPerH
    kdegH <- kinstab_pr104h * sPerH
    kdegM <- kinstab_pr104m * sPerH

    kmetHr <- kmeth * sPerH
    kmetMr <- kmetm * sPerH
    kmetamaxr <- kmetamax * sPerH
    kmetaminr <- kmetamin * sPerH

    # ===================================================================
    # 1. Oxygen dependence of PR-104A bioreductive activation. Equation (3):
    #    kmetA = kmetA,min + (kmetA,max - kmetA,min) * KO2 / (KO2 + [O2]).
    #    At [O2] = 0, kmetA = kmetA,max; as [O2] -> Inf, kmetA = kmetA,min.
    #    fo2 = kmetA / kmetA,max is the fraction f([O2]) used in equation (5).
    # ===================================================================
    kmetA <- kmetaminr + (kmetamaxr - kmetaminr) * ic50_oxygen / (ic50_oxygen + STIM_OXYGEN_UM)
    fo2 <- kmetA / kmetamaxr

    # ===================================================================
    # 2. Phase-volume ratio. Equations (1) and (2) are written per unit volume
    #    of each phase and the membrane flux term is multiplied by phi_i in
    #    BOTH, so dividing equation (1) through by phi_e leaves the extracellular
    #    side scaled by phi_i / phi_e while the intracellular side is unscaled.
    #    That asymmetry is what conserves mass.
    # ===================================================================
    phiRatio <- f_volume_intracellular / (1 - f_volume_intracellular)

    # ===================================================================
    # 3. The cascade. Equation (1) governs each extracellular species and
    #    equation (2) each intracellular species, with the Laplacian term
    #    D * del^2(Ce) dropped (well-mixed scope, see description). Metabolism
    #    (kmet) is intracellular only; non-enzymatic loss (kinstab) acts in both
    #    compartments; the A -> H -> M cascade proceeds via kmet intracellularly.
    #
    #    PR-104A --kmetA--> PR-104H --kmetH--> PR-104M --kmetM--> (sink)  [cells]
    #    each species also lost to kinstab in both phases.
    # ===================================================================
    d/dt(pr104a_ec) <- -phiRatio * (kmInA * pr104a_ec - kmOutA * pr104a_ic) -
      kdegA * pr104a_ec
    d/dt(pr104a_ic) <- kmInA * pr104a_ec - kmOutA * pr104a_ic -
      kdegA * pr104a_ic - kmetA * pr104a_ic

    d/dt(pr104h_ec) <- -phiRatio * (kmInH * pr104h_ec - kmOutH * pr104h_ic) -
      kdegH * pr104h_ec
    d/dt(pr104h_ic) <- kmInH * pr104h_ec - kmOutH * pr104h_ic -
      kdegH * pr104h_ic - kmetHr * pr104h_ic + kmetA * pr104a_ic

    d/dt(pr104m_ec) <- -phiRatio * (kmInM * pr104m_ec - kmOutM * pr104m_ic) -
      kdegM * pr104m_ec
    d/dt(pr104m_ic) <- kmInM * pr104m_ec - kmOutM * pr104m_ic -
      kdegM * pr104m_ic - kmetMr * pr104m_ic + kmetHr * pr104h_ic

    # ===================================================================
    # 4. Intracellular exposure integrators feeding the PD models. Equation (4)
    #    is driven by PR-104H + PR-104M; the two metabolites are assumed equally
    #    potent (main text, citing their similar antiproliferative activity).
    # ===================================================================
    d/dt(auc_pr104a_ic) <- pr104a_ic
    d/dt(auc_metab_ic) <- pr104h_ic + pr104m_ic

    # ===================================================================
    # 5. Cell kill. Equations (4) and (5). Log cell kill is -log10(SF), so an
    #    intracellular AUC equal to AUC10 gives exactly 1 log of kill, i.e. 10%
    #    clonogenic survival -- the definition of AUC10. The 'no bystander'
    #    readout is scaled by f([O2]), the oxygen-dependence of PR-104A
    #    cytotoxicity (equation 5).
    # ===================================================================
    lck_bystander <- auc_metab_ic / auc10_metabolite # equation (4), 'bystander' model
    lck_nobystander <- fo2 * auc_pr104a_ic / auc10_pr104a # equation (5), 'no bystander' model

    sf_bystander <- 10^(-lck_bystander) # surviving fraction, 'bystander' model
    sf_nobystander <- 10^(-lck_nobystander) # surviving fraction, 'no bystander' model

    # No residual-error model and no IIV. Foehrenbacher 2013 fits deterministic
    # reaction-diffusion solutions and carries population means into the SR-PK/PD
    # model with no between-experiment variance; the reported RUV (24% SiHa,
    # 16.5% HCT116) and parameter CVs are not propagated into the simulations.
  })
}
