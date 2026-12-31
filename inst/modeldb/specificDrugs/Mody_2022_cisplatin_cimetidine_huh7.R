Mody_2022_cisplatin_cimetidine_huh7 <- function() {
  description <- "In vitro (Huh7 human hepatocellular-carcinoma cell line; OCT2-negative). Cellular-level pharmacodynamic (PD) model for the single-agent and combined anticancer effects of cisplatin (CIS) and cimetidine (CIM) on percent cell viability over 96 h (Mody 2022 Eqs 3, 4a-4e and 5a-5i; Table 2, Huh7 column). The paper assumes no change in drug concentration and no degradation in the culture medium, so each drug's driving concentration is CONSTANT and enters as a covariate (CONC_CISPLATIN_UM, CONC_CIMETIDINE_UM) rather than a decaying ODE state. Each drug stimulates cell death through a capacity-limited Hill function whose signal is delayed by a three-compartment signal-transduction transit chain (transit1_<drug> to transit3_<drug>, first-order rate ktr = 1/tau). The two terminal transit signals act ADDITIVELY on the loss term of an exponentially growing viability state (Eq 5i). The drug-drug interaction parameter psi multiplies the CIS half-maximal killing concentration kc50_cisplatin ONLY (Eq 5a); psi > 1 is antagonistic, psi < 1 synergistic and psi = 1 additive. Estimated psi is 0.96 (slightly synergistic/additive) in the OCT2-negative Huh7 line. Setting psi = 1 recovers the paper's single-agent CIS equations (Eq 4a-4e) exactly, which is how the single-agent arms were fitted. No IIV or residual error was estimated (Table 2 reports point estimates with %RSE only). Sibling models: Mody_2022_cisplatin_cimetidine_mdamb468 (the OCT2-positive cell line) and Mody_2022_cisplatin_cimetidine_static_huh7 (the 72-h static concentration-response fit)."
  reference <- paste(
    "Mody H, Vaidya TR, Ait-Oudhia S (2023).",
    "Pharmacodynamic Modeling to Evaluate the Impact of Cimetidine,",
    "an OCT2 Inhibitor, on the Anticancer Effects of Cisplatin.",
    "Cells 12(1):57.",
    "doi:10.3390/cells12010057.",
    sep = " "
  )
  vignette <- "Mody_2022_cisplatin_cimetidine_cancer"

  units <- list(
    time = "h",
    dosing = "not applicable (drug exposure enters as the constant concentration covariates)",
    concentration = "uM (both drug concentration covariates); % (cell viability, the PD readout)"
  )

  depends <- c("CONC_CISPLATIN_UM", "CONC_CIMETIDINE_UM")

  compartmentData <- list(
    transit1_cisplatin = list(
      analyte = "cisplatin cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2_cisplatin = list(
      analyte = "cisplatin cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3_cisplatin = list(
      analyte = "cisplatin cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1_cimetidine = list(
      analyte = "cimetidine cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2_cimetidine = list(
      analyte = "cimetidine cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3_cimetidine = list(
      analyte = "cimetidine cell-death signal",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    viability = list(analyte = "cell viability", units = "%", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    CONC_CISPLATIN_UM = list(
      description = "Nominal cisplatin concentration applied to the well",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimentally controlled assay input, constant over the exposure (no medium degradation assumed). Time-course single-agent levels 0.05-25 uM; combination levels 0.05, 0.1, 0.5 and 1 uM crossed with the six CIM levels (24 combinations).",
      source_name = "CIS concentration (Methods 2.4; Figures 4-5)"
    ),
    CONC_CIMETIDINE_UM = list(
      description = "Nominal cimetidine concentration applied to the well",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimentally controlled assay input, constant over the exposure (no medium degradation assumed). Time-course levels 0.05-4 mM = 50-4000 uM. Reported in mM in the paper; carried in uM here for consistency with CONC_CISPLATIN_UM and with the Table 2 SC50,CIM, which is reported in uM.",
      source_name = "CIM concentration (Methods 2.4; Figures 4-5)"
    )
  )

  population <- list(
    species = "in vitro (Huh7 human hepatocellular-carcinoma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Hepatocellular carcinoma (HCC); OCT2-negative. Huh7 cells seeded at 5 x 10^3 cells per well (100 uL) of a 96-well plate, incubated overnight, then exposed to CIS, CIM or their combination and assayed for viability with CCK-8 (absorbance 450 nm) over 96 h.",
    dose_range = "CIS 0.05-25 uM, CIM 0.05-4 mM, and 24 CIS x CIM combinations (time-course).",
    cell_line = "Huh7 (ATCC, Manassas, VA); OCT2-negative human hepatocellular carcinoma.",
    culture = "DMEM with fetal bovine serum, MEM non-essential amino acids, sodium bicarbonate and penicillin/streptomycin; 37 C, humidified; passaged with 0.25% trypsin / 2.21 mM EDTA.",
    notes = "No between-well or between-experiment random effects were estimated; Table 2 reports point estimates with %RSE only. Experiments were run in at least triplicate against matched vehicle controls. Single-agent arms were fitted first (psi = 1), then the single-agent parameters were fixed and psi estimated from the combination data."
  )

  paper_specific_parameters <- c("lsf_kc50_combination")

  ini({
    # ================================================================
    # CELLULAR-LEVEL PD PARAMETERS -- Mody 2022 Table 2, Huh7 column
    # ================================================================
    lrbase <- fixed(log(100))
    label("Baseline percent cell viability R0 (%)") # Table 2: 100 (Fixed)
    lkgrow <- log(0.011)
    label("First-order cell growth rate constant kg (1/h)") # Table 2: 0.011 (3.32% RSE)

    lkkill_cisplatin <- log(0.038)
    label("Maximal CIS killing rate constant Smax,CIS (1/h)") # Table 2: 0.038 (9.63% RSE)
    lkc50_cisplatin <- log(4.27)
    label("CIS concentration for half-maximal killing rate SC50,CIS (uM)") # Table 2: 4.27 (6.32% RSE)
    lktr_cisplatin <- log(1.17)
    label("CIS cell-death transit rate constant 1/tau_CIS (1/h)") # Table 2: 1.17 (0.565% RSE)

    lkkill_cimetidine <- log(0.106)
    label("Maximal CIM killing rate constant Smax,CIM (1/h)") # Table 2: 0.106 (2.25% RSE)
    lkc50_cimetidine <- log(36886.97)
    label("CIM concentration for half-maximal killing rate SC50,CIM (uM)") # Table 2: 36886.97 uM = 36.9 mM (22.7% RSE)
    lktr_cimetidine <- log(1.92)
    label("CIM cell-death transit rate constant 1/tau_CIM (1/h)") # Table 2: 1.92 (0.698% RSE)

    # psi scales the CIS half-maximal killing concentration only (Eq 5a).
    # psi = 1 recovers the single-agent CIS model of Eqs 4a-4e.
    lsf_kc50_combination <- log(0.96)
    label("CIS-CIM interaction parameter psi; >1 antagonistic, <1 synergistic, =1 additive (unitless)") # Table 2: 0.96 (0.017% RSE)

    # ================================================================
    # RESIDUAL ERROR
    # ================================================================
    # Table 2 reports point estimates with %RSE only; no residual-error
    # magnitude is reported. Encoded as fixed(0) rather than an invented
    # value.
    addSd_viability <- fixed(0)
    label("Additive residual SD on percent cell viability; ZERO - not reported in source (%)")
  })

  model({
    rbase <- exp(lrbase)
    kgrow <- exp(lkgrow)
    kkill_cisplatin <- exp(lkkill_cisplatin)
    kc50_cisplatin <- exp(lkc50_cisplatin)
    ktr_cisplatin <- exp(lktr_cisplatin)
    kkill_cimetidine <- exp(lkkill_cimetidine)
    kc50_cimetidine <- exp(lkc50_cimetidine)
    ktr_cimetidine <- exp(lktr_cimetidine)
    sf_kc50_combination <- exp(lsf_kc50_combination)

    # ---- Capacity-limited stimulation of cell death ---------------
    # Eq 5a: psi scales the CIS half-maximal killing concentration ONLY.
    # Eq 5e: the CIM arm carries no interaction term. Drug concentrations
    # are the constant covariates (no medium degradation).
    kstim_cisplatin <- kkill_cisplatin * CONC_CISPLATIN_UM / (kc50_cisplatin * sf_kc50_combination + CONC_CISPLATIN_UM)
    kstim_cimetidine <- kkill_cimetidine * CONC_CIMETIDINE_UM / (kc50_cimetidine + CONC_CIMETIDINE_UM)

    # ---- Three-compartment signal-transduction transit chains -----
    # Eqs 4b-4d / 5b-5d (CIS) and 5f-5h (CIM); all chains start empty.
    d/dt(transit1_cisplatin) <- ktr_cisplatin * (kstim_cisplatin - transit1_cisplatin)
    d/dt(transit2_cisplatin) <- ktr_cisplatin * (transit1_cisplatin - transit2_cisplatin)
    d/dt(transit3_cisplatin) <- ktr_cisplatin * (transit2_cisplatin - transit3_cisplatin)

    d/dt(transit1_cimetidine) <- ktr_cimetidine * (kstim_cimetidine - transit1_cimetidine)
    d/dt(transit2_cimetidine) <- ktr_cimetidine * (transit1_cimetidine - transit2_cimetidine)
    d/dt(transit3_cimetidine) <- ktr_cimetidine * (transit2_cimetidine - transit3_cimetidine)

    # ---- Exponential growth with additive drug-induced death ------
    # Eq 5i. With CONC_CIMETIDINE_UM = 0 this reduces to Eq 4e for CIS
    # alone (and vice versa).
    d/dt(viability) <- kgrow * viability -
      (transit3_cisplatin + transit3_cimetidine) * viability
    viability(0) <- rbase

    viability ~ add(addSd_viability)
  })
}
