McClean_2026_btz043_pc1 <- function() {
  description <- "Bilinear exposure-response mixed-effects model for the first principal component (PC1) of a probabilistic principal component analysis of three sputum bacterial-load biomarkers -- log10 colony-forming units on solid medium, log10 MGIT time to positivity and log10 TB-MBLA 16S rRNA load -- during 14 days of BTZ-043 monotherapy in adults with drug-susceptible pulmonary tuberculosis. PC1 rises as bacterial load falls. The first-phase slope (up to a node fixed at 2.88 days) is an Emax function of the individual BTZ-043total (BTZ-043 plus metabolite M2) AUC(0-24); the second-phase slope is exposure-independent. Additive between-subject variability on the baseline, log-normal variability on the second slope, additive residual error. This is a $PRED regression on time and exposure with no differential equations and no dosing events; the driving exposure is supplied per subject as a covariate column."
  reference <- paste(
    "McClean MCW, Koele SE, Dreisbach J, Mirold-Mei S, Njeleka F, Mapamba D,",
    "Mtafya B, Phillips PPJ, De Jager VR, Dawson R, Narunsky K, Diacon AH,",
    "Svensson EM, Heinrich N, Casale FP, Hoelscher M. Modeling Treatment",
    "Response in Tuberculosis Early Bactericidal Activity Trials. CPT",
    "Pharmacometrics Syst Pharmacol. 2026;15(8):e70311.",
    "doi:10.1002/psp4.70311.",
    "Parameter values from Supporting Information Table S5 ('PK-PD model",
    "parameters for PC1 (MGIT TTP + CFU + TB-MBLA)'); PC1 loadings from",
    "Table 1. The driving exposure is produced by the population PK model",
    "modellib('Koele_2025_btz043').",
    sep = " "
  )
  vignette <- "McClean_2026_btz043"
  units <- list(time = "day", dosing = "mg", concentration = "unitless (PC1 score)")

  # No d/dt() states: pc1 is an algebraic prediction of a principal-component
  # score. It is not a registered output, so it is declared paper-specific.
  paper_specific_compartments <- c("pc1")
  paper_specific_parameters <- c("lslope2_pc1")

  covariateData <- list(
    AUC_BTZ043TOT = list(
      description = "Individual model-predicted BTZ-043total (BTZ-043 plus metabolite M2, as BTZ-043 mass equivalents) area under the plasma concentration-time curve over the 24 h dosing interval; drives the first-phase PC1 slope.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "McClean 2026 Methods 'Exposure-Response': 'BTZ-043total represents the sum of BTZ-043 and its instable metabolite M2, and the AUC values were derived from the population PK model developed as part of the original analysis [13]. In phase Ib, the AUC0-24 values were determined on Day 12, and in Phase IIa on Day 14.' Reference [13] is Koele 2025 (modellib('Koele_2025_btz043')); this is the same per-subject EXMET data item that drives modellib('Koele_2025_btz043_bacterialload'), whose EC50 of 16 900 is printed in ng/mL*h. McClean 2026 prints E50 without a unit; the unit is taken from that shared data item. Time-fixed per subject.",
      source_name = "BTZ-043total AUC0-24"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    disease_state = "Adults with drug-susceptible pulmonary tuberculosis enrolled in the PanACEA BTZ-043-02 Phase 1b/2a early bactericidal activity trial (NCT04044001).",
    dose_range = "Oral BTZ-043 250-1750 mg once daily for 14 days (Phase 1b ascending doses up to 1750 mg; Phase 2a randomised 3:3:3:2 to 250, 500 or 1000 mg BTZ-043 or HRZE standard of care).",
    sampling = "Overnight sputum at screening and Days 0, 2, 3, 4, 6, 8, 11 and 14, each aliquot assayed for solid-culture CFU, MGIT TTP and TB-MBLA; PC1 computed per patient and time point from all available assays.",
    regions = "South Africa (TASK, Cape Town; University of Cape Town Lung Institute)",
    notes = "McClean 2026 Methods: 24 Phase 1b and 54 Phase 2a participants (78 in total) contributed bacteriology data. PC1 explained 86% of the joint variance, with loadings -0.545 (log10 CFU), 0.602 (log10 MGIT TTP) and -0.584 (log10 TB-MBLA) (Table 1). The exposure-response analysis covers the BTZ-043-treated participants (68 in the original analysis, Koele 2025; McClean 2026 does not restate the count). Age, HIV status and study site were tested in a stepwise covariate search and none was retained."
  )

  ini({
    # -----------------------------------------------------------------------
    # McClean 2026 Supporting Information Table S5, 'PK-PD model parameters
    # for PC1 (MGIT TTP + CFU + TB-MBLA)'. Lower PC1 means higher bacterial
    # load, so the baseline is negative and both slopes are POSITIVE: PC1
    # rises by slope * t (Results 'PC1 as a Measure of Bacterial Burden').
    # -----------------------------------------------------------------------
    e0_pc1      <- -1.38             ; label("Baseline PC1 score (unitless)")                                   # Table S5 'Baseline PCA1 -1.38 (12%)'
    lemax_pc1   <- log(0.617)        ; label("Maximum first-phase rate of PC1 increase (1/day)")                # Table S5 'Emax slope 1 PC1 [/day] 0.617 (17%)'
    lec50       <- log(5430)         ; label("BTZ-043total AUC(0-24) giving half the maximum first-phase slope (ng*h/mL)") # Table S5 'E50 5430 (59%)'
    lslope2_pc1 <- log(0.109)        ; label("Second-phase rate of PC1 increase (1/day)")                       # Table S5 'Slope 2 PC1 [/day] 0.109 (13%)'
    lnode_time  <- fixed(log(2.88))  ; label("Node: time after the start of treatment at which the slope changes (day)") # Table S5 'Node [days] 2.88 FIX'; the Results text says 'a bi-linear model with the node at 3.2 days' (see the vignette Errata)

    # Between-subject variability. Methods: 'The IIV for the intercept of PCA
    # data was estimated on normal scale', so the baseline eta is additive.
    # Table S5 reports every IIV as CV%; the variances below use
    # omega^2 = log(1 + CV^2) for all of them, which is the only reading
    # that reproduces the spread of the simulated percentile bands at
    # Day 0 in Figure 4B (see the vignette).
    etae0_pc1      ~ 0.73314   # Table S5 'Baseline PCA1' IIV 104 CV% (19% RSE): log(1 + 1.04^2); additive, SD 0.856 PC1 units
    etalslope2_pc1 ~ 0.36803   # Table S5 'Slope 2 PC1' IIV 66.7 CV% (15% RSE): log(1 + 0.667^2)

    addSd_pc1 <- 0.437 ; label("Additive residual error on PC1 (unitless)") # Table S5 'Additive error PC1 0.437 (18%)'
  })

  model({
    # 1. Baseline, additive (normal-scale) between-subject variability.
    base_pc1 <- e0_pc1 + etae0_pc1

    # 2. First-phase slope: Emax function of the individual BTZ-043total
    #    AUC(0-24) (Table 2 'BTZ-043total AUC0-24 Emax', dOFV -5.535).
    #    No IIV on the first slope (Table S5).
    emax_pc1 <- exp(lemax_pc1)
    ec50 <- exp(lec50)
    slope1_pc1 <- emax_pc1 * AUC_BTZ043TOT / (ec50 + AUC_BTZ043TOT)

    # 3. Second-phase slope: exposure-independent, log-normal IIV.
    slope2_pc1 <- exp(lslope2_pc1 + etalslope2_pc1)

    # 4. Bilinear time split about the node, branch-free and continuous at
    #    the node. time is days since the start of treatment.
    nodetime <- exp(lnode_time)
    tafter <- (time > nodetime) * (time - nodetime)
    tbefore <- time - tafter

    pc1 <- base_pc1 + slope1_pc1 * tbefore + slope2_pc1 * tafter
    pc1 ~ add(addSd_pc1)
  })
}
