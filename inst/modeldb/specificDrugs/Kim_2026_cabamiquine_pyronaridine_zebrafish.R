Kim_2026_cabamiquine_pyronaridine_zebrafish <- function() {
  description <- paste0(
    "Preclinical (zebrafish, Danio rerio embryo/larvae). Static landmark ",
    "exposure-toxicity model for developmental abnormalities in the ",
    "Zebrafish Embryo Developmental Toxicity Assay (ZEDTA) of the ",
    "cabamiquine-pyronaridine antimalarial combination (Kim 2026). The ",
    "driver of toxicity is the internal embryo/larvae exposure over ",
    "0-120 h post-fertilisation, expressed as AUC0-120h (uM*h). ",
    "Pyronaridine toxicity follows a sigmoidal Imax model, ",
    "prob_no_abnormality = 1 - Imax * AUC_pyro^Hill / (IC50_eff^Hill + ",
    "AUC_pyro^Hill), with Imax fixed at 100 %, IC50 5396 uM*h and ",
    "Hill 3.4. Cabamiquine was inactive on its own but potentiated ",
    "pyronaridine: a general pharmacodynamic interaction (GPDI) term ",
    "shifts pyronaridine's IC50 from 5396 toward 1565 uM*h as cabamiquine ",
    "AUC0-120h rises, with half-maximal shift at 61100 uM*h and an ",
    "interaction Hill of 20. There is no PK layer and no ODE: the two ",
    "exposures enter as the covariates AUC_PYRONARIDINE and ",
    "AUC_CABAMIQUINE, which a user can generate from the companion rat ",
    "models (Kim_2026_pyronaridine_rat, Kim_2026_cabamiquine_rat) or, for ",
    "the paper's clinical translation, from the published human PK models ",
    "of Barber 2024 and Courlet 2023 (not packaged here). The output is ",
    "the fraction of embryos/larvae with no developmental abnormality. ",
    "Fitted by nonlinear least squares (R package gslnls)."
  )
  reference <- paste(
    "Kim W, Cho GS, Gado A, Baeurle THH, Karimi H, Venezia F, Oeuvray C,",
    "Spangenberg T, Wicha SG, Demarta-Gatsi C. Developmental Toxicity Study",
    "for the Antimalarial Drug Combination Cabamiquine-Pyronaridine Using a",
    "Translational Approach. Birth Defects Res. 2026;118(1):e70105.",
    "doi:10.1002/bdr2.70105. PMCID PMC13624371.",
    "Exposure-toxicity and GPDI estimates from Results section 3.2;",
    "GPDI framework from Wicha et al. 2017 (doi:10.1002/psp4.12182).",
    sep = " "
  )
  vignette <- "Kim_2026_cabamiquine_pyronaridine"

  units <- list(
    time = "n/a (static landmark exposure-toxicity model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_PYRONARIDINE and AUC_CABAMIQUINE covariate columns)",
    concentration = "AUC covariates in uM*h; prob_no_abnormality is a fraction (0-1)"
  )

  depends <- c("AUC_PYRONARIDINE", "AUC_CABAMIQUINE")

  paper_specific_parameters <- c(
    "ic50_potentiated",
    "ec50_interaction",
    "hill_interaction"
  )

  covariateData <- list(
    AUC_PYRONARIDINE = list(
      description = "Pyronaridine internal exposure in the zebrafish embryo/larvae over 0-120 h post-fertilisation, the primary driver of developmental toxicity",
      units = "uM*h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Kim 2026 Modeling of Exposure-Toxicity: nominal water ",
        "concentrations were multiplied by an uptake factor (mean ratio of ",
        "embryo/larvae concentration to water concentration) and the ",
        "resulting internal concentration-time profile integrated 0-120 h, ",
        "assuming the final measured concentration held for the remainder ",
        "of the interval. The IC50 of 5396 uM*h sets the scale; the ZEDTA ",
        "pyronaridine NOAEL was AUC0-120h 1528 uM*h (Results 3.2). Set to 0 ",
        "for a pyronaridine-free control so the sigmoid term vanishes and ",
        "prob_no_abnormality = 1. Must be non-negative."
      ),
      source_name = "AUC0-120h (pyronaridine)"
    ),
    AUC_CABAMIQUINE = list(
      description = "Cabamiquine internal exposure in the zebrafish embryo/larvae over 0-120 h post-fertilisation, the perpetrator exposure in the GPDI interaction that shifts pyronaridine's IC50",
      units = "uM*h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Kim 2026 Modeling of Exposure-Toxicity. Cabamiquine was not toxic ",
        "on its own (no significant exposure-toxicity relationship up to ",
        "AUC0-120h ~72332 uM*h, the highest tested row of the Figure 2 ",
        "heatmap) but potentiated pyronaridine toxicity. The interaction is ",
        "half-maximal at AUC0-120h 61100 uM*h; the ZEDTA cabamiquine NOAEL ",
        "was AUC0-120h 35121 uM*h (Results 3.2). Set to 0 for a ",
        "cabamiquine-free arm so the GPDI term vanishes and pyronaridine's ",
        "IC50 stays at its monotherapy value. Must be non-negative."
      ),
      source_name = "AUC0-120h (cabamiquine)"
    )
  )

  population <- list(
    species = "zebrafish (Danio rerio) embryo/larvae",
    n_subjects = NA_integer_,
    n_studies = 1L,
    n_observations = "10 embryos per condition scored for lethality and morphological abnormality at 120 h post-fertilisation (Kim 2026 ZEDTA; Supplementary Tables S5, S6)",
    organism = "Wild-type zebrafish (Danio rerio); fertilised embryos exposed from 2 h post-fertilisation in E3 medium with the test compound(s), scored at 120 hpf against the teratogenic endpoints of Supplementary Table S1",
    experimental_arms = "pyronaridine monotherapy (Table S6), cabamiquine-pyronaridine combination across a 3x6 exposure grid (Table S5), saccharin 300 uM negative control and warfarin 300 uM positive control",
    disease_state = "in vitro / in vivo alternative developmental toxicity assay (new approach methodology)",
    dose_range = "nominal water concentrations 1-100 uM cabamiquine and 0.1-34 uM pyronaridine; internal AUC0-120h spanning roughly 0-72000 uM*h cabamiquine and 0-3000 uM*h pyronaridine",
    regions = "Not applicable (in vitro assay)",
    notes = paste0(
      "Compound effects were analysed on AUC0-120h to give a cross-species ",
      "exposure metric. Cabamiquine monotherapy showed no significant ",
      "exposure-toxicity relationship (consistent with Gado 2024, which ",
      "found no malformations up to 100 uM). Pyronaridine produced ",
      "concentration-dependent toxicity (IC50 5396 uM*h [4408-6385], Hill ",
      "3.4 [1.6-5.3]); the inhibitory maximum Imax was fixed at 100 % as ",
      "no-toxicity never reached 0 % at the highest pyronaridine exposure. ",
      "In combination, cabamiquine lowered pyronaridine's IC50 to 1565 ",
      "uM*h above a cabamiquine AUC0-120h of 61100 uM*h [54760-67442] with ",
      "an interaction Hill of 20 (GPDI model; Wicha 2017)."
    )
  )

  ini({
    # ==================================================================
    # Kim 2026 Results 3.2, sigmoidal Imax (inhibitory) model for the
    # fraction of embryos/larvae with NO developmental abnormality as a
    # function of internal AUC0-120h. Estimated by nonlinear least
    # squares (gslnls). Pyronaridine is the active agent; the two
    # parameters below carry the published 95 % CIs, so neither is
    # wrapped in fixed().
    # ==================================================================
    ic50 <- 5396
    label("Pyronaridine AUC0-120h producing half-maximal toxicity, monotherapy (uM*h)") # Kim 2026 Results 3.2, IC50 = 5396 [4408 - 6385]

    hill <- 3.4
    label("Hill coefficient of the pyronaridine exposure-toxicity curve (unitless)") # Kim 2026 Results 3.2, Hill = 3.4 [1.6 - 5.3]

    # Imax fixed at 100 % (toxicity can reach a complete loss of the
    # no-abnormality fraction), as stated in Results 3.2: 'The inhibitory
    # effect model (Imax) was fixed at 100%'. Expressed as a fraction.
    imax <- fixed(1)
    label("Maximum toxic effect Imax, fraction of the no-abnormality fraction lost at saturating exposure (fraction)") # Kim 2026 Results 3.2, Imax fixed at 100%

    # ==================================================================
    # GPDI (general pharmacodynamic interaction; Wicha 2017) potency
    # shift. Cabamiquine is inactive alone but reduces pyronaridine's
    # IC50 from `ic50` toward `ic50_potentiated` as cabamiquine AUC0-120h
    # rises, with half-maximal shift at `ec50_interaction` and steepness
    # `hill_interaction`. These are this combination's own interaction
    # estimates (paper_specific_parameters).
    # ==================================================================
    ic50_potentiated <- 1565
    label("Pyronaridine IC50 at saturating cabamiquine exposure (uM*h)") # Kim 2026 Results 3.2, IC50 reduced from 5396 to 1565

    ec50_interaction <- 61100
    label("Cabamiquine AUC0-120h producing half-maximal potentiation of pyronaridine toxicity (uM*h)") # Kim 2026 Results 3.2, interaction potency 61100 [54760 - 67442]

    # No confidence interval was reported for the interaction Hill; the
    # large round value makes the IC50 shift a near-step at
    # ec50_interaction, so it is held fixed.
    hill_interaction <- fixed(20)
    label("Hill coefficient of the cabamiquine-pyronaridine potency interaction (unitless)") # Kim 2026 Results 3.2, 'Hill factor of 20'

    # The source fit (gslnls) reports point estimates and CIs for the
    # structural parameters but no residual-error magnitude for the
    # fraction. rxode2 requires an observation declaration, so the
    # deterministic fraction is emitted with a tiny placeholder additive
    # residual, mirroring Babel_2026_telisotuzumab_orr and
    # Komatsu_2016_penicillinG_clinical_success.
    addSd_prob_no_abnormality <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value no-abnormality fraction; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # GPDI potency shift on pyronaridine's IC50. Written in ratio form so
    # the high interaction Hill does not overflow for large cabamiquine
    # exposures: at AUC_CABAMIQUINE = 0 the shift vanishes and
    # ic50_eff = ic50; as cabamiquine rises it moves toward
    # ic50_potentiated, half-way at AUC_CABAMIQUINE = ec50_interaction.
    caba_ratio <- (AUC_CABAMIQUINE / ec50_interaction)^hill_interaction
    caba_frac <- caba_ratio / (1 + caba_ratio)
    ic50_eff <- ic50 + (ic50_potentiated - ic50) * caba_frac

    # Sigmoidal Imax toxicity driven by pyronaridine exposure.
    # prob_no_abnormality is the fraction of embryos/larvae with no
    # developmental abnormality; it equals 1 at zero pyronaridine exposure
    # and falls toward 1 - imax at saturating exposure.
    pyro_ratio <- (AUC_PYRONARIDINE / ic50_eff)^hill
    tox <- imax * pyro_ratio / (1 + pyro_ratio)
    prob_no_abnormality <- 1 - tox

    # Deterministic fraction. Downstream callers can sample binary
    # outcomes with rbinom(n, 1, prob_no_abnormality) on the rxSolve
    # output.
    prob_no_abnormality ~ add(addSd_prob_no_abnormality)
  })
}
