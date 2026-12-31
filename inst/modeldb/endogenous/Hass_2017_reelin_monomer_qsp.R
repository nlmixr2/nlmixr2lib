Hass_2017_reelin_monomer_qsp <- function() {
  description <- paste(
    "In vitro (mouse primary cortical neurons). QSP.",
    "Early Reelin-induced Src family kinase (SFK)-mediated Dab1 signaling,",
    "'monomer' model of Hass 2017 (the alternative hypothesis rejected by",
    "BIC in favour of Hass_2017_reelin_complex_qsp): Reelin binding to",
    "receptor monomers (ApoER2) recruits cytoplasmic Dab1, which is",
    "phosphorylated basally and by activated SFK; phosphorylated Dab1",
    "activates SFK (positive feedback) and is degraded in an SFK-dependent",
    "step. A pan-SFK inhibitor (PP2) sequesters SFK. Eight mass-action ODEs",
    "in arbitrary units, pre-stimulus steady state solved analytically.",
    "Reelin and the inhibitor are inputs: a bolus into `reelin` sets the",
    "relative Reelin concentration (1 = saturating) and starts its decay; a",
    "bolus of 1 into `inhibitor` switches the inhibitor on. Outputs are the",
    "unscaled model signals behind the western-blot readouts; the",
    "experiment-specific blot scale and offset parameters are not part of the",
    "model. Deterministic, no IIV or residual error. Parameters are the",
    "authors' best fit to all five experiments (Data2Dynamics deposit).",
    sep = " "
  )
  reference <- paste(
    "Hass H, Kipkeew F, Gauhar A, Bouche E, May P, Timmer J, Bock HH.",
    "Mathematical model of early Reelin-induced Src family kinase-mediated",
    "signaling. PLoS One. 2017;12(10):e0186927.",
    "doi:10.1371/journal.pone.0186927.",
    "Model code, best-fit parameters and averaged data: Data2Dynamics",
    "repository, arFramework3/Examples/Reelin_PONE2017",
    "(model_initial_Reelin.def, Results/Initial_BestFit;",
    "https://github.com/Data2Dynamics/d2d).",
    sep = " "
  )
  vignette <- "Hass_2017_reelin_signaling_qsp"
  units <- list(
    time = "min",
    dosing = "relative concentration (Reelin: fraction of the saturating stimulus; inhibitor: 1 = 10 uM PP2)",
    concentration = "au"
  )

  # State names follow the authors' Data2Dynamics file
  # model_initial_Reelin.def (code name in parentheses); the paper shows this
  # model only as the scheme of Fig 3A.
  compartmentData <- list(
    apoer2 = list(
      analyte = "free inactive ApoER2 receptor (ApoER2)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    pbapoer2 = list(
      analyte = "basally activated ApoER2 receptor (pbApoER2)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdab1 = list(analyte = "cytoplasmic Dab1 (cDab1)", units = "au", specimen = "not applicable", verified = TRUE),
    dab1_reelin = list(
      analyte = "unphosphorylated Dab1 bound to an activated receptor (ApoER2_re_Dab1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    pdab1_reelin = list(
      analyte = "phosphorylated Dab1 bound to an activated receptor (pApoER2_re_Dab1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    sfk = list(
      analyte = "inactive Src family kinases (SFK_Int)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    psfk = list(
      analyte = "activated (Y418-phosphorylated) Src family kinases (pSFK_Int)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    sfk_inh = list(
      analyte = "inhibitor-bound Src family kinases (SFK_Inh)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    reelin = list(
      analyte = "Reelin stimulus in the culture medium, relative to the saturating concentration (input Reelin_step)",
      units = "relative concentration",
      specimen = "not applicable",
      verified = TRUE
    ),
    inhibitor = list(
      analyte = "pan-SFK inhibitor PP2 in the culture medium (input Inh; 1 = 10 uM)",
      units = "relative concentration",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "k_apoer2_reelin_act",
    "k_pdab1_sfk_degrad",
    "k_dab1_sfk_phos",
    "k_pdab1_dephos",
    "k_dab1_phos",
    "k_sfk_act",
    "sfk_inhibition_ratio",
    "sfk_ratio",
    "cdab1_0",
    "psfk_0",
    "pbapoer2_0",
    "perc_mes",
    "k_reelin_decay"
  )

  # Reelin and the SFK inhibitor enter as boluses into input states.
  dosing <- c("reelin", "inhibitor")

  covariateData <- list()

  population <- list(
    species = "in vitro (mouse primary cortical neurons, E15.5 NMRI)",
    n_subjects = NA_integer_,
    n_studies = 5,
    disease_state = paste(
      "Primary cortical neurons from E15.5 NMRI wild-type mouse embryos,",
      "cultured 5 days and stimulated with Reelin-conditioned HEK-293",
      "supernatant (330 ng/uL Reelin = saturating stimulus), with or without",
      "the pan-SFK inhibitor PP2 (10 uM, added 30 min before Reelin).",
      "No subjects."
    ),
    dose_range = paste(
      "Reelin 0.01-100% of the saturating concentration (14-step dose",
      "response at one time point); saturating Reelin time courses to",
      "240 min; 1% of saturating (EC50) time course; PP2 alone and PP2 +",
      "saturating Reelin."
    ),
    notes = paste(
      "Fitted to the same 221 averaged, log10-transformed western-blot data",
      "points as the complex model (S1 Appendix Table 4). BIC 572.05 against",
      "557.61 for the complex model (S1 Appendix); the monomer model misses",
      "the p-Dab1 / p-SFK time courses with SFK inhibition and overestimates",
      "p-Dab1 and p-Akt at high Reelin (Fig 4).",
      sep = " "
    )
  )

  ini({
    # All values: Data2Dynamics deposit Reelin_PONE2017,
    # Results/Initial_BestFit (workspace_pars_only.mat, chi2 = 258.08 on 221
    # points). The deposit stores log10 values; the linear value 10^p is
    # entered here.
    k_apoer2_reelin_act <- 0.000170541816231684; label("Reelin-induced binding of cytoplasmic Dab1 to ApoER2, per au of each partner and per unit relative Reelin (1/min)") # Initial_BestFit 'ApoER2_activation' log10 = -3.7681691161903
    k_pdab1_sfk_degrad <- 0.00413424618223994; label("SFK-dependent degradation of phosphorylated Dab1, per au of pSFK (1/min)") # Initial_BestFit 'Dab1_SFK_degrad' log10 = -2.38360366597554
    k_dab1_sfk_phos <- 157.755955303938; label("SFK-mediated Dab1 phosphorylation, per au of pSFK (1/min)") # Initial_BestFit 'Dab1_SFK_phosph' log10 = 2.19798576288809
    k_pdab1_dephos <- 0.344111163771794; label("Dab1 dephosphorylation (1/min)") # Initial_BestFit 'Dab1_dephosph' log10 = -0.463301237620743
    k_dab1_phos <- 8.81100000896494e-05; label("Basal (SFK-independent) Dab1 phosphorylation (1/min)") # Initial_BestFit 'Dab1_phosph' log10 = -4.05497479831565
    k_sfk_act <- fixed(1000); label("SFK activation / deactivation time scale (1/min)") # Initial_BestFit 'SFK_activation' log10 = 3, fixed (Setup_final.m)
    sfk_inhibition_ratio <- 0.999907194481581; label("Fraction of SFK activation blocked by PP2 (fraction)") # Initial_BestFit 'SFK_inhibition_ratio' log10 = -4.03067949147436e-05
    sfk_ratio <- 0.000657687121216595; label("SFK activation by phosphorylated Dab1 relative to deactivation, per au of pDab1 (unitless)") # Initial_BestFit 'SFK_ratio' log10 = -3.18198066238178
    cdab1_0 <- 7400.86352073757; label("Initial cytoplasmic Dab1 (and initial free ApoER2), arbitrary units (unitless)") # Initial_BestFit 'init_cDab1' log10 = 3.86928239546233
    psfk_0 <- fixed(1); label("Initial activated SFK, arbitrary units (unitless)") # Initial_BestFit 'init_pSFK_Int' log10 = 0, fixed (Setup_final.m)
    pbapoer2_0 <- fixed(1); label("Initial basally activated ApoER2, arbitrary units (unitless)") # Initial_BestFit 'init_pbApoER2' log10 = 0, fixed (Setup_final.m)
    perc_mes <- 0.100004492052524; label("Fraction of inhibitor-bound SFK still detected as pSFK Y418 (fraction)") # Initial_BestFit 'perc_mes' log10 = -0.999980491701921
    k_reelin_decay <- fixed(1e-04); label("Reelin stimulus decay constant; decay rate is k_reelin_decay / initial relative Reelin (1/min)") # model_initial_Reelin.def INPUTS: exp(-0.1*t/(Reelin_input*1e3 + 1e-8)), 0.1/1e3 = 1e-4
  })
  model({
    # Pre-stimulus steady state: CONDITIONS block of model_initial_Reelin.def,
    # with ApoER2_re_Dab1(0) = 1 and ApoER2(0) = init_cDab1. The deposit's
    # pApoER2_re_Dab1(0) expression multiplies the basal phosphorylation rate
    # by k_dab1_sfk_phos, which the reaction list does not; it is kept as
    # written (relative effect on the steady state < 1e-4).
    pdab1_reelin_0 <- k_dab1_sfk_phos * (k_dab1_phos + psfk_0) / (k_pdab1_sfk_degrad * psfk_0 + k_pdab1_dephos)
    dab1_prod <- k_pdab1_sfk_degrad * psfk_0 * pdab1_reelin_0
    k_apoer2_basal_act <- dab1_prod / cdab1_0
    k_dab1_apoer2_basal_bind <- dab1_prod / (cdab1_0 * pbapoer2_0)
    apoer2(0) <- cdab1_0
    pbapoer2(0) <- pbapoer2_0
    cdab1(0) <- cdab1_0
    dab1_reelin(0) <- 1
    pdab1_reelin(0) <- pdab1_reelin_0
    sfk(0) <- psfk_0 / (sfk_ratio * pdab1_reelin_0)
    psfk(0) <- psfk_0

    # Reelin input (Reelin_step in the deposit): a step at the dose time that
    # decays as exp(-0.1 * tad / (1000 * R0)). Before any Reelin dose tad()
    # is NA, the comparison is false and the decay rate is 0 on an empty
    # state.
    if (tad(reelin) >= 0) {
      kdec_reelin <- k_reelin_decay / podo(reelin)
    } else {
      kdec_reelin <- 0
    }
    inh <- inhibitor

    # Fluxes (REACTIONS block of model_initial_Reelin.def)
    v_reelin_bind <- k_apoer2_reelin_act * cdab1 * apoer2 * reelin
    v_basal_act <- k_apoer2_basal_act * apoer2
    v_basal_bind <- k_dab1_apoer2_basal_bind * cdab1 * pbapoer2
    v_phos <- k_dab1_phos * dab1_reelin
    v_sfk_phos <- k_dab1_sfk_phos * dab1_reelin * psfk
    v_degrad <- k_pdab1_sfk_degrad * pdab1_reelin * psfk
    v_dephos <- k_pdab1_dephos * pdab1_reelin
    v_sfk_act <- k_sfk_act * sfk_ratio * sfk * pdab1_reelin * (1 - inh * sfk_inhibition_ratio)
    v_sfk_deact <- k_sfk_act * psfk
    v_sfk_inhib <- k_sfk_act * sfk_ratio * inh * sfk * sfk_inhibition_ratio
    v_sfk_deinhib <- k_sfk_act * sfk_inh

    d/dt(apoer2) <- dab1_prod - v_reelin_bind - v_basal_act
    d/dt(pbapoer2) <- v_basal_act - v_basal_bind
    d/dt(cdab1) <- dab1_prod - v_reelin_bind - v_basal_bind
    d/dt(dab1_reelin) <- v_reelin_bind + v_basal_bind - v_phos - v_sfk_phos + v_dephos
    d/dt(pdab1_reelin) <- v_phos + v_sfk_phos - v_degrad - v_dephos
    d/dt(sfk) <- -v_sfk_act + v_sfk_deact - v_sfk_inhib + v_sfk_deinhib
    d/dt(psfk) <- v_sfk_act - v_sfk_deact
    d/dt(sfk_inh) <- v_sfk_inhib - v_sfk_deinhib
    d/dt(reelin) <- -kdec_reelin * reelin
    d/dt(inhibitor) <- 0

    # Unscaled readouts (OBSERVABLES block of model_initial_Reelin.def
    # without the per-experiment scale_* and offset_* blot parameters).
    tDab1 <- cdab1 + dab1_reelin + pdab1_reelin
    pDab1 <- pdab1_reelin
    pAkt <- pDab1
    pSFK <- psfk + perc_mes * sfk_inh
    tSFK <- psfk + sfk + sfk_inh
    tApoER2 <- apoer2 + pbapoer2 + dab1_reelin + pdab1_reelin
  })
}
