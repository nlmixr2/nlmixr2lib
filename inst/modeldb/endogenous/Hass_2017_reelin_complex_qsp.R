Hass_2017_reelin_complex_qsp <- function() {
  description <- paste(
    "In vitro (mouse primary cortical neurons). QSP.",
    "Early Reelin-induced Src family kinase (SFK)-mediated Dab1 signaling,",
    "selected 'complex' model of Hass 2017: Reelin clusters lipoprotein",
    "receptors (one high-affinity receptor, ApoER2) carrying Dab1 or Dab1/SFK",
    "complexes; SFK bound in a Reelin cluster trans-phosphorylates the other",
    "receptor-bound Dab1, and phosphorylated Dab1 is released from the",
    "receptor and then recycled or degraded. A pan-SFK inhibitor (PP2) diverts",
    "SFK binding into inactive inhibitor-bound complexes. Nine mass-action ODEs",
    "in arbitrary units, pre-stimulus steady state solved analytically.",
    "Reelin and the inhibitor are inputs: a bolus into `reelin` sets the",
    "relative Reelin concentration (1 = saturating) and starts its decay; a",
    "bolus of 1 into `inhibitor` switches the inhibitor on. Outputs are the",
    "unscaled model signals behind the western-blot readouts (total and",
    "phosphorylated Dab1, pAkt, pSFK, total SFK, total ApoER2); the",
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
    "(model_Reelin_FINAL.def, Results/BestFit;",
    "https://github.com/Data2Dynamics/d2d).",
    sep = " "
  )
  vignette <- "Hass_2017_reelin_signaling_qsp"
  units <- list(
    time = "min",
    dosing = "relative concentration (Reelin: fraction of the saturating stimulus; inhibitor: 1 = 10 uM PP2)",
    concentration = "au"
  )

  # State names follow the species of S1 Appendix Table 1 and the authors'
  # Data2Dynamics file model_Reelin_FINAL.def (code name in parentheses).
  compartmentData <- list(
    dab1 = list(
      analyte = "receptor-bound unphosphorylated Dab1 without Reelin (ApoER2_Dab1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_sfk = list(
      analyte = "receptor-bound pDab1/SFK complex without Reelin (ApoER2_Dab1SFK)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_sfk_inh = list(
      analyte = "receptor-bound Dab1/SFK complex with bound SFK inhibitor (ApoER2_Dab1SFKInh)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    pdab1_reelin = list(
      analyte = "trans-phosphorylated Dab1 in the Reelin receptor cluster (pApoER2_re_Dab1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_reelin = list(
      analyte = "unphosphorylated Dab1 in the Reelin receptor cluster (ApoER2_re_Dab1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_sfk_reelin = list(
      analyte = "pDab1/SFK complex in the Reelin receptor cluster (ApoER2_re_Dab1SFK)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_sfk_inh_reelin = list(
      analyte = "inhibitor-bound Dab1/SFK complex in the Reelin receptor cluster (ApoER2_re_Dab1SFKInh)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    dab1_released = list(
      analyte = "Dab1 released from the receptor complex (ApoER2_Dab1_released)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    sfk = list(analyte = "free Src family kinases (SFK)", units = "au", specimen = "not applicable", verified = TRUE),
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
    "k_dab1_sfk_bind",
    "k_dab1_sfk_bind_reelin",
    "k_dab1_reelin_bind",
    "k_dab1_sfk_release",
    "k_pdab1_release",
    "k_dab1_degrad",
    "k_dab1_recycle",
    "k_dab1_transphos",
    "sfk_inhibition_ratio",
    "dab1_0",
    "dab1_sfk_0",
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
      "Calibrated by maximum likelihood (Data2Dynamics, CVODES + LSQNONLIN)",
      "to 221 averaged, log10-transformed quantitative western-blot data",
      "points (blotIt replicate averaging) from five experiments: saturating",
      "Reelin (28 independent experiments), Reelin dose response (6), EC50",
      "Reelin (4), PP2 alone (6), PP2 + Reelin (6) (S1 Appendix Table 4).",
      "Measurement SDs are taken from the averaged data, so no residual-error",
      "parameter was estimated. Nine dynamic parameters were estimated; the",
      "trans-phosphorylation rate and initial receptor-bound Dab1 were fixed",
      "after profile-likelihood model reduction. A single high-affinity",
      "receptor is assumed (Vldlr / ApoER2 knockout data, Fig 6).",
      sep = " "
    )
  )

  ini({
    # All values: Data2Dynamics deposit Reelin_PONE2017, Results/BestFit
    # (workspace_pars_only.mat, chi2 = 229.66 on 221 points). The deposit
    # stores log10 values; the linear value 10^p is entered here.
    k_dab1_sfk_bind <- 115.318152397217; label("Dab1-SFK binding without Reelin, per au of each partner (1/min)") # BestFit 'ApoER2_Dab1_bind_SFK' log10 = 2.06189767559857
    k_dab1_sfk_bind_reelin <- 164160.371803629; label("Dab1-SFK binding into the Reelin cluster, per au of each partner and per unit relative Reelin (1/min)") # BestFit 'ApoER2_Dab1_bind_SFK_Reelin' log10 = 5.21526832705795
    k_dab1_reelin_bind <- 0.0135476893504377; label("Receptor clustering of Dab1 or Dab1/SFK by Reelin per unit relative Reelin (1/min)") # BestFit 'Dab1_bind_Reelin' log10 = -1.86813477031922
    k_dab1_sfk_release <- 2039.91931872173; label("Release of Dab1/SFK complexes from the receptor (1/min)") # BestFit 'ApoER2_Dab1_SFK_release' log10 = 3.30961299089312
    k_pdab1_release <- 0.0600293938464783; label("Release of trans-phosphorylated Dab1 from the receptor cluster (1/min)") # BestFit 'Dab1_release' log10 = -1.22163604195911
    k_dab1_degrad <- 0.0123257925992576; label("Proteasomal degradation of released Dab1 (1/min)") # BestFit 'ApoER2_Dab1_SFK_degrad' log10 = -1.90918514422791
    k_dab1_recycle <- 2.50415800173279; label("Recycling of released Dab1 to the receptor (1/min)") # BestFit 'ApoER2_Dab1_SFK_recycle' log10 = 0.398661727539927
    k_dab1_transphos <- fixed(10000); label("Dab1 trans-phosphorylation scale, per au of clustered Dab1/SFK; rate is k_dab1_transphos / sfk_inhibition_ratio (1/min)") # BestFit 'ApoER2_Dab1_act' log10 = 4, fixed (profile open to infinity; Analysis_reductions.m)
    sfk_inhibition_ratio <- 0.485415183626558; label("Fraction of SFK binding left uninhibited by PP2 (fraction)") # BestFit 'SFK_inhibition_ratio' log10 = -0.31388664320372
    dab1_0 <- fixed(1); label("Initial receptor-bound unphosphorylated Dab1, arbitrary units (unitless)") # BestFit 'init_ApoER2_Dab1' log10 = 0, fixed (scaling non-identifiability; Setup_final.m)
    dab1_sfk_0 <- 8.42137465795787e-05; label("Initial receptor-bound pDab1/SFK complex, arbitrary units (unitless)") # BestFit 'init_ApoER2_Dab1SFK' log10 = -4.07461701091876
    perc_mes <- 0.0525185136957311; label("Fraction of inhibitor-bound clustered SFK still detected as pSFK Y418 (fraction)") # BestFit 'perc_mes' log10 = -1.2796875731933; S1 Appendix Table 3
    k_reelin_decay <- fixed(1e-04); label("Reelin stimulus decay constant; decay rate is k_reelin_decay / initial relative Reelin (1/min)") # model_Reelin_FINAL.def INPUTS: exp(-0.1*t/(Reelin_input*1e3 + 1e-8)), 0.1/1e3 = 1e-4
  })
  model({
    # Pre-stimulus steady state (S1 Appendix Table 1; CONDITIONS block of
    # model_Reelin_FINAL.def), with no Reelin and no inhibitor.
    dab1(0) <- dab1_0
    dab1_sfk(0) <- dab1_sfk_0
    sfk(0) <- k_dab1_sfk_release * dab1_sfk_0 / (k_dab1_sfk_bind * dab1_0)
    dab1_released(0) <- k_dab1_sfk_release * dab1_sfk_0 / (k_dab1_degrad + k_dab1_recycle)
    dab1_prod <- k_dab1_sfk_release * dab1_sfk_0 * k_dab1_degrad / (k_dab1_degrad + k_dab1_recycle)

    # Reelin input (Reelin_step in the deposit): a step at the dose time that
    # decays as exp(-0.1 * tad / (1000 * R0)), faster at low Reelin. The
    # deposit's 1e-8 guard in the denominator only matters at R0 = 0, which
    # here means no dose. Before any Reelin dose tad() is NA, the comparison
    # is false and the decay rate is 0 on an empty state.
    if (tad(reelin) >= 0) {
      kdec_reelin <- k_reelin_decay / podo(reelin)
    } else {
      kdec_reelin <- 0
    }
    inh <- inhibitor

    # Fluxes (S1 Appendix Table 2, as implemented in model_Reelin_FINAL.def)
    v_bind_sfk <- k_dab1_sfk_bind * dab1 * sfk * (1 + inh * sfk_inhibition_ratio - inh)
    v_bind_sfk_inh <- k_dab1_sfk_bind * dab1 * sfk * inh * (1 - sfk_inhibition_ratio)
    v_release_sfk <- k_dab1_sfk_release * dab1_sfk
    v_unbind_inh <- sfk_inhibition_ratio / k_dab1_transphos * dab1_sfk_inh
    v_cluster_sfk <- k_dab1_reelin_bind * dab1_sfk * reelin
    v_cluster_sfk_inh <- k_dab1_reelin_bind * dab1_sfk_inh * reelin
    v_transphos <- k_dab1_transphos / sfk_inhibition_ratio * dab1_sfk_reelin * dab1_reelin
    v_cluster_dab1 <- k_dab1_reelin_bind * dab1 * reelin
    v_bind_sfk_reelin <- k_dab1_sfk_bind_reelin * dab1 * (1 + inh * sfk_inhibition_ratio - inh) * sfk * reelin
    v_bind_sfk_inh_reelin <- k_dab1_sfk_bind_reelin * dab1 * inh * (1 - sfk_inhibition_ratio) * sfk * reelin
    v_unbind_inh_reelin <- sfk_inhibition_ratio / k_dab1_transphos * dab1_sfk_inh_reelin
    v_release_pdab1 <- k_pdab1_release * pdab1_reelin
    v_release_sfk_reelin <- k_dab1_sfk_release * dab1_sfk_reelin
    v_degrad <- k_dab1_degrad * dab1_released
    v_recycle <- k_dab1_recycle * dab1_released

    d/dt(dab1) <- dab1_prod - v_bind_sfk - v_bind_sfk_inh + v_unbind_inh - v_cluster_dab1 -
      v_bind_sfk_reelin - v_bind_sfk_inh_reelin + v_unbind_inh_reelin + v_recycle
    d/dt(dab1_sfk) <- v_bind_sfk - v_release_sfk - v_cluster_sfk
    d/dt(dab1_sfk_inh) <- v_bind_sfk_inh - v_unbind_inh - v_cluster_sfk_inh
    d/dt(pdab1_reelin) <- v_transphos - v_release_pdab1
    d/dt(dab1_reelin) <- v_cluster_dab1 - v_transphos
    d/dt(dab1_sfk_reelin) <- v_cluster_sfk + v_bind_sfk_reelin - v_release_sfk_reelin
    d/dt(dab1_sfk_inh_reelin) <- v_cluster_sfk_inh + v_bind_sfk_inh_reelin - v_unbind_inh_reelin
    d/dt(dab1_released) <- v_release_sfk + v_release_pdab1 + v_release_sfk_reelin - v_degrad - v_recycle
    d/dt(sfk) <- -v_bind_sfk - v_bind_sfk_inh + v_release_sfk + v_unbind_inh - v_bind_sfk_reelin -
      v_bind_sfk_inh_reelin + v_unbind_inh_reelin + v_release_sfk_reelin
    d/dt(reelin) <- -kdec_reelin * reelin
    d/dt(inhibitor) <- 0

    # Unscaled readouts (S1 Appendix Table 3 without the per-experiment
    # scale_* and offset_* blot parameters). pAkt follows pDab1 directly
    # after model reduction (pAkt = scale_pAkt * pDab1).
    tDab1 <- dab1 + dab1_sfk + pdab1_reelin + dab1_reelin + dab1_sfk_reelin +
      dab1_sfk_inh + dab1_sfk_inh_reelin + dab1_released
    pDab1 <- pdab1_reelin + dab1_sfk_reelin + dab1_sfk
    pAkt <- pDab1
    pSFK <- dab1_sfk + dab1_sfk_reelin + perc_mes * dab1_sfk_inh_reelin
    tSFK <- dab1_sfk + dab1_sfk_reelin + sfk + dab1_sfk_inh + dab1_sfk_inh_reelin
    tApoER2 <- tDab1
  })
}
