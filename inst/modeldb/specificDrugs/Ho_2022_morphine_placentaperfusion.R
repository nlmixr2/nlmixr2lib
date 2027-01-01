Ho_2022_morphine_placentaperfusion <- function() {
  description <- "Ex vivo (human term placenta, dual-side recirculating closed single-cotyledon perfusion). Seven-compartment mechanistic in silico model of morphine transfer across an isolated perfused cotyledon: maternal reservoir, maternal artery, maternal placenta (intervillous perfusate), trophoblast, fetal capillary, fetal vein and fetal reservoir, all well stirred. Perfusate recirculates between each reservoir and its half of the cotyledon at the experimental flow. Morphine crosses the microvillus membrane (maternal side) by passive diffusion (PS_MVM_diff) plus P-glycoprotein active efflux trophoblast-to-maternal-placenta (PS_MVM_act_eff), and the basal membrane (fetal side) by passive diffusion only (PS_BM_diff). The system is closed (no metabolism or loss). Adapted from the Kurosawa 2020 metformin placental model, dropping the maternal-to-fetal active transport term because passive diffusion dominates. Implemented in MATLAB (ODE45) by the source authors and reproduces the ex vivo transplacental perfusion data of Kopecky 1999 (Ho 2022 Equations 1-7, Table 1 nominal values). The local and Latin-hypercube sensitivity analyses of Figures 3-4 are described in the vignette but not shipped (they vary the three transfer parameters rather than introducing new estimates)."
  reference <- paste(
    "Ho H, Zhang S, Kurosawa K, Chiba K. In Silico Modeling for Ex Vivo",
    "Placental Transfer of Morphine. J Clin Pharmacol. 2022;62(1):140-146.",
    "doi:10.1002/jcph.2105. PMID: 36106779. PMCID: PMC9543479.",
    "Structure: Figure 1 and Equations 1-7; parameter values: Table 1 ('Value'",
    "column, the nominal MATLAB model that reproduces Figure 2); physiological",
    "volumes from Kurosawa et al. (Drug Metab Dispos 2020;48:1293-1302); observed",
    "ex vivo data: Kopecky et al. (Life Sci 1999;65:2359-2371), as digitised in",
    "Figure 2.",
    sep = " "
  )
  vignette <- "Ho_2022_morphine_placentaperfusion"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")

  # Morphine is added to the maternal reservoir. The experiment loaded a 50 ng/mL
  # dose but the observed time-0 maternal concentration was 60 ng/mL; the authors
  # used 55 ng/mL as the initial condition to bridge the two (Results).
  dosing <- c("maternal_reservoir")

  # The seven states are the compartments of the ex vivo perfusion circuit and
  # the perfused cotyledon (Figure 1, Equations 1-7); none is a whole-body
  # compartment, so they are declared paper-specific rather than registered.
  # Names follow the sibling Ho 2024 nicotine / Mian 2021 / Bukkems 2022
  # placenta-perfusion models.
  paper_specific_compartments <- c(
    "maternal_reservoir",
    "maternal_artery",
    "maternal_placenta",
    "trophoblast",
    "fetal_capillary",
    "fetal_vein",
    "fetal_reservoir"
  )

  # The reservoirs and the perfusate compartments hold the protein-free
  # perfusate, which is not a biological matrix in the specimen vocabulary;
  # the trophoblast is placental tissue.
  compartmentData <- list(
    maternal_reservoir = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE),
    maternal_artery = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE),
    maternal_placenta = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE),
    trophoblast = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    fetal_capillary = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE),
    fetal_vein = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE),
    fetal_reservoir = list(analyte = "morphine", units = "ng", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "ex vivo (human term placenta, isolated single-cotyledon dual perfusion)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste(
      "Closed-circuit (both circulations recirculating) dual-side perfusion of one cotyledon,",
      "protein-free perfusate; maternal flow 13-15 mL/min, fetal flow 4-5 mL/min",
      "(nominal 13 and 4 mL/min); maternal reservoir 250 mL, fetal reservoir 150 mL;",
      "a 2-hour drug-free control period preceded a 4-hour perfusion with morphine.",
      "Data of Kopecky et al. (1999)."
    ),
    dose_range = paste(
      "morphine added to the maternal reservoir to a nominal 50 ng/mL; the model uses",
      "an initial maternal-reservoir concentration of 55 ng/mL (bridging the 50 ng/mL",
      "dose and the 60 ng/mL observed time-0 value), i.e. 55 ng/mL x 250 mL = 13750 ng"
    ),
    disease_state = "not applicable (ex vivo placental tissue from term deliveries)",
    notes = paste(
      "The paper performs local sensitivity analysis on the efflux parameter",
      "PS_MVM_act_eff (Figure 3) and a global Latin-hypercube sensitivity analysis",
      "varying the three transfer parameters PS_MVM_act_eff, PS_MVM_diff and PS_BM_diff",
      "simultaneously within [1/3, 3] of their nominal values (Figure 4). Both are",
      "sensitivity sweeps of the shipped parameters, not separate fitted models, so only",
      "the nominal deterministic model (Table 1 'Value' column) is packaged. The authors",
      "dropped the maternal-to-fetal active transport term of the original Kurosawa 2020",
      "metformin model because passive diffusion dominates morphine transfer."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Perfusion circuit flows and compartment volumes (Table 1). Experimental
    # and physiological settings, not estimated. Flows mL/min, volumes mL.
    # ------------------------------------------------------------------
    q_mat <- fixed(13)
    label("Flow rate of the perfusate in the maternal circulation, Q_m (mL/min)") # Table 1: 'Q m ... 13 mL/min' (Kopecky et al. 1999)
    q_fet <- fixed(4)
    label("Flow rate of the perfusate in the fetal circulation, Q_f (mL/min)") # Table 1: 'Q f ... 4 mL/min' (Kopecky et al. 1999)
    v_maternal_reservoir <- fixed(250)
    label("Volume of maternal reservoir, V_mr (mL)") # Table 1: 'V m ... 250 mL' (Kopecky et al. 1999)
    v_maternal_artery <- fixed(0.15)
    label("Volume of maternal artery, V_ma (mL)") # Table 1: 'V ma ... 0.15 mL' (Kurosawa et al. 2020)
    v_maternal_placenta <- fixed(74.7)
    label("Volume of maternal placenta, V_mp (mL)") # Table 1: 'V mp ... 74.7 mL' (Kurosawa et al. 2020)
    v_trophoblast <- fixed(2.68)
    label("Volume of trophoblast, V_t (mL)") # Table 1: 'V t ... 2.68 mL' (Kurosawa et al. 2020)
    v_fetal_capillary <- fixed(1.34)
    label("Volume of fetal capillary, V_fc (mL)") # Table 1: 'V fc ... 1.34 mL' (Kurosawa et al. 2020)
    v_fetal_vein <- fixed(0.15)
    label("Volume of fetal vein, V_fv (mL)") # Table 1: 'V fv ... 0.15 mL' (Kurosawa et al. 2020)
    v_fetal_reservoir <- fixed(150)
    label("Volume of fetal reservoir, V_fr (mL)") # Table 1: 'V f ... 150 mL' (Kopecky et al. 1999)

    # ------------------------------------------------------------------
    # Permeability-surface-area products (mL/min), Table 1 'Value' column (the
    # nominal MATLAB model that reproduces the ex vivo data in Figure 2). These
    # three parameters were fitted; they are carried as log-scale typical values.
    # ------------------------------------------------------------------
    lps_mvm_diff <- log(5.92)
    label("Passive diffusion on the microvillus (maternal) membrane, PS_MVM_diff (mL/min)") # Table 1: 'PS MVM, diff ... 5.92 mL/min' (Fitted)
    lps_mvm_active_efflux <- log(1.25)
    label("P-gp active efflux on the microvillus membrane (trophoblast to maternal placenta), PS_MVM_act_eff (mL/min)") # Table 1: 'PS MVM,act,eff ... 1.25 mL/min' (Fitted)
    lps_basal_membrane_diffusion <- log(2.3)
    label("Passive diffusion on the basal (fetal) membrane, PS_BM_diff (mL/min)") # Table 1: 'PS BM, diff ... 2.3 mL/min' (Fitted)

    # No between-experiment variability or residual-error magnitude is printed
    # for the deterministic MATLAB model, so this file carries typical values
    # only.
  })

  model({
    ps_mvm_diff <- exp(lps_mvm_diff)
    ps_mvm_active_efflux <- exp(lps_mvm_active_efflux)
    ps_basal_membrane_diffusion <- exp(lps_basal_membrane_diffusion)

    # Concentrations (ng/mL) from amounts (ng) and compartment volumes (mL).
    c_mr <- maternal_reservoir / v_maternal_reservoir
    c_ma <- maternal_artery / v_maternal_artery
    c_mp <- maternal_placenta / v_maternal_placenta
    c_t <- trophoblast / v_trophoblast
    c_fc <- fetal_capillary / v_fetal_capillary
    c_fv <- fetal_vein / v_fetal_vein
    c_fr <- fetal_reservoir / v_fetal_reservoir

    # Equations 1-7 written as amount balances (ng/min): each d/dt(C_i)=flux/V_i
    # of the paper becomes d/dt(amount_i)=flux, because amount_i = C_i * V_i.
    # Maternal loop: reservoir -> artery -> placental perfusate -> reservoir.
    d/dt(maternal_reservoir) <- q_mat * (c_mp - c_mr) # Eq 1
    d/dt(maternal_artery) <- q_mat * (c_mr - c_ma) # Eq 2
    # Maternal placenta: convective exchange with the artery/reservoir loop, plus
    # passive diffusion and P-gp active efflux across the MVM with the trophoblast.
    d/dt(maternal_placenta) <-
      q_mat * (c_ma - c_mp) +
      (ps_mvm_active_efflux + ps_mvm_diff) * c_t -
      ps_mvm_diff * c_mp # Eq 3
    # Trophoblast: passive + P-gp efflux exchange with maternal perfusate across
    # the MVM, and passive exchange with the fetal capillary across the BM.
    d/dt(trophoblast) <-
      ps_mvm_diff * c_mp +
      ps_basal_membrane_diffusion * c_fc -
      (ps_mvm_active_efflux + ps_mvm_diff + ps_basal_membrane_diffusion) * c_t # Eq 4
    # Fetal loop: reservoir -> capillary (<-> trophoblast across BM) -> vein ->
    # reservoir.
    d/dt(fetal_capillary) <-
      q_fet * (c_fr - c_fc) +
      ps_basal_membrane_diffusion * c_t -
      ps_basal_membrane_diffusion * c_fc # Eq 5
    d/dt(fetal_vein) <- q_fet * (c_fc - c_fv) # Eq 6
    d/dt(fetal_reservoir) <- q_fet * (c_fv - c_fr) # Eq 7

    # Observed quantities: morphine concentration in the maternal reservoir (MR)
    # and the fetal reservoir (FR) (Figure 2).
    Cmaternal <- c_mr
    Cfetal <- c_fr
  })
}
