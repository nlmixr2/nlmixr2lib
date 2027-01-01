Ho_2024_nicotine_placentaperfusion <- function() {
  description <- "Ex vivo (human term placenta, dual-side recirculating closed-closed single-cotyledon perfusion). Seven-compartment mechanistic in silico model of nicotine transfer across an isolated perfused cotyledon: maternal reservoir, maternal artery, maternal placenta (intervillous perfusate), trophoblast, fetal capillary, fetal vein and fetal reservoir, all well stirred. Perfusate recirculates between each reservoir and its half of the cotyledon at the experimental flow. Nicotine crosses the microvillus membrane (maternal side) by passive diffusion (PS_MVM_diff) and the basal membrane (fetal side) by passive diffusion (PS_BM_diff) plus bidirectional organic-cation-transporter (OCT) activity: active influx trophoblast-to-fetal (PS_BM_act_inf) and active efflux fetal-to-trophoblast (PS_BM_act_eff). The system is closed (no metabolism or loss; cotinine was not detectable ex vivo). Implemented in MATLAB (ODE45) by the source authors and reproduces the ex vivo transplacental perfusion data of Pastrakuljic 1998 (Ho 2024 Equations 1-7, Table 1 nominal values). The paper's alternative Monolix mixed-effects fit and its OCT-inhibition scenario are described in the vignette but not shipped (variances and adjusted values are not printed)."
  reference <- paste(
    "Ho H, Zhang S, Kurosawa K, Jiang B, Chiba K. In silico modeling for ex vivo",
    "placenta perfusion of nicotine. Front Pharmacol. 2024;15:1275467.",
    "doi:10.3389/fphar.2024.1275467. PMCID: PMC11047420.",
    "Structure: Figure 1A and Equations 1-7; parameter values: Table 1 ('Value'",
    "column, the nominal MATLAB model that reproduces Figure 2); observed ex vivo",
    "data: Pastrakuljic et al. (1998), as digitised in Figure 2.",
    sep = " "
  )
  vignette <- "Ho_2024_nicotine_placentaperfusion"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")

  # Nicotine is added to the maternal reservoir (the ex vivo experiment loads
  # the maternal perfusate to 40 ng/mL; Methods 2.1).
  dosing <- c("maternal_reservoir")

  # The seven states are the compartments of the ex vivo perfusion circuit and
  # the perfused cotyledon (Figure 1A, Equations 1-7); none is a whole-body
  # compartment, so they are declared paper-specific rather than registered.
  # `maternal_reservoir`, `trophoblast` and `fetal_reservoir` follow the
  # Mian 2021 / Bukkems 2022 placenta-perfusion naming.
  paper_specific_compartments <- c(
    "maternal_reservoir",
    "maternal_artery",
    "maternal_placenta",
    "trophoblast",
    "fetal_capillary",
    "fetal_vein",
    "fetal_reservoir"
  )

  # The reservoirs and the perfusate compartments hold the cell-culture media
  # perfusate, which is not a biological matrix in the specimen vocabulary;
  # the trophoblast is placental tissue.
  compartmentData <- list(
    maternal_reservoir = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE),
    maternal_artery = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE),
    maternal_placenta = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE),
    trophoblast = list(analyte = "nicotine", units = "ng", specimen = "tissue", verified = TRUE),
    fetal_capillary = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE),
    fetal_vein = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE),
    fetal_reservoir = list(analyte = "nicotine", units = "ng", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "ex vivo (human term placenta, isolated single-cotyledon dual perfusion)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste(
      "Closed-circuit (both circulations recirculating) dual-side perfusion of one cotyledon,",
      "cell-culture media perfusate; maternal flow 13-15 mL/min, fetal flow 3-4 mL/min",
      "(nominal 15 and 3 mL/min); maternal reservoir 250 mL, fetal reservoir 150 mL.",
      "Data of Pastrakuljic et al. (1998)."
    ),
    dose_range = paste(
      "nicotine added to the maternal reservoir to an initial concentration of 40 ng/mL",
      "(a plasma level typical after cigarette smoking); 40 ng/mL x 250 mL = 10000 ng"
    ),
    disease_state = "not applicable (ex vivo placental tissue from term deliveries; non-smoking mothers, no chronic drug therapy)",
    notes = paste(
      "The paper additionally re-fits the four permeability-surface parameters in Monolix",
      "(proportional error, correlated random effects on all four) and simulates an",
      "OCT-inhibition scenario by adjusting the four parameters; neither the Monolix",
      "variances/correlations nor the adjusted OCT-inhibition values are printed, so only",
      "the nominal deterministic model (Table 1 'Value' column) is packaged here. Cotinine,",
      "the major nicotine metabolite, was not detectable ex vivo and is not modelled."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Perfusion circuit flows and compartment volumes (Table 1). Experimental
    # and physiological settings, not estimated. Flows mL/min, volumes mL.
    # ------------------------------------------------------------------
    q_mat <- fixed(15)
    label("Flow rate of the perfusate in the maternal circulation, Q_m (mL/min)") # Table 1: 'Q m ... 15 mL/min' (Pastrakuljic et al. 1998)
    q_fet <- fixed(3)
    label("Flow rate of the perfusate in the fetal circulation, Q_f (mL/min)") # Table 1: 'Q f ... 3 mL/min' (Pastrakuljic et al. 1998)
    v_maternal_reservoir <- fixed(250)
    label("Volume of maternal reservoir, V_mr (mL)") # Table 1: 'V mr ... 250 mL' (Pastrakuljic et al. 1998)
    v_maternal_artery <- fixed(0.15)
    label("Volume of maternal artery, V_ma (mL)") # Table 1: 'V ma ... 0.15 mL' (Ho et al. 2022)
    v_maternal_placenta <- fixed(74.7)
    label("Volume of maternal placenta, V_mp (mL)") # Table 1: 'V mp ... 74.7 mL' (Ho et al. 2022)
    v_trophoblast <- fixed(2.68)
    label("Volume of trophoblast, V_t (mL)") # Table 1: 'V t ... 2.68 mL' (Ho et al. 2022)
    v_fetal_capillary <- fixed(1.34)
    label("Volume of fetal capillary, V_fc (mL)") # Table 1: 'V fc ... 1.34 mL' (Ho et al. 2022)
    v_fetal_vein <- fixed(0.15)
    label("Volume of fetal vein, V_fv (mL)") # Table 1: 'V fv ... 0.15 mL' (Ho et al. 2022)
    v_fetal_reservoir <- fixed(150)
    label("Volume of fetal reservoir, V_fr (mL)") # Table 1: 'V fr ... 150 mL' (Pastrakuljic et al. 1998)

    # ------------------------------------------------------------------
    # Permeability-surface-area products (mL/min), Table 1 'Value' column (the
    # nominal MATLAB model that reproduces the ex vivo data in Figure 2). These
    # four parameters were fitted; they are carried as log-scale typical values.
    # ------------------------------------------------------------------
    lps_mvm_diff <- log(15.12)
    label("Passive diffusion on the microvillus (maternal) membrane, PS_MVM_diff (mL/min)") # Table 1: 'PS MVM, diff ... 15.12 mL/min' (Fitted)
    lps_basal_membrane_diffusion <- log(12.13)
    label("Passive diffusion on the basal (fetal) membrane, PS_BM_diff (mL/min)") # Table 1: 'PS BM, diff ... 12.13 mL/min' (Fitted)
    lps_basal_membrane_active_influx <- log(0.9)
    label("OCT active influx on the basal membrane (trophoblast to fetal capillary), PS_BM_act_inf (mL/min)") # Table 1: 'PS BM,act,inf ... 0.9 mL/min' (Fitted)
    lps_basal_membrane_active_efflux <- log(1.2)
    label("OCT active efflux on the basal membrane (fetal capillary to trophoblast), PS_BM_act_eff (mL/min)") # Table 1: 'PS BM,act,eff ... 1.2 mL/min' (Fitted)

    # No between-experiment variability or residual-error magnitude is printed
    # for the deterministic MATLAB model, so this file carries typical values
    # only (see population$notes for the unshipped Monolix fit).
  })

  model({
    ps_mvm_diff <- exp(lps_mvm_diff)
    ps_basal_membrane_diffusion <- exp(lps_basal_membrane_diffusion)
    ps_basal_membrane_active_influx <- exp(lps_basal_membrane_active_influx)
    ps_basal_membrane_active_efflux <- exp(lps_basal_membrane_active_efflux)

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
    d/dt(maternal_placenta) <-
      q_mat * (c_ma - c_mp) + ps_mvm_diff * c_t - ps_mvm_diff * c_mp # Eq 3
    # Trophoblast: passive exchange with maternal perfusate across the MVM, and
    # passive + OCT-mediated exchange with the fetal capillary across the BM.
    d/dt(trophoblast) <-
      ps_mvm_diff * c_mp +
      (ps_basal_membrane_active_influx + ps_basal_membrane_diffusion) * c_fc -
      (ps_mvm_diff + ps_basal_membrane_diffusion + ps_basal_membrane_active_efflux) * c_t # Eq 4
    # Fetal loop: reservoir -> capillary (<-> trophoblast across BM) -> vein ->
    # reservoir.
    d/dt(fetal_capillary) <-
      q_fet * (c_fr - c_fc) +
      (ps_basal_membrane_diffusion + ps_basal_membrane_active_efflux) * c_t -
      (ps_basal_membrane_active_influx + ps_basal_membrane_diffusion) * c_fc # Eq 5
    d/dt(fetal_vein) <- q_fet * (c_fc - c_fv) # Eq 6
    d/dt(fetal_reservoir) <- q_fet * (c_fv - c_fr) # Eq 7

    # Observed quantities: nicotine concentration in the maternal reservoir (MR)
    # and the fetal reservoir (FR) (Figure 2).
    Cmaternal <- c_mr
    Cfetal <- c_fr
  })
}
