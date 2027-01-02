Ursino_2020_basalGanglia <- function() {
  description <- "QSP. Neurocomputational firing-rate model of action selection in the basal ganglia used for the alternate finger tapping task in Ursino 2020 (updated from Baston 2016 and Ursino & Baston 2018 with faster membrane time constant tau = 10 ms, lateral inhibition time constant tau_L = 50 ms, 4 action channels Nc = 4 as executed in the authors' ModelDB 261624 MATLAB code BG_model_function_tapping_mauro_3.m, and epoch-100 Parkinson-type cortico-striatal synapses from W_tot_new_W0e5_D1e0.mat). Layers: motor cortex with lateral inhibition, striatal Go (D1) and NoGo (D2) neurons, globus pallidus externa (GPe), globus pallidus interna / substantia nigra reticulata (GPi/SNr), subthalamic nucleus (STN, driven by unordered cortical conflict energy), thalamus, and a single cholinergic interneuron (ChI). Dopaminergic input D comes from the levodopa PK/PD models (modellib('Ursino_2020_levodopa_stable') and modellib('Ursino_2020_levodopa_fluctuating')). During alternating finger tapping, channels 1 and 2 alternate stimuli (stim1, stim2) while channels 3 and 4 remain unstimulated (stim3 = stim4 = 0) but contribute cortical excitation, lateral inhibition, and tonic GPe inhibition onto the STN. The paper's simulations start from tonic rest (u_gpe = 1, u_gpi = 3, u_chi = 1 - 0.5 * D); the model's zero initial state is not that rest state (see the vignette). Time is in ms; all activities are dimensionless (0 to 1). Deterministic: no between-subject variability and no residual error."
  reference <- "Ursino M, Magosso E, Lopane G, Calandra-Buonaura G, Cortelli P, Contin M. Mathematical modeling and parameter estimation of levodopa motor response in patients with parkinson disease. PLoS One. 2020;15(3):e0229729. doi:10.1371/journal.pone.0229729. Published MATLAB code and epoch-100 synapse matrices: ModelDB accession 261624 (http://modeldb.yale.edu/261624)."
  vignette <- "Ursino_2020_levodopa"
  paper_specific_parameters <- c(
    "d_input",
    "stim1",
    "stim2",
    "stim3",
    "stim4",
    "sig_slope",
    "sig_u0",
    "threshold_activity_go",
    "gain_dopamine_go",
    "gain_dopamine_nogo",
    "gain_dopamine_chi",
    "i_gpe",
    "i_gpi",
    "i_chi",
    "w_lat",
    "w_cs",
    "weight_thalamus_cortex",
    "weight_cortex_go1",
    "weight_cortex_go2",
    "w_gs_11",
    "w_gs_12",
    "w_gs_21",
    "w_gs_22",
    "w_gs_inactive",
    "weight_cortex_nogo1",
    "weight_cortex_nogo2",
    "w_ns_11",
    "w_ns_12",
    "w_ns_21",
    "w_ns_22",
    "w_ns_inactive",
    "weight_nogo_gpe",
    "weight_gpe_gpi",
    "weight_go_gpi",
    "weight_cortex_thalamus",
    "weight_gpi_thalamus",
    "w_estn",
    "w_istn",
    "k_energy",
    "w_stne",
    "weight_cholinergic_go",
    "weight_cholinergic_nogo"
  )
  units <- list(time = "ms", dosing = "not applicable", concentration = "unitless")

  covariateData <- list()

  paper_specific_compartments <- c(
    "u_lat1",
    "u_lat2",
    "u_lat3",
    "u_lat4",
    "u_cortex1",
    "u_cortex2",
    "u_cortex3",
    "u_cortex4",
    "u_go1",
    "u_go2",
    "u_go3",
    "u_go4",
    "u_nogo1",
    "u_nogo2",
    "u_nogo3",
    "u_nogo4",
    "u_gpe1",
    "u_gpe2",
    "u_gpe3",
    "u_gpe4",
    "u_gpi1",
    "u_gpi2",
    "u_gpi3",
    "u_gpi4",
    "u_stn",
    "u_thal1",
    "u_thal2",
    "u_thal3",
    "u_thal4",
    "u_chi"
  )

  compartmentData <- list(
    u_lat1 = list(
      analyte = "lateral-inhibition input to motor-cortex neuron 1 (u_1^L)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_lat2 = list(
      analyte = "lateral-inhibition input to motor-cortex neuron 2 (u_2^L)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_lat3 = list(
      analyte = "lateral-inhibition input to motor-cortex neuron 3 (u_3^L)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_lat4 = list(
      analyte = "lateral-inhibition input to motor-cortex neuron 4 (u_4^L)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_cortex1 = list(
      analyte = "postsynaptic variable of motor-cortex neuron 1 (u_1^C)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_cortex2 = list(
      analyte = "postsynaptic variable of motor-cortex neuron 2 (u_2^C)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_cortex3 = list(
      analyte = "postsynaptic variable of motor-cortex neuron 3 (u_3^C)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_cortex4 = list(
      analyte = "postsynaptic variable of motor-cortex neuron 4 (u_4^C)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_go1 = list(
      analyte = "postsynaptic variable of striatal Go (D1) neuron 1 (u_1^G)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_go2 = list(
      analyte = "postsynaptic variable of striatal Go (D1) neuron 2 (u_2^G)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_go3 = list(
      analyte = "postsynaptic variable of striatal Go (D1) neuron 3 (u_3^G)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_go4 = list(
      analyte = "postsynaptic variable of striatal Go (D1) neuron 4 (u_4^G)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_nogo1 = list(
      analyte = "postsynaptic variable of striatal NoGo (D2) neuron 1 (u_1^N)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_nogo2 = list(
      analyte = "postsynaptic variable of striatal NoGo (D2) neuron 2 (u_2^N)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_nogo3 = list(
      analyte = "postsynaptic variable of striatal NoGo (D2) neuron 3 (u_3^N)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_nogo4 = list(
      analyte = "postsynaptic variable of striatal NoGo (D2) neuron 4 (u_4^N)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpe1 = list(
      analyte = "postsynaptic variable of globus pallidus externa neuron 1 (u_1^E)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpe2 = list(
      analyte = "postsynaptic variable of globus pallidus externa neuron 2 (u_2^E)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpe3 = list(
      analyte = "postsynaptic variable of globus pallidus externa neuron 3 (u_3^E)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpe4 = list(
      analyte = "postsynaptic variable of globus pallidus externa neuron 4 (u_4^E)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpi1 = list(
      analyte = "postsynaptic variable of globus pallidus interna / SNr neuron 1 (u_1^I)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpi2 = list(
      analyte = "postsynaptic variable of globus pallidus interna / SNr neuron 2 (u_2^I)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpi3 = list(
      analyte = "postsynaptic variable of globus pallidus interna / SNr neuron 3 (u_3^I)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_gpi4 = list(
      analyte = "postsynaptic variable of globus pallidus interna / SNr neuron 4 (u_4^I)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_stn = list(
      analyte = "postsynaptic variable of the subthalamic nucleus (u^STN)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_thal1 = list(
      analyte = "postsynaptic variable of thalamic neuron 1 (u_1^T)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_thal2 = list(
      analyte = "postsynaptic variable of thalamic neuron 2 (u_2^T)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_thal3 = list(
      analyte = "postsynaptic variable of thalamic neuron 3 (u_3^T)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_thal4 = list(
      analyte = "postsynaptic variable of thalamic neuron 4 (u_4^T)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    u_chi = list(
      analyte = "postsynaptic variable of the striatal cholinergic interneuron (u^H)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    disease_state = "Parkinson disease (13 stable and 13 fluctuating responders; common basal ganglia network shared across all patients)",
    notes = "Network parameters (S1 Tables S1-S2 and ModelDB 261624 BG_model_function_tapping_mauro_3.m / W_tot_new_W0e5_D1e0.mat epoch 100) are shared across all 26 patients; only the levodopa-driven dopaminergic input D is patient-specific."
  )

  ini({
    # Inputs held constant within a simulation segment
    d_input <- fixed(0.45); label("Dopaminergic input D (unitless)") # Example value inside active tapping range of Fig 3 (D >= 0.406)
    stim1 <- fixed(1); label("Sensory stimulus to action channel 1, s_1 (unitless)") # BG_model_function_tapping_mauro_3.m S0 = [1, 0, 0, 0]
    stim2 <- fixed(0); label("Sensory stimulus to action channel 2, s_2 (unitless)") # BG_model_function_tapping_mauro_3.m S0 = [1, 0, 0, 0]
    stim3 <- fixed(0); label("Sensory stimulus to action channel 3, s_3 (unitless)") # BG_model_function_tapping_mauro_3.m S0 = [1, 0, 0, 0]
    stim4 <- fixed(0); label("Sensory stimulus to action channel 4, s_4 (unitless)") # BG_model_function_tapping_mauro_3.m S0 = [1, 0, 0, 0]

    # Neuron dynamics (S1 Table S1; BG_model_function_tapping_mauro_3.m lines 8-9)
    time_constant_membrane <- fixed(10); label("Membrane time constant tau (ms)") # S1 Table S1 and BG_model_function_tapping_mauro_3.m tau = 10 ms
    time_constant_lateral_inhibition <- fixed(50); label("Time constant of cortical lateral inhibition tau_L (ms)") # BG_model_function_tapping_mauro_3.m tauL = 5 * tau = 50 ms (S1 Table S1 misprints 5 ms)
    sig_slope <- fixed(4); label("Sigmoid central slope a (unitless)") # S1 Table S1, a = 4
    sig_u0 <- fixed(1); label("Sigmoid central position u0 (unitless)") # S1 Table S1, u0 = 1

    # Dopamine, acetylcholine, and tonic inputs (S1 Table S1; BG_model_function_tapping_mauro_3.m)
    threshold_activity_go <- fixed(0.35); label("Go-activity threshold of dopamine contrast-enhancement term theta_G (unitless)") # S1 Table S1, theta_G = 0.35
    gain_dopamine_go <- fixed(0.75); label("Dopamine gain on Go neurons alpha (unitless)") # S1 Table S1, alpha = 0.75
    gain_dopamine_nogo <- fixed(-1); label("Dopamine gain on NoGo neurons beta (unitless)") # S1 Table S1, beta = -1
    gain_dopamine_chi <- fixed(-0.5); label("Dopamine gain on cholinergic interneuron gamma (unitless)") # S1 Table S1, gamma = -0.5
    i_gpe <- fixed(1); label("Tonic external input to GPe I_E (unitless)") # S1 Table S1, I_E = 1
    i_gpi <- fixed(3); label("Tonic external input to GPi I_I (unitless)") # S1 Table S1, I_I = 3
    i_chi <- fixed(1); label("Tonic external input to cholinergic interneuron I_H (unitless)") # S1 Table S1, I_H = 1.0

    # Synaptic weights (S1 Table S2; exact epoch-100 matrices from ModelDB 261624 W_tot_new_W0e5_D1e0.mat)
    w_lat <- fixed(-1.2); label("Cortical lateral inhibition l_ij, i != j (unitless)") # S1 Table S2, L: l_ij = -1.2
    w_cs <- fixed(1); label("Stimulus to cortex w_ij^CS (unitless)") # S1 Table S2 and BG_model_function_tapping_mauro_3.m Wcs = ones(4, 4)
    weight_thalamus_cortex <- fixed(4); label("Thalamus to cortex w_ii^CT (unitless)") # S1 Table S2, W^CT: w_ii = 4
    weight_cortex_go1 <- fixed(0.53214); label("Cortex to Go channel 1 w_11^GC (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.53)
    weight_cortex_go2 <- fixed(0.523042); label("Cortex to Go channel 2 w_22^GC (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.53)
    w_gs_11 <- fixed(0.525526); label("Stimulus 1 to Go channel 1 w_11^GS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.53)
    w_gs_12 <- fixed(0.401351); label("Stimulus 2 to Go channel 1 w_12^GS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.40)
    w_gs_21 <- fixed(0.395474); label("Stimulus 1 to Go channel 2 w_21^GS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.40)
    w_gs_22 <- fixed(0.523749); label("Stimulus 2 to Go channel 2 w_22^GS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.53)
    w_gs_inactive <- fixed(0.5); label("Stimulus to Go diagonal for channels 3 and 4 w_33^GS = w_44^GS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100
    weight_cortex_nogo1 <- fixed(0.456638); label("Cortex to NoGo channel 1 w_11^NC (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.46)
    weight_cortex_nogo2 <- fixed(0.463169); label("Cortex to NoGo channel 2 w_22^NC (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.46)
    w_ns_11 <- fixed(0.415618); label("Stimulus 1 to NoGo channel 1 w_11^NS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.42)
    w_ns_12 <- fixed(0.448614); label("Stimulus 2 to NoGo channel 1 w_12^NS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.45)
    w_ns_21 <- fixed(0.450886); label("Stimulus 1 to NoGo channel 2 w_21^NS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.45)
    w_ns_22 <- fixed(0.419996); label("Stimulus 2 to NoGo channel 2 w_22^NS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100 (S1 Table S2 rounded 0.42)
    w_ns_inactive <- fixed(0.5); label("Stimulus to NoGo diagonal for channels 3 and 4 w_33^NS = w_44^NS (unitless)") # ModelDB 261624 W_tot_new_W0e5_D1e0.mat epoch 100
    weight_nogo_gpe <- fixed(-2.2); label("NoGo to GPe w_ii^EN (unitless)") # S1 Table S2, W^EN: w_ii = -2.2
    weight_gpe_gpi <- fixed(-3); label("GPe to GPi w_ii^IE (unitless)") # S1 Table S2, W^IE: w_ii = -3
    weight_go_gpi <- fixed(-36); label("Go to GPi w_ii^IG (unitless)") # S1 Table S2, W^IG: w_ii = -36
    weight_cortex_thalamus <- fixed(3); label("Cortex to thalamus w_ii^TC (unitless)") # S1 Table S2, W^TC: w_ii = 3
    weight_gpi_thalamus <- fixed(-3); label("GPi to thalamus w_ii^TI (unitless)") # S1 Table S2, W^TI: w_ii = -3
    w_estn <- fixed(1); label("STN to GPe w^ESTN (unitless)") # S1 Table S2, w^ESTN = 1
    w_istn <- fixed(30); label("STN to GPi w^ISTN (unitless)") # S1 Table S2, w^ISTN = 30
    k_energy <- fixed(7); label("Cortical conflict energy to STN k_E (unitless)") # S1 Table S2, k_E = 7
    w_stne <- fixed(-1); label("GPe to STN w_j^STNE (unitless)") # S1 Table S2, W^STNE: w_j = -1
    weight_cholinergic_go <- fixed(-1); label("Cholinergic interneuron to Go w^GH (unitless)") # S1 Table S2, w^GH = -1
    weight_cholinergic_nogo <- fixed(1); label("Cholinergic interneuron to NoGo w^NH (unitless)") # S1 Table S2, w^NH = 1
  })

  model({
    # S1 Equation 4: sigmoid firing rates y = 1 / (1 + exp(-a (u - u0))) = expit(a (u - u0))
    y_cortex1 <- expit(sig_slope * (u_cortex1 - sig_u0))
    y_cortex2 <- expit(sig_slope * (u_cortex2 - sig_u0))
    y_cortex3 <- expit(sig_slope * (u_cortex3 - sig_u0))
    y_cortex4 <- expit(sig_slope * (u_cortex4 - sig_u0))
    y_go1 <- expit(sig_slope * (u_go1 - sig_u0))
    y_go2 <- expit(sig_slope * (u_go2 - sig_u0))
    y_go3 <- expit(sig_slope * (u_go3 - sig_u0))
    y_go4 <- expit(sig_slope * (u_go4 - sig_u0))
    y_nogo1 <- expit(sig_slope * (u_nogo1 - sig_u0))
    y_nogo2 <- expit(sig_slope * (u_nogo2 - sig_u0))
    y_nogo3 <- expit(sig_slope * (u_nogo3 - sig_u0))
    y_nogo4 <- expit(sig_slope * (u_nogo4 - sig_u0))
    y_gpe1 <- expit(sig_slope * (u_gpe1 - sig_u0))
    y_gpe2 <- expit(sig_slope * (u_gpe2 - sig_u0))
    y_gpe3 <- expit(sig_slope * (u_gpe3 - sig_u0))
    y_gpe4 <- expit(sig_slope * (u_gpe4 - sig_u0))
    y_gpi1 <- expit(sig_slope * (u_gpi1 - sig_u0))
    y_gpi2 <- expit(sig_slope * (u_gpi2 - sig_u0))
    y_gpi3 <- expit(sig_slope * (u_gpi3 - sig_u0))
    y_gpi4 <- expit(sig_slope * (u_gpi4 - sig_u0))
    y_stn <- expit(sig_slope * (u_stn - sig_u0))
    y_thal1 <- expit(sig_slope * (u_thal1 - sig_u0))
    y_thal2 <- expit(sig_slope * (u_thal2 - sig_u0))
    y_thal3 <- expit(sig_slope * (u_thal3 - sig_u0))
    y_thal4 <- expit(sig_slope * (u_thal4 - sig_u0))
    y_chi <- expit(sig_slope * (u_chi - sig_u0))

    # Cortical conflict energy (BG_model_function_tapping_mauro_3.m lines 210-215: unordered pairs i < j)
    energy <- y_cortex1 * (y_cortex2 + y_cortex3 + y_cortex4) +
      y_cortex2 * (y_cortex3 + y_cortex4) +
      y_cortex3 * y_cortex4

    stim_sum <- stim1 + stim2 + stim3 + stim4
    cortex_sum <- y_cortex1 + y_cortex2 + y_cortex3 + y_cortex4

    # S1 Equations 5-6: motor cortex with lateral inhibition and thalamic feedback
    d/dt(u_lat1) <- (-u_lat1 + w_lat * (cortex_sum - y_cortex1)) / time_constant_lateral_inhibition
    d/dt(u_lat2) <- (-u_lat2 + w_lat * (cortex_sum - y_cortex2)) / time_constant_lateral_inhibition
    d/dt(u_lat3) <- (-u_lat3 + w_lat * (cortex_sum - y_cortex3)) / time_constant_lateral_inhibition
    d/dt(u_lat4) <- (-u_lat4 + w_lat * (cortex_sum - y_cortex4)) / time_constant_lateral_inhibition

    d/dt(u_cortex1) <- (-u_cortex1 + w_cs * stim_sum + u_lat1 + weight_thalamus_cortex * y_thal1) / time_constant_membrane
    d/dt(u_cortex2) <- (-u_cortex2 + w_cs * stim_sum + u_lat2 + weight_thalamus_cortex * y_thal2) / time_constant_membrane
    d/dt(u_cortex3) <- (-u_cortex3 + w_cs * stim_sum + u_lat3 + weight_thalamus_cortex * y_thal3) / time_constant_membrane
    d/dt(u_cortex4) <- (-u_cortex4 + w_cs * stim_sum + u_lat4 + weight_thalamus_cortex * y_thal4) / time_constant_membrane

    # S1 Equation 8: Go neurons (direct pathway) with dopamine contrast enhancement and ChI inhibition
    d/dt(u_go1) <- (-u_go1 + w_gs_11 * stim1 + w_gs_12 * stim2 + weight_cortex_go1 * y_cortex1 + gain_dopamine_go * d_input * (y_go1 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane
    d/dt(u_go2) <- (-u_go2 + w_gs_21 * stim1 + w_gs_22 * stim2 + weight_cortex_go2 * y_cortex2 + gain_dopamine_go * d_input * (y_go2 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane
    d/dt(u_go3) <- (-u_go3 + w_gs_inactive * stim3 + gain_dopamine_go * d_input * (y_go3 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane
    d/dt(u_go4) <- (-u_go4 + w_gs_inactive * stim4 + gain_dopamine_go * d_input * (y_go4 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane

    # S1 Equation 10: NoGo neurons (indirect pathway)
    d/dt(u_nogo1) <- (-u_nogo1 + w_ns_11 * stim1 + w_ns_12 * stim2 + weight_cortex_nogo1 * y_cortex1 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane
    d/dt(u_nogo2) <- (-u_nogo2 + w_ns_21 * stim1 + w_ns_22 * stim2 + weight_cortex_nogo2 * y_cortex2 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane
    d/dt(u_nogo3) <- (-u_nogo3 + w_ns_inactive * stim3 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane
    d/dt(u_nogo4) <- (-u_nogo4 + w_ns_inactive * stim4 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane

    # S1 Equation 12: GPe
    d/dt(u_gpe1) <- (-u_gpe1 + weight_nogo_gpe * y_nogo1 + w_estn * y_stn + i_gpe) / time_constant_membrane
    d/dt(u_gpe2) <- (-u_gpe2 + weight_nogo_gpe * y_nogo2 + w_estn * y_stn + i_gpe) / time_constant_membrane
    d/dt(u_gpe3) <- (-u_gpe3 + weight_nogo_gpe * y_nogo3 + w_estn * y_stn + i_gpe) / time_constant_membrane
    d/dt(u_gpe4) <- (-u_gpe4 + weight_nogo_gpe * y_nogo4 + w_estn * y_stn + i_gpe) / time_constant_membrane

    # S1 Equation 14: GPi / SNr
    d/dt(u_gpi1) <- (-u_gpi1 + weight_go_gpi * y_go1 + weight_gpe_gpi * y_gpe1 + w_istn * y_stn + i_gpi) / time_constant_membrane
    d/dt(u_gpi2) <- (-u_gpi2 + weight_go_gpi * y_go2 + weight_gpe_gpi * y_gpe2 + w_istn * y_stn + i_gpi) / time_constant_membrane
    d/dt(u_gpi3) <- (-u_gpi3 + weight_go_gpi * y_go3 + weight_gpe_gpi * y_gpe3 + w_istn * y_stn + i_gpi) / time_constant_membrane
    d/dt(u_gpi4) <- (-u_gpi4 + weight_go_gpi * y_go4 + weight_gpe_gpi * y_gpe4 + w_istn * y_stn + i_gpi) / time_constant_membrane

    # S1 Equation 16: STN
    d/dt(u_stn) <- (-u_stn + k_energy * energy + w_stne * (y_gpe1 + y_gpe2 + y_gpe3 + y_gpe4)) / time_constant_membrane

    # S1 Equation 19: thalamus
    d/dt(u_thal1) <- (-u_thal1 + weight_gpi_thalamus * y_gpi1 + weight_cortex_thalamus * y_cortex1) / time_constant_membrane
    d/dt(u_thal2) <- (-u_thal2 + weight_gpi_thalamus * y_gpi2 + weight_cortex_thalamus * y_cortex2) / time_constant_membrane
    d/dt(u_thal3) <- (-u_thal3 + weight_gpi_thalamus * y_gpi3 + weight_cortex_thalamus * y_cortex3) / time_constant_membrane
    d/dt(u_thal4) <- (-u_thal4 + weight_gpi_thalamus * y_gpi4 + weight_cortex_thalamus * y_cortex4) / time_constant_membrane

    # S1 Equation 21: cholinergic interneuron
    d/dt(u_chi) <- (-u_chi + i_chi + gain_dopamine_chi * d_input) / time_constant_membrane
  })
}
