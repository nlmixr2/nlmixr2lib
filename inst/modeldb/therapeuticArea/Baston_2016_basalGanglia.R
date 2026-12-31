Baston_2016_basalGanglia <- function() {
  description <- "QSP. Neurocomputational firing-rate model of action selection in the basal ganglia (Baston and Ursino 2015 network, two action channels as used for the alternate finger tapping task in Baston 2016). Each neuron integrates its weighted inputs with a first-order membrane time constant (24 ms; 120 ms for cortical lateral inhibition) and fires through a logistic sigmoid with slope 4 and centre 1. Layers: motor cortex with lateral inhibition, striatal Go (D1) and NoGo (D2) neurons, globus pallidus externa (GPe), globus pallidus interna / substantia nigra reticulata (GPi), subthalamic nucleus (STN, driven by a cortical conflict energy), thalamus and a single cholinergic interneuron (ChI). The dopaminergic input D excites active Go neurons and inhibits weakly active ones (contrast enhancement), inhibits NoGo neurons and inhibits the cholinergic interneuron, which in turn inhibits Go and excites NoGo. The sensory stimulus (stim1, stim2) selects the action; an action is taken when its cortical neuron approaches full activity. D, stim1 and stim2 are parameters so that a simulation can hold or switch them; in Baston 2016 D comes from the levodopa pharmacokinetic-pharmacodynamic models (modellib('Baston_2016_levodopa_stable1') and siblings). The paper's simulations start from the resting state reached with no stimulus; the model's zero initial state is not that rest state (see the vignette). Time is in ms; all activities are dimensionless (0 to 1). Deterministic: no between-subject variability and no residual error."
  reference <- "Baston C, Contin M, Calandra Buonaura G, Cortelli P, Ursino M. A Mathematical Model of Levodopa Medication Effect on Basal Ganglia in Parkinson's Disease: An Application to the Alternate Finger Tapping Task. Front Hum Neurosci. 2016;10:280. doi:10.3389/fnhum.2016.00280"
  vignette <- "Baston_2016_levodopa"
  paper_specific_parameters <- c(
    "d_input",
    "gain_dopamine_chi",
    "i_chi",
    "i_gpe",
    "i_gpi",
    "k_energy",
    "sig_slope",
    "sig_u0",
    "stim1",
    "stim2",
    "threshold_activity_go",
    "w_cs_other",
    "w_cs_same",
    "weight_thalamus_cortex",
    "weight_nogo_gpe",
    "w_estn",
    "weight_cortex_go",
    "weight_cholinergic_go",
    "w_gs_other",
    "w_gs_same",
    "weight_gpe_gpi",
    "weight_go_gpi",
    "w_istn",
    "w_lat",
    "weight_cortex_nogo",
    "weight_cholinergic_nogo",
    "w_ns_other",
    "w_ns_same",
    "w_stne",
    "weight_cortex_thalamus",
    "weight_gpi_thalamus",
    "gain_dopamine_go",
    "gain_dopamine_nogo"
  )
  units <- list(time = "ms", dosing = "not applicable", concentration = "unitless")

  covariateData <- list()

  # Postsynaptic (membrane) variables u of the network neurons, two action
  # channels (suffix 1, 2) for every layer except the scalar STN and ChI.
  paper_specific_compartments <- c(
    "u_lat1",
    "u_lat2",
    "u_cortex1",
    "u_cortex2",
    "u_go1",
    "u_go2",
    "u_nogo1",
    "u_nogo2",
    "u_gpe1",
    "u_gpe2",
    "u_gpi1",
    "u_gpi2",
    "u_stn",
    "u_thal1",
    "u_thal2",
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
    u_chi = list(
      analyte = "postsynaptic variable of the striatal cholinergic interneuron (u^H)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = "Parkinson's disease (network used to map the dopaminergic input to alternate finger tapping frequency); the network parameters are not fitted to patients",
    notes = "The network parameters (Tables 4 and 5) are common to all patients and were not estimated from the six patients; only the levodopa-driven dopaminergic input D is patient-specific. Tonic D of 0.4 to 0.5 represents a healthy subject and 0.2 to 0.3 a Parkinson's disease patient in this model (Results, 'Simulation of a finger tapping test')."
  )

  ini({
    # Inputs held constant within a simulation segment
    d_input <- fixed(0.22); label("Dopaminergic input D (unitless)") # Figure 5 and Results: D = 0.22, 'typical of a PD patient' (D = 0.55 for the healthy example of Figure 4)
    stim1 <- fixed(1); label("Sensory stimulus to action channel 1, s_1 (unitless)") # Results: first stimulus S = [1 0]
    stim2 <- fixed(0); label("Sensory stimulus to action channel 2, s_2 (unitless)") # Results: first stimulus S = [1 0]

    # Neuron dynamics (Table 4; Appendix Equations 8 and 10)
    time_constant_membrane <- fixed(24); label("Membrane time constant tau (ms)") # Table 4, tau = 24 ms
    time_constant_lateral_inhibition <- fixed(120); label("Time constant of cortical lateral inhibition tau_L (ms)") # Table 4, tau_L = 120 ms
    sig_slope <- fixed(4); label("Sigmoid central slope a (unitless)") # Table 4, a = 4
    sig_u0 <- fixed(1); label("Sigmoid central position u0 (unitless)") # Table 4, u0 = 1

    # Dopamine, acetylcholine and tonic inputs (Table 4)
    threshold_activity_go <- fixed(0.3); label("Go-activity threshold of the dopamine contrast-enhancement term theta_G (unitless)") # Table 4, theta_G = 0.3
    gain_dopamine_go <- fixed(1); label("Dopamine gain on Go neurons alpha (unitless)") # Table 4, alpha = 1
    gain_dopamine_nogo <- fixed(-1); label("Dopamine gain on NoGo neurons beta (unitless)") # Table 4, beta = -1
    gain_dopamine_chi <- fixed(-1); label("Dopamine gain on the cholinergic interneuron gamma (unitless)") # Table 4, gamma = -1
    i_gpe <- fixed(1); label("Tonic external input to GPe I_E (unitless)") # Table 4, I_E = 1
    i_gpi <- fixed(3); label("Tonic external input to GPi I_I (unitless)") # Table 4, I_I = 3
    i_chi <- fixed(1.25); label("Tonic external input to the cholinergic interneuron I_H (unitless)") # Table 4, I_H = 1.25

    # Synaptic weights (Table 5)
    w_lat <- fixed(-1.2); label("Cortical lateral inhibition l_ij, i != j (unitless)") # Table 5, L: l_ij = -1.2
    w_cs_same <- fixed(1.1); label("Stimulus to cortex, same channel w_ii^CS (unitless)") # Table 5, W^CS: w_ii = 1.1
    w_cs_other <- fixed(0.2); label("Stimulus to cortex, other channel w_ij^CS (unitless)") # Table 5, W^CS: w_ij (i != j) = 0.2
    weight_thalamus_cortex <- fixed(4); label("Thalamus to cortex w_ii^CT (unitless)") # Table 5, W^CT: w_ii = 4
    weight_cortex_go <- fixed(0.48); label("Cortex to Go w_ii^GC (unitless)") # Table 5, W^GC: w_ii = 0.48
    w_gs_same <- fixed(0.9); label("Stimulus to Go, same channel w_ii^GS (unitless)") # Table 5, W^GS: w_ii = 0.9
    w_gs_other <- fixed(0); label("Stimulus to Go, other channel w_ij^GS (unitless)") # Table 5, W^GS: w_ij (i != j) = 0
    weight_cortex_nogo <- fixed(1.08); label("Cortex to NoGo w_ii^NC (unitless)") # Table 5, W^NC: w_ii = 1.08
    w_ns_same <- fixed(0.1); label("Stimulus to NoGo, same channel w_ii^NS (unitless)") # Table 5, W^NS: w_ii = 0.1
    w_ns_other <- fixed(0); label("Stimulus to NoGo, other channel w_ij^NS (unitless)") # Table 5, W^NS: w_ij (i != j) = 0
    weight_nogo_gpe <- fixed(-2.2); label("NoGo to GPe w_ii^EN (unitless)") # Table 5, W^EN: w_ii = -2.2
    weight_gpe_gpi <- fixed(-3); label("GPe to GPi w_ii^IE (unitless)") # Table 5, W^IE: w_ii = -3
    weight_go_gpi <- fixed(-12); label("Go to GPi w_ii^IG (unitless)") # Table 5, W^IG: w_ii = -12
    weight_cortex_thalamus <- fixed(3); label("Cortex to thalamus w_ii^TC (unitless)") # Table 5, W^TC: w_ii = 3
    weight_gpi_thalamus <- fixed(-3); label("GPi to thalamus w_ii^TI (unitless)") # Table 5, W^TI: w_ii = -3
    w_estn <- fixed(1); label("STN to GPe w^ESTN (unitless)") # Table 5, w^ESTN = 1
    w_istn <- fixed(14); label("STN to GPi w^ISTN (unitless)") # Table 5, w^ISTN = 14
    k_energy <- fixed(7); label("Cortical conflict energy to STN k_E (unitless)") # Table 5, k_E = 7
    w_stne <- fixed(-1); label("GPe to STN w_j^STNE (unitless)") # Table 5, W^STNE: w_j = -1
    weight_cholinergic_go <- fixed(-1); label("Cholinergic interneuron to Go w^GH (unitless)") # Table 5, w^GH = -1
    weight_cholinergic_nogo <- fixed(1); label("Cholinergic interneuron to NoGo w^NH (unitless)") # Table 5, w^NH = 1
  })

  model({
    # Appendix Equation 10: y = 1 / (1 + exp(-a (u - u0))) = expit(a (u - u0))
    y_cortex1 <- expit(sig_slope * (u_cortex1 - sig_u0))
    y_cortex2 <- expit(sig_slope * (u_cortex2 - sig_u0))
    y_go1 <- expit(sig_slope * (u_go1 - sig_u0))
    y_go2 <- expit(sig_slope * (u_go2 - sig_u0))
    y_nogo1 <- expit(sig_slope * (u_nogo1 - sig_u0))
    y_nogo2 <- expit(sig_slope * (u_nogo2 - sig_u0))
    y_gpe1 <- expit(sig_slope * (u_gpe1 - sig_u0))
    y_gpe2 <- expit(sig_slope * (u_gpe2 - sig_u0))
    y_gpi1 <- expit(sig_slope * (u_gpi1 - sig_u0))
    y_gpi2 <- expit(sig_slope * (u_gpi2 - sig_u0))
    y_stn <- expit(sig_slope * (u_stn - sig_u0))
    y_thal1 <- expit(sig_slope * (u_thal1 - sig_u0))
    y_thal2 <- expit(sig_slope * (u_thal2 - sig_u0))
    y_chi <- expit(sig_slope * (u_chi - sig_u0))

    # Equation 23: conflict energy, summed over ordered pairs i != j
    energy <- 2 * y_cortex1 * y_cortex2

    # Equations 11-12: cortex with lateral inhibition and thalamic feedback
    d/dt(u_lat1) <- (-u_lat1 + w_lat * y_cortex2) / time_constant_lateral_inhibition
    d/dt(u_lat2) <- (-u_lat2 + w_lat * y_cortex1) / time_constant_lateral_inhibition
    d/dt(u_cortex1) <- (-u_cortex1 + w_cs_same * stim1 + w_cs_other * stim2 + u_lat1 + weight_thalamus_cortex * y_thal1) / time_constant_membrane
    d/dt(u_cortex2) <- (-u_cortex2 + w_cs_other * stim1 + w_cs_same * stim2 + u_lat2 + weight_thalamus_cortex * y_thal2) / time_constant_membrane

    # Equation 14: Go neurons with dopamine contrast enhancement and ChI inhibition
    d/dt(u_go1) <- (-u_go1 + w_gs_same * stim1 + w_gs_other * stim2 + weight_cortex_go * y_cortex1 + gain_dopamine_go * d_input * (y_go1 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane
    d/dt(u_go2) <- (-u_go2 + w_gs_other * stim1 + w_gs_same * stim2 + weight_cortex_go * y_cortex2 + gain_dopamine_go * d_input * (y_go2 - threshold_activity_go) + weight_cholinergic_go * y_chi) / time_constant_membrane

    # Equation 16: NoGo neurons
    d/dt(u_nogo1) <- (-u_nogo1 + w_ns_same * stim1 + w_ns_other * stim2 + weight_cortex_nogo * y_cortex1 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane
    d/dt(u_nogo2) <- (-u_nogo2 + w_ns_other * stim1 + w_ns_same * stim2 + weight_cortex_nogo * y_cortex2 + gain_dopamine_nogo * d_input + weight_cholinergic_nogo * y_chi) / time_constant_membrane

    # Equation 18 (leak term on the GPe state; the printed -u_i^N is a typographical slip)
    d/dt(u_gpe1) <- (-u_gpe1 + weight_nogo_gpe * y_nogo1 + w_estn * y_stn + i_gpe) / time_constant_membrane
    d/dt(u_gpe2) <- (-u_gpe2 + weight_nogo_gpe * y_nogo2 + w_estn * y_stn + i_gpe) / time_constant_membrane

    # Equation 20: GPi / SNr
    d/dt(u_gpi1) <- (-u_gpi1 + weight_go_gpi * y_go1 + weight_gpe_gpi * y_gpe1 + w_istn * y_stn + i_gpi) / time_constant_membrane
    d/dt(u_gpi2) <- (-u_gpi2 + weight_go_gpi * y_go2 + weight_gpe_gpi * y_gpe2 + w_istn * y_stn + i_gpi) / time_constant_membrane

    # Equation 22: STN
    d/dt(u_stn) <- (-u_stn + k_energy * energy + w_stne * (y_gpe1 + y_gpe2)) / time_constant_membrane

    # Equation 25: thalamus
    d/dt(u_thal1) <- (-u_thal1 + weight_gpi_thalamus * y_gpi1 + weight_cortex_thalamus * y_cortex1) / time_constant_membrane
    d/dt(u_thal2) <- (-u_thal2 + weight_gpi_thalamus * y_gpi2 + weight_cortex_thalamus * y_cortex2) / time_constant_membrane

    # Equation 27: cholinergic interneuron
    d/dt(u_chi) <- (-u_chi + i_chi + gain_dopamine_chi * d_input) / time_constant_membrane
  })
}
