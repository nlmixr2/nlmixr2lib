Wickramasinghe_2025_abemaciclib_cns_pbpk <- function() {
  description <- paste(
    "PBPK (9-compartment permeability-limited CNS model, SpatialCNS-PBPK",
    "R/Shiny app v1.0).",
    "Spatial pharmacokinetics of abemaciclib in the human central nervous",
    "system and brain tumors. Nine concentration states: brain blood",
    "(brain_vascular), brain parenchyma adjacent to the CSF tract",
    "(brain_csf_adjacent) and deep brain parenchyma (brain_deep), three",
    "CSF compartments (ventricular, cranial subarachnoid, spinal",
    "subarachnoid) and three tumor compartments (infiltrative rim, bulk",
    "tumor, core). Transport across the BBB, the blood-brain-tumor",
    "barrier and the blood-CSF barrier is the sum of a passive",
    "permeability-surface-area clearance acting on unbound AND unionized",
    "drug (the pH-dependent unionization fractions lam* encode the",
    "progressively acidic tumor interior) and transporter-mediated efflux",
    "and uptake clearances acting on unbound drug. CSF flows from the",
    "ventricles to the cranial and spinal subarachnoid spaces and drains",
    "to blood via arachnoid villi and nerve sheaths; drug also moves",
    "between the CSF tract and brain/tumor by paravascular (glymphatic)",
    "bulk flow and simple diffusion. The model is driven by the systemic",
    "plasma concentration supplied as the time-varying covariate",
    "CP_ABEMACICLIB_UM: plasma acts purely as a forcing function and CNS",
    "uptake does not deplete it, exactly as published. Every one of the 85",
    "system- and drug-specific parameters is fixed to the published value;",
    "none is estimated here."
  )
  reference <- paste(
    "Wickramasinghe CD, Kim S, Li J. SpatialCNS-PBPK: An R/Shiny Web-Based",
    "Application for Physiologically Based Pharmacokinetic Modeling of Spatial",
    "Pharmacokinetics in the Human Central Nervous System and Brain Tumors.",
    "CPT Pharmacometrics Syst Pharmacol. 2025;14(5):864-880.",
    "doi:10.1002/psp4.70026. The nine differential equations are given in Data",
    "S1 of the Supporting Information; the system-specific parameters in Table",
    "1; the drug-specific parameter definitions in Table 2 and their",
    "abemaciclib values, the interindividual variability and the driving",
    "plasma profile in Table S2. The 9-CNS model was originally developed and",
    "validated across six drugs in Li J, Wickramasinghe C, Jiang J, et al.",
    "Clin Pharmacol Ther. 2025;117(3):690-703 (reference 7 of the 2025",
    "tutorial), which was not available when this model was built.",
    sep = " "
  )
  vignette <- "Wickramasinghe_2025_spatial_cns_pbpk"

  units <- list(
    time = "h",
    dosing = "n/a (no dose events; plasma enters as the CP_ABEMACICLIB_UM covariate)",
    concentration = "umol/L"
  )

  covariateData <- list(
    CP_ABEMACICLIB_UM = list(
      description = paste(
        "Instantaneous total abemaciclib plasma concentration, supplied as a",
        "time-varying covariate column. This is the input function of the",
        "9-CNS model: it drives cerebral delivery through the Qbrain term and",
        "is never depleted by CNS uptake."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table S2 supplies a 1010-point population-mean profile over 0-168 h",
        "for glioblastoma patients receiving twice-daily oral abemaciclib",
        "(peak 0.4191 at 124.61 h; median inter-peak interval 11.4 h). The",
        "dose amount is not stated in this paper. Interpolate linearly",
        "between the supplied times, as the app does",
        "(rxSolve(covsInterpolation = \"linear\"))."
      ),
      source_name = "Plasma1"
    )
  )

  compartmentData <- list(
    brain_vascular = list(analyte = "abemaciclib", units = "umol/L", specimen = "plasma", verified = TRUE),
    brain_csf_adjacent = list(analyte = "abemaciclib", units = "umol/L", specimen = "tissue", verified = TRUE),
    brain_deep = list(analyte = "abemaciclib", units = "umol/L", specimen = "tissue", verified = TRUE),
    tumor_rim = list(analyte = "abemaciclib", units = "umol/L", specimen = "tumor", verified = TRUE),
    tumor_bulk = list(analyte = "abemaciclib", units = "umol/L", specimen = "tumor", verified = TRUE),
    tumor_core = list(analyte = "abemaciclib", units = "umol/L", specimen = "tumor", verified = TRUE),
    brain_csf_ventricular = list(analyte = "abemaciclib", units = "umol/L", specimen = "CSF", verified = TRUE),
    brain_csf_sas_cranial = list(analyte = "abemaciclib", units = "umol/L", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal = list(analyte = "abemaciclib", units = "umol/L", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 39,
    disease_state = "glioblastoma (recurrent / newly diagnosed) undergoing tumor resection",
    dose_range = "twice-daily oral abemaciclib; the dose amount is not stated in this paper",
    notes = paste(
      "The driving plasma profile in Table S2 is the population-mean",
      "abemaciclib concentration-time profile determined in glioblastoma",
      "patients and is attributed to reference 7 (Li 2025 Clin Pharmacol",
      "Ther), which was not available when this model was built. Table S2 also carries paired observed",
      "abemaciclib concentrations for 39 patients (subject IDs 100-0049 to",
      "300-0013): 39 non-enhancing tumor, 37 contrast-enhancing tumor and 34",
      "CSF samples (110 in total), collected 120.0-130.1 h after the start of",
      "dosing. No",
      "demographics (age, weight, sex, race) are reported in this paper.",
      "System-specific parameters in Table 1 describe a reference adult",
      "brain (1.2 L parenchyma, 0.15 L total CSF) carrying a 35 mL",
      "contrast-enhancing tumor."
    )
  )

  paper_specific_compartments <- c("tumor_rim", "tumor_bulk", "tumor_core", "brain_csf_ventricular")

  paper_specific_parameters <- c(
    "lqcsink",
    "lqssink",
    "lpsb1b2",
    "lpsb2t1",
    "lpst1t2",
    "lpst2t3",
    "lcleffbbb1",
    "clupbbb1",
    "lcleffbbb2",
    "clupbbb2",
    "clupt1",
    "clupt2",
    "clupt3",
    "lf_unionized_brain_blood",
    "lf_unionized_brain_adjacent",
    "lf_unionized_brain_deep",
    "lf_unionized_tumor_rim",
    "lf_unionized_tumor_bulk",
    "lf_unionized_tumor_core",
    "lf_unionized_ventricle",
    "lf_unionized_cranial_subarachnoid_space",
    "lqglyccsf",
    "lqglyscsf"
  )

  ini({
    # ---------------------------------------------------------------------
    # All 85 parameters are FIXED to the published values: the 9-CNS model is
    # parameterised from physiology (Table 1) and from in vitro-in vivo
    # extrapolation of abemaciclib permeability / transporter / binding data
    # (Table 2, values in Table S2). Nothing is estimated in this paper.
    #
    # Parameters with a non-zero typical value are carried on the log scale so
    # the interindividual variability below is lognormal. The 13 parameters
    # that the paper sets to exactly zero (no measurable uptake transport, no
    # brain metabolism, no cranial-to-spinal CSF back-flow) cannot be
    # log-transformed and carry no eta -- matching the app, whose own virtual
    # patients (Table S3) return exactly zero for every one of them.
    # ---------------------------------------------------------------------

    lv_brain_vascular <- fixed(log(0.063)); label("Volume of brain blood (L)")  # Table 1 + Table S2 'Sim1'
    lv_brain_adjacent <- fixed(log(0.12)); label("Volume of brain parenchyma adjacent to the CSF tract (L)")  # Table 1 + Table S2 'Sim1'
    lv_brain_deep <- fixed(log(1.08)); label("Volume of deep brain parenchyma (L)")  # Table 1 + Table S2 'Sim1'
    lv_tumor_rim <- fixed(log(0.07)); label("Volume of the infiltrative tumor rim (L)")  # Table 1 + Table S2 'Sim1'
    lv_tumor_bulk <- fixed(log(0.035)); label("Volume of the bulky tumor region (L)")  # Table 1 + Table S2 'Sim1'
    lv_tumor_core <- fixed(log(0.0035)); label("Volume of the tumor core (L)")  # Table 1 + Table S2 'Sim1'
    lv_ventricle <- fixed(log(0.025)); label("Volume of ventricular CSF (L)")  # Table 1 + Table S2 'Sim1'
    lv_cranial_subarachnoid_space <- fixed(log(0.045)); label("Volume of cranial subarachnoid CSF (L)")  # Table 1 + Table S2 'Sim1'
    lv_spinal_subarachnoid_space <- fixed(log(0.08)); label("Volume of spinal subarachnoid CSF (L)")  # Table 1 + Table S2 'Sim1'
    lq_brain <- fixed(log(39)); label("Cerebral blood flow (L/h)")  # Table 1 + Table S2 'Sim1'
    lqcsink <- fixed(log(0.013)); label("Absorption rate of cranial CSF into blood via arachnoid villi (L/h)")  # Table 1 + Table S2 'Sim1'
    lqssink <- fixed(log(0.008)); label("Absorption rate of spinal CSF into blood via arachnoid villi (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_brain_adjacent <- fixed(log(0.0013)); label("Paravascular bulk flow rate, cranial subarachnoid CSF to brain parenchyma 1 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_adjacent_cranial_subarachnoid_space <- fixed(log(0.0016)); label("Paravascular bulk flow rate, brain parenchyma 1 to cranial subarachnoid CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_ventricle_brain_adjacent <- fixed(log(0.0001)); label("Paravascular bulk flow rate, ventricular CSF to brain parenchyma 1 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_adjacent_ventricle <- fixed(log(0.0002)); label("Paravascular bulk flow rate, brain parenchyma 1 to ventricular CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_deep_brain_adjacent <- fixed(log(0.0005)); label("Convective bulk flow rate, brain parenchyma 2 to 1 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_adjacent_brain_deep <- fixed(log(0.0005)); label("Convective bulk flow rate, brain parenchyma 1 to 2 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_deep_tumor_rim <- fixed(log(0.0005)); label("Convective bulk flow rate, brain parenchyma 2 to tumor rim (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_rim_brain_deep <- fixed(log(0.0005)); label("Convective bulk flow rate, tumor rim to brain parenchyma 2 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_brain_deep <- fixed(log(0.0113)); label("Paravascular bulk flow rate, cranial subarachnoid CSF to brain parenchyma 2 (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_brain_deep_cranial_subarachnoid_space <- fixed(log(0.0142)); label("Paravascular bulk flow rate, brain parenchyma 2 to cranial subarachnoid CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_bulk_tumor_rim <- fixed(log(0.0002)); label("Convective bulk flow rate, bulk tumor to tumor rim (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_rim_tumor_bulk <- fixed(log(0.0002)); label("Convective bulk flow rate, tumor rim to bulk tumor (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_tumor_rim <- fixed(log(0.0013)); label("Paravascular bulk flow rate, cranial subarachnoid CSF to tumor rim (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_rim_cranial_subarachnoid_space <- fixed(log(0.0016)); label("Paravascular bulk flow rate, tumor rim to cranial subarachnoid CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_core_tumor_bulk <- fixed(log(0.0002)); label("Convective bulk flow rate, tumor core to bulk tumor (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_bulk_tumor_core <- fixed(log(0.0002)); label("Convective bulk flow rate, bulk tumor to tumor core (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_tumor_bulk <- fixed(log(0.0002)); label("Paravascular bulk flow rate, cranial subarachnoid CSF to bulk tumor (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_bulk_cranial_subarachnoid_space <- fixed(log(0.0003)); label("Paravascular bulk flow rate, bulk tumor to cranial subarachnoid CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_tumor_core <- fixed(log(0.0002)); label("Paravascular bulk flow rate, cranial subarachnoid CSF to tumor core (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_tumor_core_cranial_subarachnoid_space <- fixed(log(0.0002)); label("Paravascular bulk flow rate, tumor core to cranial subarachnoid CSF (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_cranial_subarachnoid_space_ventricle <- fixed(log(0.0013)); label("CSF back-flow rate from the cranial subarachnoid space to the ventricle (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_ventricle_cranial_subarachnoid_space <- fixed(log(0.0126)); label("CSF flow rate from the ventricle to the cranial subarachnoid space (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_spinal_subarachnoid_space_ventricle <- fixed(log(0.0008)); label("CSF back-flow rate from the spinal subarachnoid space to the ventricle (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_ventricle_spinal_subarachnoid_space <- fixed(log(0.0084)); label("CSF flow rate from the ventricle to the spinal subarachnoid space (L/h)")  # Table 1 + Table S2 'Sim1'
    lq_spinal_subarachnoid_space_cranial_subarachnoid_space <- fixed(log(0.0004)); label("CSF flow rate from the spinal to the cranial subarachnoid space (L/h)")  # Table 1 + Table S2 'Sim1'
    q_cranial_subarachnoid_space_spinal_subarachnoid_space <- fixed(0); label("CSF flow rate from the cranial to the spinal subarachnoid space (L/h)")  # Table 1 + Table S2 'Sim1'
    lps_bbb_brain_adjacent <- fixed(log(2.548)); label("Passive permeability clearance at the BBB, brain blood to adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_bbb_brain_deep <- fixed(log(25.48)); label("Passive permeability clearance at the BBB, brain blood to deep brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_bbtb_tumor_rim <- fixed(log(2.0384)); label("Passive permeability clearance at the BBTB, brain blood to tumor rim (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_bbtb_tumor_bulk <- fixed(log(5.096)); label("Passive permeability clearance at the BBTB, brain blood to bulk tumor (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_bbtb_tumor_core <- fixed(log(0.5096)); label("Passive permeability clearance at the BBTB, brain blood to tumor core (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_blood_csf_barrier_ventricle <- fixed(log(0.8408)); label("Passive permeability clearance at the blood-CSF barrier, brain blood to ventricular CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_blood_csf_barrier <- fixed(log(1.7072)); label("Passive permeability clearance at the blood-CSF barrier, brain blood to cranial subarachnoid CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_diffusion_cranial_subarachnoid_space_brain_adjacent <- fixed(log(50.96)); label("Simple diffusion rate between cranial subarachnoid CSF and adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lps_diffusion_ventricle_brain_adjacent <- fixed(log(25.48)); label("Simple diffusion rate between ventricular CSF and adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lpsb1b2 <- fixed(log(0.01)); label("Simple diffusion rate between the adjacent and deep brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lpsb2t1 <- fixed(log(0.01)); label("Simple diffusion rate between the deep brain parenchyma and tumor rim (L/h)")  # Table 2 + Table S2 'Sim1'
    lpst1t2 <- fixed(log(0.01)); label("Simple diffusion rate between tumor rim and bulk tumor (L/h)")  # Table 2 + Table S2 'Sim1'
    lpst2t3 <- fixed(log(0.01)); label("Simple diffusion rate between bulk tumor and tumor core (L/h)")  # Table 2 + Table S2 'Sim1'
    lcleffbbb1 <- fixed(log(0.292)); label("Efflux transporter-mediated clearance at the BBB, brain blood to adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    clupbbb1 <- fixed(0); label("Uptake transporter-mediated influx clearance at the BBB, brain blood to adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lcleffbbb2 <- fixed(log(2.92)); label("Efflux transporter-mediated clearance at the BBB, brain blood to deep brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    clupbbb2 <- fixed(0); label("Uptake transporter-mediated influx clearance at the BBB, brain blood to deep brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lcl_tumor_rim_efflux <- fixed(log(0.0584)); label("Efflux transporter-mediated clearance at the BBTB, brain blood to tumor rim (L/h)")  # Table 2 + Table S2 'Sim1'
    clupt1 <- fixed(0); label("Uptake transporter-mediated influx clearance at the BBB, brain blood to tumor rim (L/h)")  # Table 2 + Table S2 'Sim1'
    lcl_tumor_bulk_efflux <- fixed(log(0.0088)); label("Efflux transporter-mediated clearance at the BBTB, brain blood to bulk tumor (L/h)")  # Table 2 + Table S2 'Sim1'
    clupt2 <- fixed(0); label("Uptake transporter-mediated influx clearance at the BBB, brain blood to bulk tumor (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_tumor_core_efflux <- fixed(0); label("Efflux transporter-mediated clearance at the BBTB, brain blood to tumor core (L/h)")  # Table 2 + Table S2 'Sim1'
    clupt3 <- fixed(0); label("Uptake transporter-mediated influx clearance at the BBB, brain blood to tumor core (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_ventricle_efflux <- fixed(0); label("Efflux transporter-mediated clearance at the blood-CSF barrier, brain blood to ventricular CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_ventricle_uptake <- fixed(0); label("Uptake transporter-mediated clearance at the blood-CSF barrier, brain blood to ventricular CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_cranial_subarachnoid_space_efflux <- fixed(0); label("Efflux transporter-mediated clearance at the blood-CSF barrier, brain blood to cranial subarachnoid CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_cranial_subarachnoid_space_uptake <- fixed(0); label("Uptake transporter-mediated clearance at the blood-CSF barrier, brain blood to cranial subarachnoid CSF (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_brain_adjacent_metabolism <- fixed(0); label("Drug metabolism clearance in the adjacent brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    cl_brain_deep_metabolism <- fixed(0); label("Drug metabolism clearance in the deep brain parenchyma (L/h)")  # Table 2 + Table S2 'Sim1'
    lfu_brain_blood <- fixed(log(0.026)); label("Unbound fraction in brain blood (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_brain_adjacent <- fixed(log(0.006)); label("Unbound fraction in the adjacent brain parenchyma (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_brain_deep <- fixed(log(0.006)); label("Unbound fraction in the deep brain parenchyma (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_tumor_rim <- fixed(log(0.009)); label("Unbound fraction in the tumor rim (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_tumor_bulk <- fixed(log(0.016)); label("Unbound fraction in the bulk tumor (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_tumor_core <- fixed(log(0.016)); label("Unbound fraction in the tumor core (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_ventricle <- fixed(log(0.289)); label("Unbound fraction in ventricular CSF (fraction)")  # Table 2 + Table S2 'Sim1'
    lfu_cranial_subarachnoid_space <- fixed(log(0.289)); label("Unbound fraction in cranial subarachnoid CSF (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_brain_blood <- fixed(log(0.2238)); label("Unionization fraction in brain blood (pH 7.4) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_brain_adjacent <- fixed(log(0.154)); label("Unionization fraction in the adjacent brain parenchyma (pH 7.2) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_brain_deep <- fixed(log(0.154)); label("Unionization fraction in the deep brain parenchyma (pH 7.2) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_tumor_rim <- fixed(log(0.0676)); label("Unionization fraction in the tumor rim (pH 6.8) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_tumor_bulk <- fixed(log(0.035)); label("Unionization fraction in the bulk tumor (pH 6.5) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_tumor_core <- fixed(log(0.0114)); label("Unionization fraction in the tumor core (pH 6.2) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_ventricle <- fixed(log(0.1864)); label("Unionization fraction in ventricular CSF (pH 7.3) (fraction)")  # Table 2 + Table S2 'Sim1'
    lf_unionized_cranial_subarachnoid_space <- fixed(log(0.1864)); label("Unionization fraction in cranial subarachnoid CSF (pH 7.3) (fraction)")  # Table 2 + Table S2 'Sim1'
    lqglyccsf <- fixed(log(0.0065)); label("Absorption rate of cranial CSF via olfactory mucosa and cranial nerve sheaths (L/h)")  # Table 1 + Table S2 'Sim1'
    lqglyscsf <- fixed(log(0.004)); label("Absorption rate of spinal CSF via spinal nerve sheaths (L/h)")  # Table 1 + Table S2 'Sim1'

    # ---------------------------------------------------------------------
    # Interindividual variability. Table S2 assigns the SAME 20% coefficient
    # of variation ("IIV1") to every one of the 85 parameters, so
    # var = log(1 + 0.20^2) = 0.03922071 on the log scale, uncorrelated.
    #
    # The lognormal form is not stated in the paper; it was identified from
    # the app's own output. Table S3 lists five virtual patients that the
    # SpatialCNS-PBPK app generated from Sim1 + IIV1. Across the 355 non-zero
    # parameter draws, log(simulated / typical) is normal (Shapiro-Wilk
    # p = 0.15, skewness 0.12) with SD 0.194 -- against sqrt(log(1 + 0.20^2))
    # = 0.198 -- while the untransformed ratios are clearly right-skewed
    # (Shapiro-Wilk p = 1.6e-8, skewness 0.94). Lognormal at 20% CV therefore
    # reproduces the app; a normal distribution does not.
    #
    # Note that this uniform 20% is the input-file TEMPLATE default rather
    # than an estimated variance -- see the vignette Errata.
    # ---------------------------------------------------------------------

    etalv_brain_vascular ~ 0.03922071
    etalv_brain_adjacent ~ 0.03922071
    etalv_brain_deep ~ 0.03922071
    etalv_tumor_rim ~ 0.03922071
    etalv_tumor_bulk ~ 0.03922071
    etalv_tumor_core ~ 0.03922071
    etalv_ventricle ~ 0.03922071
    etalv_cranial_subarachnoid_space ~ 0.03922071
    etalv_spinal_subarachnoid_space ~ 0.03922071
    etalq_brain ~ 0.03922071
    etalqcsink ~ 0.03922071
    etalqssink ~ 0.03922071
    etalq_cranial_subarachnoid_space_brain_adjacent ~ 0.03922071
    etalq_brain_adjacent_cranial_subarachnoid_space ~ 0.03922071
    etalq_ventricle_brain_adjacent ~ 0.03922071
    etalq_brain_adjacent_ventricle ~ 0.03922071
    etalq_brain_deep_brain_adjacent ~ 0.03922071
    etalq_brain_adjacent_brain_deep ~ 0.03922071
    etalq_brain_deep_tumor_rim ~ 0.03922071
    etalq_tumor_rim_brain_deep ~ 0.03922071
    etalq_cranial_subarachnoid_space_brain_deep ~ 0.03922071
    etalq_brain_deep_cranial_subarachnoid_space ~ 0.03922071
    etalq_tumor_bulk_tumor_rim ~ 0.03922071
    etalq_tumor_rim_tumor_bulk ~ 0.03922071
    etalq_cranial_subarachnoid_space_tumor_rim ~ 0.03922071
    etalq_tumor_rim_cranial_subarachnoid_space ~ 0.03922071
    etalq_tumor_core_tumor_bulk ~ 0.03922071
    etalq_tumor_bulk_tumor_core ~ 0.03922071
    etalq_cranial_subarachnoid_space_tumor_bulk ~ 0.03922071
    etalq_tumor_bulk_cranial_subarachnoid_space ~ 0.03922071
    etalq_cranial_subarachnoid_space_tumor_core ~ 0.03922071
    etalq_tumor_core_cranial_subarachnoid_space ~ 0.03922071
    etalq_cranial_subarachnoid_space_ventricle ~ 0.03922071
    etalq_ventricle_cranial_subarachnoid_space ~ 0.03922071
    etalq_spinal_subarachnoid_space_ventricle ~ 0.03922071
    etalq_ventricle_spinal_subarachnoid_space ~ 0.03922071
    etalq_spinal_subarachnoid_space_cranial_subarachnoid_space ~ 0.03922071
    etalps_bbb_brain_adjacent ~ 0.03922071
    etalps_bbb_brain_deep ~ 0.03922071
    etalps_bbtb_tumor_rim ~ 0.03922071
    etalps_bbtb_tumor_bulk ~ 0.03922071
    etalps_bbtb_tumor_core ~ 0.03922071
    etalps_blood_csf_barrier_ventricle ~ 0.03922071
    etalps_blood_csf_barrier ~ 0.03922071
    etalps_diffusion_cranial_subarachnoid_space_brain_adjacent ~ 0.03922071
    etalps_diffusion_ventricle_brain_adjacent ~ 0.03922071
    etalpsb1b2 ~ 0.03922071
    etalpsb2t1 ~ 0.03922071
    etalpst1t2 ~ 0.03922071
    etalpst2t3 ~ 0.03922071
    etalcleffbbb1 ~ 0.03922071
    etalcleffbbb2 ~ 0.03922071
    etalcl_tumor_rim_efflux ~ 0.03922071
    etalcl_tumor_bulk_efflux ~ 0.03922071
    etalfu_brain_blood ~ 0.03922071
    etalfu_brain_adjacent ~ 0.03922071
    etalfu_brain_deep ~ 0.03922071
    etalfu_tumor_rim ~ 0.03922071
    etalfu_tumor_bulk ~ 0.03922071
    etalfu_tumor_core ~ 0.03922071
    etalfu_ventricle ~ 0.03922071
    etalfu_cranial_subarachnoid_space ~ 0.03922071
    etalf_unionized_brain_blood ~ 0.03922071
    etalf_unionized_brain_adjacent ~ 0.03922071
    etalf_unionized_brain_deep ~ 0.03922071
    etalf_unionized_tumor_rim ~ 0.03922071
    etalf_unionized_tumor_bulk ~ 0.03922071
    etalf_unionized_tumor_core ~ 0.03922071
    etalf_unionized_ventricle ~ 0.03922071
    etalf_unionized_cranial_subarachnoid_space ~ 0.03922071
    etalqglyccsf ~ 0.03922071
    etalqglyscsf ~ 0.03922071

  })

  model({
    # -------------------------------------------------------------------
    # 1. Individual parameter values (lognormal IIV, 20% CV on each).
    # -------------------------------------------------------------------

    Vbb <- exp(lv_brain_vascular + etalv_brain_vascular)
    Vbm1 <- exp(lv_brain_adjacent + etalv_brain_adjacent)
    Vbm2 <- exp(lv_brain_deep + etalv_brain_deep)
    VT1 <- exp(lv_tumor_rim + etalv_tumor_rim)
    VT2 <- exp(lv_tumor_bulk + etalv_tumor_bulk)
    VT3 <- exp(lv_tumor_core + etalv_tumor_core)
    Vvcsf <- exp(lv_ventricle + etalv_ventricle)
    Vccsf <- exp(lv_cranial_subarachnoid_space + etalv_cranial_subarachnoid_space)
    Vscsf <- exp(lv_spinal_subarachnoid_space + etalv_spinal_subarachnoid_space)
    Qbrain <- exp(lq_brain + etalq_brain)
    QCsink <- exp(lqcsink + etalqcsink)
    QSsink <- exp(lqssink + etalqssink)
    QbulkCB1 <- exp(lq_cranial_subarachnoid_space_brain_adjacent + etalq_cranial_subarachnoid_space_brain_adjacent)
    QbulkB1C <- exp(lq_brain_adjacent_cranial_subarachnoid_space + etalq_brain_adjacent_cranial_subarachnoid_space)
    QbulkVB1 <- exp(lq_ventricle_brain_adjacent + etalq_ventricle_brain_adjacent)
    QbulkB1V <- exp(lq_brain_adjacent_ventricle + etalq_brain_adjacent_ventricle)
    QbulkB2B1 <- exp(lq_brain_deep_brain_adjacent + etalq_brain_deep_brain_adjacent)
    QbulkB1B2 <- exp(lq_brain_adjacent_brain_deep + etalq_brain_adjacent_brain_deep)
    QbulkB2T1 <- exp(lq_brain_deep_tumor_rim + etalq_brain_deep_tumor_rim)
    QbulkT1B2 <- exp(lq_tumor_rim_brain_deep + etalq_tumor_rim_brain_deep)
    QbulkCB2 <- exp(lq_cranial_subarachnoid_space_brain_deep + etalq_cranial_subarachnoid_space_brain_deep)
    QbulkB2C <- exp(lq_brain_deep_cranial_subarachnoid_space + etalq_brain_deep_cranial_subarachnoid_space)
    QbulkT2T1 <- exp(lq_tumor_bulk_tumor_rim + etalq_tumor_bulk_tumor_rim)
    QbulkT1T2 <- exp(lq_tumor_rim_tumor_bulk + etalq_tumor_rim_tumor_bulk)
    QbulkCT1 <- exp(lq_cranial_subarachnoid_space_tumor_rim + etalq_cranial_subarachnoid_space_tumor_rim)
    QbulkT1C <- exp(lq_tumor_rim_cranial_subarachnoid_space + etalq_tumor_rim_cranial_subarachnoid_space)
    QbulkT3T2 <- exp(lq_tumor_core_tumor_bulk + etalq_tumor_core_tumor_bulk)
    QbulkT2T3 <- exp(lq_tumor_bulk_tumor_core + etalq_tumor_bulk_tumor_core)
    QbulkCT2 <- exp(lq_cranial_subarachnoid_space_tumor_bulk + etalq_cranial_subarachnoid_space_tumor_bulk)
    QbulkT2C <- exp(lq_tumor_bulk_cranial_subarachnoid_space + etalq_tumor_bulk_cranial_subarachnoid_space)
    QbulkCT3 <- exp(lq_cranial_subarachnoid_space_tumor_core + etalq_cranial_subarachnoid_space_tumor_core)
    QbulkT3C <- exp(lq_tumor_core_cranial_subarachnoid_space + etalq_tumor_core_cranial_subarachnoid_space)
    QSin1r <- exp(lq_cranial_subarachnoid_space_ventricle + etalq_cranial_subarachnoid_space_ventricle)
    QSin1 <- exp(lq_ventricle_cranial_subarachnoid_space + etalq_ventricle_cranial_subarachnoid_space)
    QSin2r <- exp(lq_spinal_subarachnoid_space_ventricle + etalq_spinal_subarachnoid_space_ventricle)
    QSin2 <- exp(lq_ventricle_spinal_subarachnoid_space + etalq_ventricle_spinal_subarachnoid_space)
    QSout <- exp(lq_spinal_subarachnoid_space_cranial_subarachnoid_space + etalq_spinal_subarachnoid_space_cranial_subarachnoid_space)
    PSB1 <- exp(lps_bbb_brain_adjacent + etalps_bbb_brain_adjacent)
    PSB2 <- exp(lps_bbb_brain_deep + etalps_bbb_brain_deep)
    PST1 <- exp(lps_bbtb_tumor_rim + etalps_bbtb_tumor_rim)
    PST2 <- exp(lps_bbtb_tumor_bulk + etalps_bbtb_tumor_bulk)
    PST3 <- exp(lps_bbtb_tumor_core + etalps_bbtb_tumor_core)
    PSV <- exp(lps_blood_csf_barrier_ventricle + etalps_blood_csf_barrier_ventricle)
    PSC <- exp(lps_blood_csf_barrier + etalps_blood_csf_barrier)
    PSE1 <- exp(lps_diffusion_cranial_subarachnoid_space_brain_adjacent + etalps_diffusion_cranial_subarachnoid_space_brain_adjacent)
    PSE2 <- exp(lps_diffusion_ventricle_brain_adjacent + etalps_diffusion_ventricle_brain_adjacent)
    PSB1B2 <- exp(lpsb1b2 + etalpsb1b2)
    PSB2T1 <- exp(lpsb2t1 + etalpsb2t1)
    PST1T2 <- exp(lpst1t2 + etalpst1t2)
    PST2T3 <- exp(lpst2t3 + etalpst2t3)
    CLeffbbb1 <- exp(lcleffbbb1 + etalcleffbbb1)
    CLeffbbb2 <- exp(lcleffbbb2 + etalcleffbbb2)
    CLeffT1 <- exp(lcl_tumor_rim_efflux + etalcl_tumor_rim_efflux)
    CLeffT2 <- exp(lcl_tumor_bulk_efflux + etalcl_tumor_bulk_efflux)
    fu_brain_blood <- exp(lfu_brain_blood + etalfu_brain_blood)
    fu_brain_adjacent <- exp(lfu_brain_adjacent + etalfu_brain_adjacent)
    fu_brain_deep <- exp(lfu_brain_deep + etalfu_brain_deep)
    fu_tumor_rim <- exp(lfu_tumor_rim + etalfu_tumor_rim)
    fu_tumor_bulk <- exp(lfu_tumor_bulk + etalfu_tumor_bulk)
    fu_tumor_core <- exp(lfu_tumor_core + etalfu_tumor_core)
    fu_ventricle <- exp(lfu_ventricle + etalfu_ventricle)
    fu_cranial_subarachnoid_space <- exp(lfu_cranial_subarachnoid_space + etalfu_cranial_subarachnoid_space)
    f_unionized_brain_blood <- exp(lf_unionized_brain_blood + etalf_unionized_brain_blood)
    f_unionized_brain_adjacent <- exp(lf_unionized_brain_adjacent + etalf_unionized_brain_adjacent)
    f_unionized_brain_deep <- exp(lf_unionized_brain_deep + etalf_unionized_brain_deep)
    lamT1 <- exp(lf_unionized_tumor_rim + etalf_unionized_tumor_rim)
    lamT2 <- exp(lf_unionized_tumor_bulk + etalf_unionized_tumor_bulk)
    lamT3 <- exp(lf_unionized_tumor_core + etalf_unionized_tumor_core)
    f_unionized_ventricle <- exp(lf_unionized_ventricle + etalf_unionized_ventricle)
    f_unionized_cranial_subarachnoid_space <- exp(lf_unionized_cranial_subarachnoid_space + etalf_unionized_cranial_subarachnoid_space)
    Qglyccsf <- exp(lqglyccsf + etalqglyccsf)
    Qglyscsf <- exp(lqglyscsf + etalqglyscsf)

    # -------------------------------------------------------------------
    # 2. Input function. The systemic plasma concentration is supplied
    #    exogenously and is NOT depleted by CNS uptake, exactly as
    #    published ("the drug plasma concentration-time profile serving as
    #    the input function of the 9-CNS model").
    # -------------------------------------------------------------------
    Cart <- CP_ABEMACICLIB_UM

    # -------------------------------------------------------------------
    # 3. Local aliases so the ODEs below read exactly as Data S1 prints
    #    them. Each state holds a TOTAL drug concentration; the unbound and
    #    unionized driving concentration on each side of a barrier is
    #    lam<region> * fu<region> * C<region> for passive permeability, and
    #    fu<region> * C<region> for transporter-mediated clearance (which
    #    acts on unbound drug whether ionized or not).
    # -------------------------------------------------------------------
    Cbb   <- brain_vascular
    Cbm1  <- brain_csf_adjacent
    Cbm2  <- brain_deep
    CT1   <- tumor_rim
    CT2   <- tumor_bulk
    CT3   <- tumor_core
    Cvcsf <- brain_csf_ventricular
    Cccsf <- brain_csf_sas_cranial
    Cscsf <- brain_csf_sas_spinal

    # -------------------------------------------------------------------
    # 4. The nine differential equations, Data S1. Each is written as
    #    V * dC/dt = (fluxes) in the source and divided by V here.
    # -------------------------------------------------------------------

    # Brain blood
    d/dt(brain_vascular) <- (
      Qbrain * (Cart - Cbb) +
      PSB1 * (f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1 - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        CLeffbbb1 * fu_brain_adjacent * Cbm1 - clupbbb1 * fu_brain_blood * Cbb +
      PSB2 * (f_unionized_brain_deep * fu_brain_deep * Cbm2 - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        CLeffbbb2 * fu_brain_deep * Cbm2 - clupbbb2 * fu_brain_blood * Cbb +
      PST1 * (lamT1 * fu_tumor_rim * CT1 - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        CLeffT1 * fu_tumor_rim * CT1 - clupt1 * fu_brain_blood * Cbb +
      PST2 * (lamT2 * fu_tumor_bulk * CT2 - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        CLeffT2 * fu_tumor_bulk * CT2 - clupt2 * fu_brain_blood * Cbb +
      PST3 * (lamT3 * fu_tumor_core * CT3 - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        cl_tumor_core_efflux * fu_tumor_core * CT3 - clupt3 * fu_brain_blood * Cbb +
      PSV * (f_unionized_ventricle * fu_ventricle * Cvcsf - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        cl_ventricle_efflux * fu_ventricle * Cvcsf - cl_ventricle_uptake * fu_brain_blood * Cbb +
      PSC * (f_unionized_cranial_subarachnoid_space * fu_cranial_subarachnoid_space * Cccsf - f_unionized_brain_blood * fu_brain_blood * Cbb) +
        cl_cranial_subarachnoid_space_efflux * fu_cranial_subarachnoid_space * Cccsf - cl_cranial_subarachnoid_space_uptake * fu_brain_blood * Cbb +
      QCsink * Cccsf + QSsink * Cscsf
    ) / Vbb

    # Brain parenchyma 1 (brain tissue adjacent to the CSF tract)
    d/dt(brain_csf_adjacent) <- (
      PSB1 * (f_unionized_brain_blood * fu_brain_blood * Cbb - f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1) -
        CLeffbbb1 * fu_brain_adjacent * Cbm1 + clupbbb1 * fu_brain_blood * Cbb +
      PSE1 * (f_unionized_cranial_subarachnoid_space * fu_cranial_subarachnoid_space * Cccsf - f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1) +
        QbulkCB1 * Cccsf - QbulkB1C * fu_brain_adjacent * Cbm1 +
      PSE2 * (f_unionized_ventricle * fu_ventricle * Cvcsf - f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1) +
        QbulkVB1 * Cvcsf - QbulkB1V * fu_brain_adjacent * Cbm1 +
      PSB1B2 * (f_unionized_brain_deep * fu_brain_deep * Cbm2 - f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1) +
        QbulkB2B1 * fu_brain_deep * Cbm2 - QbulkB1B2 * fu_brain_adjacent * Cbm1 -
      cl_brain_adjacent_metabolism * fu_brain_adjacent * Cbm1
    ) / Vbm1

    # Brain parenchyma 2 (deep brain parenchyma)
    d/dt(brain_deep) <- (
      PSB2 * (f_unionized_brain_blood * fu_brain_blood * Cbb - f_unionized_brain_deep * fu_brain_deep * Cbm2) -
        CLeffbbb2 * fu_brain_deep * Cbm2 + clupbbb2 * fu_brain_blood * Cbb +
      PSB1B2 * (f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1 - f_unionized_brain_deep * fu_brain_deep * Cbm2) +
      PSB2T1 * (lamT1 * fu_tumor_rim * CT1 - f_unionized_brain_deep * fu_brain_deep * Cbm2) -
        QbulkB2B1 * fu_brain_deep * Cbm2 + QbulkB1B2 * fu_brain_adjacent * Cbm1 -
        QbulkB2T1 * fu_brain_deep * Cbm2 + QbulkT1B2 * fu_tumor_rim * CT1 +
        QbulkCB2 * Cccsf - QbulkB2C * fu_brain_deep * Cbm2 -
      cl_brain_deep_metabolism * fu_brain_deep * Cbm2
    ) / Vbm2

    # Tumor mass 1 (infiltrative tumor rim)
    d/dt(tumor_rim) <- (
      PST1 * (f_unionized_brain_blood * fu_brain_blood * Cbb - lamT1 * fu_tumor_rim * CT1) -
        CLeffT1 * fu_tumor_rim * CT1 + clupt1 * fu_brain_blood * Cbb +
      PSB2T1 * (f_unionized_brain_deep * fu_brain_deep * Cbm2 - lamT1 * fu_tumor_rim * CT1) +
      PST1T2 * (lamT2 * fu_tumor_bulk * CT2 - lamT1 * fu_tumor_rim * CT1) +
        QbulkB2T1 * fu_brain_deep * Cbm2 - QbulkT1B2 * fu_tumor_rim * CT1 +
        QbulkT2T1 * fu_tumor_bulk * CT2 - QbulkT1T2 * fu_tumor_rim * CT1 +
        QbulkCT1 * Cccsf - QbulkT1C * fu_tumor_rim * CT1
    ) / VT1

    # Tumor mass 2 (bulk tumor)
    d/dt(tumor_bulk) <- (
      PST2 * (f_unionized_brain_blood * fu_brain_blood * Cbb - lamT2 * fu_tumor_bulk * CT2) -
        CLeffT2 * fu_tumor_bulk * CT2 + clupt2 * fu_brain_blood * Cbb +
      PST1T2 * (lamT1 * fu_tumor_rim * CT1 - lamT2 * fu_tumor_bulk * CT2) +
      PST2T3 * (lamT3 * fu_tumor_core * CT3 - lamT2 * fu_tumor_bulk * CT2) +
        QbulkT1T2 * fu_tumor_rim * CT1 - QbulkT2T1 * fu_tumor_bulk * CT2 +
        QbulkT3T2 * fu_tumor_core * CT3 - QbulkT2T3 * fu_tumor_bulk * CT2 +
        QbulkCT2 * Cccsf - QbulkT2C * fu_tumor_bulk * CT2
    ) / VT2

    # Tumor mass 3 (tumor core)
    d/dt(tumor_core) <- (
      PST3 * (f_unionized_brain_blood * fu_brain_blood * Cbb - lamT3 * fu_tumor_core * CT3) -
        cl_tumor_core_efflux * fu_tumor_core * CT3 + clupt3 * fu_brain_blood * Cbb +
      PST2T3 * (lamT2 * fu_tumor_bulk * CT2 - lamT3 * fu_tumor_core * CT3) +
        QbulkT2T3 * fu_tumor_bulk * CT2 - QbulkT3T2 * fu_tumor_core * CT3 +
        QbulkCT3 * Cccsf - QbulkT3C * fu_tumor_core * CT3
    ) / VT3

    # Ventricular CSF
    d/dt(brain_csf_ventricular) <- (
      PSV * (f_unionized_brain_blood * fu_brain_blood * Cbb - f_unionized_ventricle * fu_ventricle * Cvcsf) +
        cl_ventricle_uptake * fu_brain_blood * Cbb - cl_ventricle_efflux * fu_ventricle * Cvcsf +
      PSE2 * (f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1 - f_unionized_ventricle * fu_ventricle * Cvcsf) +
        QbulkB1V * fu_brain_adjacent * Cbm1 - QbulkVB1 * Cvcsf +
        QSin1r * Cccsf - QSin1 * Cvcsf +
        QSin2r * Cscsf - QSin2 * Cvcsf
    ) / Vvcsf

    # Cranial subarachnoid CSF
    d/dt(brain_csf_sas_cranial) <- (
      PSE1 * (f_unionized_brain_adjacent * fu_brain_adjacent * Cbm1 - f_unionized_cranial_subarachnoid_space * fu_cranial_subarachnoid_space * Cccsf) -
      PSC * (f_unionized_cranial_subarachnoid_space * fu_cranial_subarachnoid_space * Cccsf - f_unionized_brain_blood * fu_brain_blood * Cbb) -
        cl_cranial_subarachnoid_space_efflux * fu_cranial_subarachnoid_space * Cccsf + cl_cranial_subarachnoid_space_uptake * fu_brain_blood * Cbb +
        QbulkB1C * fu_brain_adjacent * Cbm1 - QbulkCB1 * Cccsf +
        QbulkB2C * fu_brain_deep * Cbm2 - QbulkCB2 * Cccsf -
        QbulkCT1 * Cccsf + QbulkT1C * fu_tumor_rim * CT1 -
        QbulkCT2 * Cccsf + QbulkT2C * fu_tumor_bulk * CT2 -
        QbulkCT3 * Cccsf + QbulkT3C * fu_tumor_core * CT3 +
        QSin1 * Cvcsf + QSout * Cscsf - q_cranial_subarachnoid_space_spinal_subarachnoid_space * Cccsf -
        QSin1r * Cccsf - QCsink * Cccsf - Qglyccsf * Cccsf
    ) / Vccsf

    # Spinal subarachnoid CSF
    d/dt(brain_csf_sas_spinal) <- (
      QSin2 * Cvcsf + q_cranial_subarachnoid_space_spinal_subarachnoid_space * Cccsf - QSout * Cscsf -
        QSsink * Cscsf - QSin2r * Cscsf - Qglyscsf * Cscsf
    ) / Vscsf

    # -------------------------------------------------------------------
    # 5. Observations. Cbb ... Cscsf above are the nine total-concentration
    #    outputs and carry the paper's own names, so they line up
    #    one-for-one with the panels of Figure 2. The corresponding unbound
    #    concentrations are the app's "(Unbound)" output tabs.
    #
    #    No residual-error model is given: the paper reports no residual
    #    variability and the app is a deterministic simulator whose only
    #    stochastic element is the parameter-level IIV above.
    # -------------------------------------------------------------------
    Cbb_unbound   <- fu_brain_blood * Cbb
    Cbm1_unbound  <- fu_brain_adjacent * Cbm1
    Cbm2_unbound  <- fu_brain_deep * Cbm2
    CT1_unbound   <- fu_tumor_rim * CT1
    CT2_unbound   <- fu_tumor_bulk * CT2
    CT3_unbound   <- fu_tumor_core * CT3
    Cvcsf_unbound <- fu_ventricle * Cvcsf
    Cccsf_unbound <- fu_cranial_subarachnoid_space * Cccsf
  })
}
