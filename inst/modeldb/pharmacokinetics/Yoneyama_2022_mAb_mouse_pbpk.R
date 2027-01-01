Yoneyama_2022_mAb_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (simplified two-pore minimal PBPK). Five-compartment",
    "molecular-size-dependent two-pore biodistribution model for a nonspecific",
    "monoclonal antibody (mAb, 150 kDa) in mice across plasma, bone marrow",
    "interstitial space, spleen interstitial space, lumped other tissue",
    "interstitial space and lymph node, using Sepp et al. lymphatic flows",
    "(5 ODE states, Section 2.2, S1 Text Tables A-B, Fig 3A; Yoneyama 2022",
    "PLoS Comput Biol)."
  )
  reference <- paste(
    "Yoneyama T, Kim MS, Piatkov K, Wang H, Zhu AZX.",
    "Leveraging a physiologically-based quantitative translational modeling",
    "platform for designing B cell maturation antigen-targeting bispecific",
    "T cell engagers for treatment of multiple myeloma.",
    "PLoS Comput Biol. 2022;18(7):e1009715.",
    "doi:10.1371/journal.pcbi.1009715."
  )
  vignette <- "Yoneyama_2022_bcma_tce_platform"

  # Time is hours (matching S1 Text Tables A-B and Fig 3A). Every ODE state
  # holds mAb amount per kg body weight (nmol/kg), so dividing by per-kg
  # volume (L/kg) yields nM. For 150 kDa mAb, 3.8 ug in a 0.028 kg mouse =
  # (3.8 / 150) / 0.028 = 0.9048 nmol/kg.
  paper_specific_parameters <- c(
    "ae_drug",
    "al_a0l_drug",
    "as_a0s_drug",
    "rl_pore",
    "rs_pore",
    "xj_iso",
    "starling_dp",
    "lymph_flow_bone_marrow",
    "lymph_flow_spleen",
    "l_other"
  )

  units <- list(time = "h", dosing = "nmol/kg", concentration = "nM")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "nonspecific monoclonal antibody (150 kDa)",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    bonemarrow = list(
      analyte = "nonspecific monoclonal antibody (150 kDa)",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen = list(
      analyte = "nonspecific monoclonal antibody (150 kDa)",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    other = list(
      analyte = "nonspecific monoclonal antibody (150 kDa)",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    lymph = list(
      analyte = "nonspecific monoclonal antibody (150 kDa)",
      units = "nmol/kg",
      specimen = "lymph",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = "healthy mice (Shah and Betts 2012 nonspecific mAb biodistribution dataset)",
    dose_range = "3.8 ug single IV bolus (Fig 3A)",
    notes = paste(
      "Simplified two-pore minimal PBPK model verified against mouse plasma,",
      "bone marrow and spleen mAb profiles (S1 Text Tables A-B, Fig 3A).",
      "Only systemic plasma CL was estimated (0.000600 L/h/kg, 20.2% RSE);",
      "lymphatic flows follow Sepp et al. (2015), selected by the authors",
      "over Shah and Betts (2012) for superior tissue prediction."
    )
  )

  ini({
    # Systemic plasma clearance (S1 Text Table A: estimated from mouse plasma PK)
    lcl <- log(0.000600); label("Systemic plasma clearance of 150 kDa mAb in mouse (L/h/kg)") # S1 Text Table A: CL = 0.000600 (20.2% RSE)

    # Two-pore parameters for 150 kDa mAb (S1 Text Table A, Eqs S15-S23)
    ae_drug     <- fixed(4.81);    label("Stokes-Einstein radius of 150 kDa mAb (nm)") # S1 Text Table A: ae = 4.81
    reflection_vascular_large_pore_drug  <- fixed(0.18);    label("Large-pore vascular reflection coefficient for 150 kDa mAb (unitless)") # S1 Text Table A: sigvL = 0.18
    reflection_vascular_small_pore_drug  <- fixed(0.998);   label("Small-pore vascular reflection coefficient for 150 kDa mAb (unitless)") # S1 Text Table A: sigvS = 0.998
    al_a0l_drug <- fixed(0.349);   label("Fractional accessible large-pore area for 150 kDa mAb (unitless)") # S1 Text Table A: AL/A0L = 0.349
    as_a0s_drug <- fixed(9.28e-7); label("Fractional accessible small-pore area for 150 kDa mAb (unitless)") # S1 Text Table A: AS/A0S = 9.28E-07
    rl_pore     <- fixed(22.85);   label("Endothelial large-pore radius (nm)") # S1 Text Table A (ref 2): rL = 22.85
    rs_pore     <- fixed(4.44);    label("Endothelial small-pore radius (nm)") # S1 Text Table A (ref 2): rS = 4.44
    f_hydraulic_conductance_large_pore     <- fixed(0.042);   label("Fractional hydraulic conductance of large pores (unitless)") # Table 2 & Section 1 text = 0.042 (S1 Text Table A misprints 0.024; 0.042 + 0.958 = 1)
    f_hydraulic_conductance_small_pore     <- fixed(0.958);   label("Fractional hydraulic conductance of small pores (unitless)") # S1 Text Table A (ref 2): alphaS = 0.958
    xj_iso      <- fixed(0.38);    label("Isogravimetric lymph flow coefficient (unitless)") # S1 Text Table A (ref 2): xj = 0.38
    starling_dp <- fixed(1);       label("Starling net transvascular pressure difference (mmHg)") # S1 Text Table A (ref 2): DeltaP - sigma_a*DeltaPi = 1

    # Mouse physiological volumes and flows (S1 Text Table B; Sepp et al. lymph flows)
    lvc     <- fixed(log(0.0337)); label("Mouse plasma volume per kg body weight (L/kg)") # S1 Text Table B (ref 4): plasma = 0.0337
    v_bone_marrow    <- fixed(0.0188);      label("Mouse bone marrow interstitial volume (L/kg)") # S1 Text Table B: bone marrow IS = 0.0188
    v_spleen    <- fixed(0.000907);    label("Mouse spleen interstitial volume (L/kg)") # S1 Text Table B: spleen IS = 0.000907
    v_other <- fixed(0.156);       label("Mouse other tissue interstitial volume (L/kg)") # S1 Text Table B: other tissue IS = 0.156
    v_lymph_node    <- fixed(0.00404);     label("Mouse lymph node volume (L/kg)") # S1 Text Table B: lymph node = 0.00404
    v_bmv   <- fixed(0.00222);     label("Mouse bone marrow vascular plasma volume (L/kg)") # S1 Text Table B: bone marrow plasma = 0.00222
    v_spv   <- fixed(0.00055);     label("Mouse spleen vascular plasma volume (L/kg)") # S1 Text Table B: spleen plasma = 0.00055
    v_totbm <- fixed(0.101);       label("Mouse total bone marrow volume (L/kg)") # S1 Text Table B: bone marrow total = 0.101
    v_totsp <- fixed(0.00454);     label("Mouse total spleen volume (L/kg)") # S1 Text Table B: spleen total = 0.00454

    q_bone_marrow    <- fixed(0.54);     label("Mouse bone marrow plasma flow rate (L/h/kg)") # S1 Text Table B: bone marrow Q = 0.54
    q_spleen    <- fixed(0.29);     label("Mouse spleen plasma flow rate (L/h/kg)") # S1 Text Table B: spleen Q = 0.29
    q_other <- fixed(12.49);    label("Mouse other tissue plasma flow rate (L/h/kg)") # S1 Text Table B: other tissue Q = 12.49
    lymph_flow_bone_marrow    <- fixed(0.010);    label("Mouse bone marrow lymphatic flow rate, Sepp et al. (L/h/kg)") # S1 Text Table B (ref 3): L_BM = 0.010
    lymph_flow_spleen    <- fixed(0.000024); label("Mouse spleen lymphatic flow rate, Sepp et al. (L/h/kg)") # S1 Text Table B (ref 3): L_SP = 0.000024
    l_other <- fixed(0.0516);   label("Mouse other tissue lymphatic flow rate, Sepp et al. (L/h/kg)") # S1 Text Table B (ref 3): L_Tis = 0.0516
    reflection_lymph   <- fixed(0.2);      label("Lymphatic reflection coefficient across tissues (unitless)") # S1 Text Table B (ref 4): 0.2

    # Residual error (S1 Text Table A)
    propSd <- 0.165; label("Proportional residual error on mouse mAb plasma concentration (fraction)") # S1 Text Table A: Proportional error = 0.165
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    # Two-pore generalized diffusion and convection factors (S1 Text Eqs S11-S18)
    c_tp     <- (8.3144626 * 310.15 / (6 * 3.141592653589793 * 6.02214076e23)) *
                (8 / (starling_dp * 133.322368)) * 1e27
    xpl      <- c_tp * (1 / ae_drug) * al_a0l_drug * (f_hydraulic_conductance_large_pore / (rl_pore * rl_pore))
    xps      <- c_tp * (1 / ae_drug) * as_a0s_drug * (f_hydraulic_conductance_small_pore / (rs_pore * rs_pore))
    pel      <- (f_hydraulic_conductance_large_pore + xj_iso) * (1 - reflection_vascular_large_pore_drug) / xpl
    pes      <- (f_hydraulic_conductance_small_pore - xj_iso) * (1 - reflection_vascular_small_pore_drug) / xps
    psgen    <- (xpl * pel) / (exp(pel) - 1) + (xps * pes) / (exp(pes) - 1)
    jgen     <- 1 - (f_hydraulic_conductance_large_pore + xj_iso) * reflection_vascular_large_pore_drug - (f_hydraulic_conductance_small_pore - xj_iso) * reflection_vascular_small_pore_drug

    l_ln     <- lymph_flow_bone_marrow + lymph_flow_spleen + l_other
    qp_bm    <- (q_bone_marrow    * lymph_flow_bone_marrow    * (psgen + jgen)) / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen + jgen))
    qml_bm   <- ((q_bone_marrow   - lymph_flow_bone_marrow)   * lymph_flow_bone_marrow    * psgen) / ((q_bone_marrow    - lymph_flow_bone_marrow)    + lymph_flow_bone_marrow    * (psgen + jgen))
    qp_sp    <- (q_spleen    * lymph_flow_spleen    * (psgen + jgen)) / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen + jgen))
    qml_sp   <- ((q_spleen   - lymph_flow_spleen)   * lymph_flow_spleen    * psgen) / ((q_spleen    - lymph_flow_spleen)    + lymph_flow_spleen    * (psgen + jgen))
    qp_other <- (q_other * l_other * (psgen + jgen)) / ((q_other - l_other) + l_other * (psgen + jgen))
    qml_oth  <- ((q_other - l_other) * l_other * psgen) / ((q_other - l_other) + l_other * (psgen + jgen))

    c_bl    <- central    / vc
    c_bm    <- bonemarrow / v_bone_marrow
    c_sp    <- spleen     / v_spleen
    c_other <- other      / v_other
    c_ln    <- lymph      / v_lymph_node

    # Simplified two-pore mPBPK ODEs (Fig 1B, S1 Text Fig B)
    d/dt(central)    <- -(cl / vc) * central + l_ln * c_ln -
                        (qp_bm * c_bl - qml_bm * c_bm) -
                        (qp_sp * c_bl - qml_sp * c_sp) -
                        (qp_other * c_bl - qml_oth * c_other)
    d/dt(bonemarrow) <- (qp_bm * c_bl - qml_bm * c_bm) - lymph_flow_bone_marrow * (1 - reflection_lymph) * c_bm
    d/dt(spleen)     <- (qp_sp * c_bl - qml_sp * c_sp) - lymph_flow_spleen * (1 - reflection_lymph) * c_sp
    d/dt(other)      <- (qp_other * c_bl - qml_oth * c_other) - l_other * (1 - reflection_lymph) * c_other
    d/dt(lymph)      <- lymph_flow_bone_marrow * (1 - reflection_lymph) * c_bm + lymph_flow_spleen * (1 - reflection_lymph) * c_sp +
                        l_other * (1 - reflection_lymph) * c_other - l_ln * c_ln

    # Total tissue concentrations (S1 Text Eq S24, Fig 3A)
    Ctot_bm <- (c_bl * v_bmv + c_bm * v_bone_marrow) / v_totbm
    Ctot_sp <- (c_bl * v_spv + c_sp * v_spleen) / v_totsp
    Cc      <- c_bl
    Cc ~ prop(propSd)
  })
}
