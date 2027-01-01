Niederalt_2012_kidney_physiology_rat <- function() {
  description <- paste(
    "PBPK (kidney, physiologically based, Bayer MoBi). Rat counter-current kidney model of the",
    "steady-state sodium and urea cortico-medullary gradient (Niederalt 2012). Sodium and urea are",
    "tracked through 16 tubular-lumen segments (short- and long-loop nephrons) across four",
    "cortico-medullary regions (cortex, outer medulla, inner medulla I and II), the regional",
    "interstitium, and the peritubular / descending- and ascending-vasa-recta plasma, with",
    "active and passive sodium transport, passive urea transport, and osmotically driven water",
    "reabsorption (Eqs 1-15). The deterministic drug-free physiological steady state reproduces",
    "the measured urine sodium, urea and flow and the cortico-medullary gradient (Figs 4-5).",
    "The contrast-media / hydrophilic-drug layer and the Hagen-Poiseuille tubular-pressure /",
    "SNGFR sub-model (Fig 2, Eqs 16-23) of the paper are out of scope; glomerular filtration is",
    "held at the physiological steady-state value GFR0.",
    sep = " "
  )
  reference <- paste(
    "Niederalt C, Wendl T, Kuepfer L, Claassen K, Loosen R, Willmann S, Lippert J, Schultze-Mosgau M,",
    "Winkler J, Burghaus R, Bruendl A, Pfaff S, Mesic-Trbic V, Dickschen K, Schwab M, Thelen K.",
    "Development of a physiologically based computational kidney model to describe the renal",
    "excretion of hydrophilic agents in rats. Front Physiol. 2012;3:494.",
    "doi:10.3389/fphys.2012.00494. PMID 23355822; PMC3553339.",
    sep = " "
  )
  vignette <- "Niederalt_2012_kidney_physiology_rat"
  units <- list(time = "min", dosing = "mmol", concentration = "mmol/L")

  compartmentData <- list(
    na_PTs = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_PTs = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_PTl = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_PTl = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DHLs = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DHLs = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DHLl = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DHLl = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DHL1 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DHL1 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DHL2 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DHL2 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_AHL2 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_AHL2 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_AHL1 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_AHL1 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_AHLl = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_AHLl = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_AHLs = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_AHLs = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DTs = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DTs = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_DTl = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_DTl = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_CDc = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_CDc = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_CDom = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_CDom = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_CD1 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_CD1 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_CD2 = list(analyte = "sodium", units = "mmol/L", specimen = "urine", verified = TRUE),
    ur_CD2 = list(analyte = "urea", units = "mmol/L", specimen = "urine", verified = TRUE),
    na_INc = list(analyte = "sodium", units = "mmol/L", specimen = "tissue", verified = TRUE),
    ur_INc = list(analyte = "urea", units = "mmol/L", specimen = "tissue", verified = TRUE),
    na_INom = list(analyte = "sodium", units = "mmol/L", specimen = "tissue", verified = TRUE),
    ur_INom = list(analyte = "urea", units = "mmol/L", specimen = "tissue", verified = TRUE),
    na_IN1 = list(analyte = "sodium", units = "mmol/L", specimen = "tissue", verified = TRUE),
    ur_IN1 = list(analyte = "urea", units = "mmol/L", specimen = "tissue", verified = TRUE),
    na_IN2 = list(analyte = "sodium", units = "mmol/L", specimen = "tissue", verified = TRUE),
    ur_IN2 = list(analyte = "urea", units = "mmol/L", specimen = "tissue", verified = TRUE),
    na_PER = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_PER = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_DVRom = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_DVRom = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_DVR1 = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_DVR1 = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_DVR2 = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_DVR2 = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_AVR2 = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_AVR2 = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_AVR1 = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_AVR1 = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE),
    na_AVRom = list(analyte = "sodium", units = "mmol/L", specimen = "plasma", verified = TRUE),
    ur_AVRom = list(analyte = "urea", units = "mmol/L", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    disease_state = "Healthy, normal hydration state (free access to water; urine osmolality 800-1600 uosmol/g water)",
    dose_range = "No drug administered; endogenous sodium and urea steady state",
    notes = paste(
      "Physiological parameters assembled from the rat literature (Table 1 compartment volumes,",
      "Table 2 predefined physiology). Fitted/identified parameters (Table 4) were calibrated to",
      "steady-state micropuncture data: cortico-medullary tissue sodium and urea (Atherton 1970,",
      "Fig 4), fractional tubular fluid reabsorption (Landwehr 1968, Fig 5A), urine flow",
      "5.6 uL/min and urine sodium/urea (Atherton 1968, Fig 5B). Rat body outside the kidney is a",
      "two-compartment PK-Sim representation (plasma 2.41 mL, residual ECF 44.6 mL, total plasma",
      "flow 0.02365 L/min); only the kidney physiology is packaged here."
    )
  )

  # Mechanism-specific compartment names: sodium (na_*) and urea (ur_*)
  # concentration states in each nephron / interstitial / vascular segment.
  paper_specific_compartment_pattern <- "^(na|ur)_[A-Za-z0-9]+$"

  # Mechanism-specific parameter names (renal counter-current transport
  # constants); declared here so checkModelConventions() reports them as
  # documented paper-specific names rather than unregistered errors.
  paper_specific_parameters <- c(
    "na_sys",
    "ur_sys",
    "f_plasma_flow_peritubular",
    "flong",
    "Pperitub",
    "PkDVR",
    "PkDVRureaOM",
    "PlAVR",
    "Speritub",
    "RD_om",
    "RD_im1",
    "RD_im2",
    "cellna_other",
    "cellna_im2",
    "hydraulic_conductivity_proximal_tubule",
    "R_DHLom",
    "R_DHLim1",
    "R_DHLim2",
    "hydraulic_conductivity_distal_tubule",
    "R_CDc",
    "R_CDom",
    "R_CDim1",
    "R_CDim2",
    "kpna_AHLim1",
    "kpna_AHLim2",
    "kpUr_PT",
    "kpUr_AHLim2",
    "kpUr_CDim1",
    "kpUr_CDim2",
    "S_DVRom",
    "S_DVRim1",
    "S_DVRim2",
    "V_PTs",
    "V_PTl",
    "V_DHLs",
    "V_DHLl",
    "V_DHL1",
    "V_DHL2",
    "V_AHL2",
    "V_AHL1",
    "V_AHLl",
    "V_AHLs",
    "V_DTs",
    "V_DTl",
    "V_CDc",
    "V_CDom",
    "V_CD1",
    "V_CD2",
    "V_INc",
    "V_INom",
    "V_IN1",
    "V_IN2",
    "V_PER",
    "V_DVRom",
    "V_DVR1",
    "V_DVR2",
    "V_AVR2",
    "V_AVR1",
    "V_AVRom"
  )

  ini({
    # ================================================================
    # ALL parameters are FIXED: deterministic physiological model, no
    # estimation, no IIV, no residual error. Sources: Niederalt 2012
    # Tables 1 (volumes), 2 (predefined physiology) and 4 (identified).
    # Concentrations are in mmol/L (mM); the Table-4 water conductivities
    # are in L^2/(min umol) and are converted to the mM basis in model()
    # by the factor cf = 1000 (umol -> mmol). Water-conductivity and
    # rate-constant values refer to LONG-loop nephrons; the short-loop
    # compartments scale them by sf = N_short/N_long = (1-flong)/flong
    # (Table 4 footnote), applied in model().
    # ================================================================

    # ---- Predefined physiology (Table 2) ----
    na_sys <- fixed(150); label("Systemic plasma sodium concentration (mmol/L)") # Table 2 = 150 mmol/L (Atherton 1970)
    ur_sys <- fixed(6); label("Systemic plasma urea concentration (mmol/L)") # Table 2 = 6 mmol/L (Atherton 1970)
    gfr <- fixed(1.31 / 1000); label("Total glomerular filtration rate at steady state (L/min)") # Table 2 GFR0 = 1.31 mL/min (Davies and Morris 1993)
    q_renal_plasma <- fixed(5.06 / 1000); label("Renal plasma flow (L/min)") # Table 2 RPF = 5.06 mL/min
    f_plasma_flow_peritubular <- fixed(0.85); label("Fraction of post-glomerular plasma flow entering peritubular capillaries (fraction)") # Table 2 fperitub = 85% (Navar 2008)
    flong <- fixed(0.30); label("Fraction of long-loop nephrons (fraction)") # Table 2 = 30% (Jamison 1987)

    # ---- Capillary permeabilities and surfaces (Table 2) ----
    Pperitub <- fixed(120e-5); label("Peritubular-capillary permeability for Na, urea and drug (cm/s)") # Table 2 (same as AVR)
    PkDVR <- fixed(76e-5); label("Descending-vasa-recta permeability for Na, urea and drug (cm/s)") # Table 2 (Pallone 1994)
    PkDVRureaOM <- fixed(360e-5); label("Descending-vasa-recta urea permeability in outer medulla (cm/s)") # Table 2 (Pallone 1994)
    PlAVR <- fixed(120e-5); label("Ascending-vasa-recta permeability for Na, urea and drug (cm/s)") # Table 2 (Pallone 1994)
    Speritub <- fixed(1.36e3); label("Peritubular-capillary surface area (cm^2)") # Table 2 (Crone and Levitt 1984)
    RD_om <- fixed(2.2e-8); label("DVR water conductivity, outer medulla (L^2/(min*umol))") # Table 2 (Pallone 2003; Zimmerhackl 1985)
    RD_im1 <- fixed(2.2e-8); label("DVR water conductivity, inner medulla I (L^2/(min*umol))") # Table 2
    RD_im2 <- fixed(3.8e-9); label("DVR water conductivity, inner medulla II (L^2/(min*umol))") # Table 2

    # ---- Cellular sodium (fixed, for tissue-concentration output; Beck 1988) ----
    cellna_other <- fixed(15); label("Cellular sodium concentration outside inner medulla II (mmol/L)") # text (Beck 1988)
    cellna_im2 <- fixed(25); label("Cellular sodium concentration in inner medulla II (mmol/L)") # text (Beck 1988)

    # ---- Identified water conductivities, LONG loop (Table 4) [L2/(min umol)] ----
    hydraulic_conductivity_proximal_tubule <- fixed(1.2e-7); label("Water conductivity, proximal tubule (L^2/(min*umol))") # Table 4
    R_DHLom <- fixed(2.7e-11); label("Water conductivity, descending Henle limb, outer medulla (L^2/(min*umol))") # Table 4
    R_DHLim1 <- fixed(2.35e-10); label("Water conductivity, descending Henle limb, inner medulla I (L^2/(min*umol))") # Table 4
    R_DHLim2 <- fixed(1.0e-12); label("Water conductivity, descending Henle limb, inner medulla II (L^2/(min*umol))") # Table 4
    hydraulic_conductivity_distal_tubule <- fixed(6.77e-8); label("Water conductivity, distal tubule (L^2/(min*umol))") # Table 4
    R_CDc <- fixed(7.406e-9); label("Water conductivity, collecting duct, cortex (L^2/(min*umol))") # Table 4
    R_CDom <- fixed(5.078e-9); label("Water conductivity, collecting duct, outer medulla (L^2/(min*umol))") # Table 4
    R_CDim1 <- fixed(1.164e-9); label("Water conductivity, collecting duct, inner medulla I (L^2/(min*umol))") # Table 4
    R_CDim2 <- fixed(4.443e-11); label("Water conductivity, collecting duct, inner medulla II (L^2/(min*umol))") # Table 4

    # ---- Identified sodium transport rate constants, LONG loop (Table 4) [L/min] ----
    cl_active_sodium_proximal_tubule <- fixed(2.48e-4); label("Active sodium transport rate constant, proximal tubule (L/min)") # Table 4
    cl_active_sodium_henle_ascending_outer_medulla <- fixed(7.87e-4); label("Active sodium transport rate constant, ascending Henle limb, outer medulla (L/min)") # Table 4
    cl_active_sodium_distal_tubule <- fixed(5.11e-4); label("Active sodium transport rate constant, distal tubule (L/min)") # Table 4
    kpna_AHLim1 <- fixed(2.5e-3); label("Passive sodium diffusion rate constant, ascending Henle limb, inner medulla I (L/min)") # Table 4
    kpna_AHLim2 <- fixed(2.5e-3); label("Passive sodium diffusion rate constant, ascending Henle limb, inner medulla II (L/min)") # Table 4

    # ---- Identified urea diffusion rate constants, LONG loop (Table 4) [L/min] ----
    kpUr_PT <- fixed(8.2e-9); label("Passive urea diffusion rate constant, proximal tubule (L/min)") # Table 4 (very small; insensitive)
    kpUr_AHLim2 <- fixed(4.89e-6); label("Passive urea diffusion rate constant, ascending Henle limb, inner medulla II (L/min)") # Table 4
    kpUr_CDim1 <- fixed(1.39e-6); label("Passive urea diffusion rate constant, collecting duct, inner medulla I (L/min)") # Table 4
    kpUr_CDim2 <- fixed(4.45e-5); label("Passive urea diffusion rate constant, collecting duct, inner medulla II (L/min)") # Table 4

    # ---- Identified DVR surface areas (Table 4) [cm2] ----
    S_DVRom <- fixed(1.0e-3); label("Descending-vasa-recta surface area, outer medulla (cm^2)") # Table 4
    S_DVRim1 <- fixed(1.0e-4); label("Descending-vasa-recta surface area, inner medulla I (cm^2)") # Table 4
    S_DVRim2 <- fixed(1.0e-4); label("Descending-vasa-recta surface area, inner medulla II (cm^2)") # Table 4

    # ---- Compartment volumes (Table 1) [L] (set relaxation timescale only) ----
    V_PTs <- fixed(0.172 / 1000); label("Compartment volume, proximal tubule, short loop (cortex) (L)") # Table 1 = 0.172 mL
    V_PTl <- fixed(0.0737 / 1000); label("Compartment volume, proximal tubule, long loop (cortex) (L)") # Table 1 = 0.0737 mL
    V_DHLs <- fixed(0.0787 / 1000); label("Compartment volume, descending Henle limb, short loop (outer medulla) (L)") # Table 1 = 0.0787 mL
    V_DHLl <- fixed(0.0337 / 1000); label("Compartment volume, descending Henle limb, long loop (outer medulla) (L)") # Table 1 = 0.0337 mL
    V_DHL1 <- fixed(0.00553 / 1000); label("Compartment volume, descending Henle limb, long loop (inner medulla I) (L)") # Table 1 = 0.00553 mL
    V_DHL2 <- fixed(0.0038 / 1000); label("Compartment volume, descending Henle limb, long loop (inner medulla II) (L)") # Table 1 = 0.0038 mL
    V_AHL2 <- fixed(0.0038 / 1000); label("Compartment volume, ascending Henle limb, long loop (inner medulla II) (L)") # Table 1 = 0.0038 mL
    V_AHL1 <- fixed(0.00553 / 1000); label("Compartment volume, ascending Henle limb, long loop (inner medulla I) (L)") # Table 1 = 0.00553 mL
    V_AHLl <- fixed(0.0168 / 1000); label("Compartment volume, ascending Henle limb, long loop (outer medulla) (L)") # Table 1 = 0.0168 mL
    V_AHLs <- fixed(0.0392 / 1000); label("Compartment volume, ascending Henle limb, short loop (outer medulla) (L)") # Table 1 = 0.0392 mL
    V_DTs <- fixed(0.0383 / 1000); label("Compartment volume, distal tubule, short loop (cortex) (L)") # Table 1 = 0.0383 mL
    V_DTl <- fixed(0.0164 / 1000); label("Compartment volume, distal tubule, long loop (cortex) (L)") # Table 1 = 0.0164 mL
    V_CDc <- fixed(0.0548 / 1000); label("Compartment volume, collecting duct (cortex) (L)") # Table 1 = 0.0548 mL
    V_CDom <- fixed(0.0488 / 1000); label("Compartment volume, collecting duct (outer medulla) (L)") # Table 1 = 0.0488 mL
    V_CD1 <- fixed(0.00213 / 1000); label("Compartment volume, collecting duct (inner medulla I) (L)") # Table 1 = 0.00213 mL
    V_CD2 <- fixed(0.0016 / 1000); label("Compartment volume, collecting duct (inner medulla II) (L)") # Table 1 = 0.0016 mL
    V_INc <- fixed(0.0664 / 1000); label("Compartment volume, interstitium (cortex) (L)") # Table 1 = 0.0664 mL
    V_INom <- fixed(0.0392 / 1000); label("Compartment volume, interstitium (outer medulla) (L)") # Table 1 = 0.0392 mL
    V_IN1 <- fixed(0.00467 / 1000); label("Compartment volume, interstitium (inner medulla I) (L)") # Table 1 = 0.00467 mL
    V_IN2 <- fixed(0.0076 / 1000); label("Compartment volume, interstitium (inner medulla II) (L)") # Table 1 = 0.0076 mL
    V_PER <- fixed(0.206 / 1000); label("Compartment volume, peritubular capillary plasma (cortex) (L)") # Table 1 = 0.206 mL
    V_DVRom <- fixed(0.0442 / 1000); label("Compartment volume, descending vasa recta plasma (outer medulla) (L)") # Table 1 = 0.0442 mL
    V_DVR1 <- fixed(0.00318 / 1000); label("Compartment volume, descending vasa recta plasma (inner medulla I) (L)") # Table 1 = 0.00318 mL
    V_DVR2 <- fixed(0.00287 / 1000); label("Compartment volume, descending vasa recta plasma (inner medulla II) (L)") # Table 1 = 0.00287 mL
    V_AVR2 <- fixed(0.00287 / 1000); label("Compartment volume, ascending vasa recta plasma (inner medulla II) (L)") # Table 1 = 0.00287 mL
    V_AVR1 <- fixed(0.00318 / 1000); label("Compartment volume, ascending vasa recta plasma (inner medulla I) (L)") # Table 1 = 0.00318 mL
    V_AVRom <- fixed(0.0442 / 1000); label("Compartment volume, ascending vasa recta plasma (outer medulla) (L)") # Table 1 = 0.0442 mL
  })

  model({
    # ---- derived constants ----
    cf <- 1000 # umol -> mmol: puts Table-4 L2/(min umol) conductivities on the mM concentration basis
    sf <- (1 - flong) / flong # short/long nephron-number ratio; scales long-loop values to short-loop compartments (Table 4 footnote)

    # plasma flows (Eqs 9, 10; vasa recta receives the non-peritubular fraction)
    GFR_s <- (1 - flong) * gfr
    GFR_l <- flong * gfr
    postglom <- q_renal_plasma - gfr
    uin_per <- f_plasma_flow_peritubular * postglom
    uin_DVRom <- (1 - f_plasma_flow_peritubular) * postglom

    # short-loop water conductivities and rate constants = long-loop * sf
    R_PTs <- hydraulic_conductivity_proximal_tubule * sf
    R_PTl <- hydraulic_conductivity_proximal_tubule
    R_DHLs <- R_DHLom * sf
    R_DHLl <- R_DHLom
    R_DHL1 <- R_DHLim1
    R_DHL2 <- R_DHLim2
    R_DTs <- hydraulic_conductivity_distal_tubule * sf
    R_DTl <- hydraulic_conductivity_distal_tubule
    R_CD1 <- R_CDim1
    R_CD2 <- R_CDim2
    ka_PTs <- cl_active_sodium_proximal_tubule * sf
    ka_PTl <- cl_active_sodium_proximal_tubule
    ka_AHLs <- cl_active_sodium_henle_ascending_outer_medulla * sf
    ka_AHLl <- cl_active_sodium_henle_ascending_outer_medulla
    ka_DTs <- cl_active_sodium_distal_tubule * sf
    ka_DTl <- cl_active_sodium_distal_tubule
    kpna_AHL1 <- kpna_AHLim1
    kpna_AHL2 <- kpna_AHLim2
    kpUr_PTs <- kpUr_PT * sf
    kpUr_PTl <- kpUr_PT
    kpUr_AHL2 <- kpUr_AHLim2
    kpUr_CD1 <- kpUr_CDim1
    kpUr_CD2 <- kpUr_CDim2
    RD_1 <- RD_im1
    RD_2 <- RD_im2

    # permeability-surface products [L/min]: P[cm/s]*S[cm2]*0.06 (cm3/s -> L/min)
    PS_per <- Pperitub * Speritub * 0.06
    PS_DVRom <- PkDVR * S_DVRom * 0.06
    PS_DVRom_ur <- PkDVRureaOM * S_DVRom * 0.06 # outer-medulla DVR is more urea-permeable
    PS_DVR1 <- PkDVR * S_DVRim1 * 0.06
    PS_DVR2 <- PkDVR * S_DVRim2 * 0.06
    PS_AVRom <- PlAVR * 2 * S_DVRom * 0.06 # S_AVR = 2 * S_DVR (AVR/DVR number ratio ~2)
    PS_AVR1 <- PlAVR * 2 * S_DVRim1 * 0.06
    PS_AVR2 <- PlAVR * 2 * S_DVRim2 * 0.06

    # osmolalities (mM): 2*Na (Na + accompanying anion) + urea
    osm_PTs <- 2 * na_PTs + ur_PTs
    osm_PTl <- 2 * na_PTl + ur_PTl
    osm_DHLs <- 2 * na_DHLs + ur_DHLs
    osm_DHLl <- 2 * na_DHLl + ur_DHLl
    osm_DHL1 <- 2 * na_DHL1 + ur_DHL1
    osm_DHL2 <- 2 * na_DHL2 + ur_DHL2
    osm_DTs <- 2 * na_DTs + ur_DTs
    osm_DTl <- 2 * na_DTl + ur_DTl
    osm_CDc <- 2 * na_CDc + ur_CDc
    osm_CDom <- 2 * na_CDom + ur_CDom
    osm_CD1 <- 2 * na_CD1 + ur_CD1
    osm_CD2 <- 2 * na_CD2 + ur_CD2
    osm_INc <- 2 * na_INc + ur_INc
    osm_INom <- 2 * na_INom + ur_INom
    osm_IN1 <- 2 * na_IN1 + ur_IN1
    osm_IN2 <- 2 * na_IN2 + ur_IN2
    osm_DVRom <- 2 * na_DVRom + ur_DVRom
    osm_DVR1 <- 2 * na_DVR1 + ur_DVR1
    osm_DVR2 <- 2 * na_DVR2 + ur_DVR2

    # tubular flows + osmotic water reabsorption (Eqs 2-4); qreabs restricted to [0, qin]
    qin_PTs <- GFR_s
    qr_PTs <- min(qin_PTs, max(0, cf * R_PTs * (osm_INc - osm_PTs)))
    qout_PTs <- qin_PTs - qr_PTs
    qin_DHLs <- qout_PTs
    qr_DHLs <- min(qin_DHLs, max(0, cf * R_DHLs * (osm_INom - osm_DHLs)))
    qout_DHLs <- qin_DHLs - qr_DHLs
    qin_AHLs <- qout_DHLs
    qout_AHLs <- qin_AHLs
    qin_DTs <- qout_AHLs
    qr_DTs <- min(qin_DTs, max(0, cf * R_DTs * (osm_INc - osm_DTs)))
    qout_DTs <- qin_DTs - qr_DTs

    qin_PTl <- GFR_l
    qr_PTl <- min(qin_PTl, max(0, cf * R_PTl * (osm_INc - osm_PTl)))
    qout_PTl <- qin_PTl - qr_PTl
    qin_DHLl <- qout_PTl
    qr_DHLl <- min(qin_DHLl, max(0, cf * R_DHLl * (osm_INom - osm_DHLl)))
    qout_DHLl <- qin_DHLl - qr_DHLl
    qin_DHL1 <- qout_DHLl
    qr_DHL1 <- min(qin_DHL1, max(0, cf * R_DHL1 * (osm_IN1 - osm_DHL1)))
    qout_DHL1 <- qin_DHL1 - qr_DHL1
    qin_DHL2 <- qout_DHL1
    qr_DHL2 <- min(qin_DHL2, max(0, cf * R_DHL2 * (osm_IN2 - osm_DHL2)))
    qout_DHL2 <- qin_DHL2 - qr_DHL2
    qin_AHL2 <- qout_DHL2
    qout_AHL2 <- qin_AHL2
    qin_AHL1 <- qout_AHL2
    qout_AHL1 <- qin_AHL1
    qin_AHLl <- qout_AHL1
    qout_AHLl <- qin_AHLl
    qin_DTl <- qout_AHLl
    qr_DTl <- min(qin_DTl, max(0, cf * R_DTl * (osm_INc - osm_DTl)))
    qout_DTl <- qin_DTl - qr_DTl

    qin_CDc <- qout_DTs + qout_DTl
    qr_CDc <- min(qin_CDc, max(0, cf * R_CDc * (osm_INc - osm_CDc)))
    qout_CDc <- qin_CDc - qr_CDc
    qin_CDom <- qout_CDc
    qr_CDom <- min(qin_CDom, max(0, cf * R_CDom * (osm_INom - osm_CDom)))
    qout_CDom <- qin_CDom - qr_CDom
    qin_CD1 <- qout_CDom
    qr_CD1 <- min(qin_CD1, max(0, cf * R_CD1 * (osm_IN1 - osm_CD1)))
    qout_CD1 <- qin_CD1 - qr_CD1
    qin_CD2 <- qout_CD1
    qr_CD2 <- min(qin_CD2, max(0, cf * R_CD2 * (osm_IN2 - osm_CD2)))
    qout_CD2 <- qin_CD2 - qr_CD2 # urine flow (L/min)

    # per-region tubular water-reabsorption sums
    sqr_c <- qr_PTs + qr_PTl + qr_DTs + qr_DTl + qr_CDc
    sqr_o <- qr_DHLs + qr_DHLl + qr_CDom
    sqr_1 <- qr_DHL1 + qr_CD1
    sqr_2 <- qr_DHL2 + qr_CD2

    # descending-vasa-recta flows (Eqs 11-13); ureabs restricted to [0, uin]
    ureabs_om <- min(uin_DVRom, max(0, cf * RD_om * (osm_INom - osm_DVRom)))
    uout_DVRom <- uin_DVRom - ureabs_om
    uin_DVR1 <- uout_DVRom
    ureabs_1 <- min(uin_DVR1, max(0, cf * RD_1 * (osm_IN1 - osm_DVR1)))
    uout_DVR1 <- uin_DVR1 - ureabs_1
    uin_DVR2 <- uout_DVR1
    ureabs_2 <- min(uin_DVR2, max(0, cf * RD_2 * (osm_IN2 - osm_DVR2)))
    uout_DVR2 <- uin_DVR2 - ureabs_2

    # ascending-vasa-recta flows (Eqs 14-15): takes up DVR and tubular reabsorbate
    uin_AVR2 <- uout_DVR2
    uout_AVR2 <- uin_AVR2 + ureabs_2 + sqr_2
    uin_AVR1 <- uout_AVR2
    uout_AVR1 <- uin_AVR1 + ureabs_1 + sqr_1
    uin_AVRom <- uout_AVR1
    uout_AVRom <- uin_AVRom + ureabs_om + sqr_o
    uout_per <- uin_per + sqr_c

    # ===================== ODE system (Eqs 1, 5-8, 11, 14) =====================
    # tubule inflow concentration = upstream segment; proximal tubule inflow =
    # glomerular filtrate = systemic plasma (freely filtered).
    # --- short-loop tubules ---
    d/dt(na_PTs) <- (qin_PTs * na_sys - qout_PTs * na_PTs - ka_PTs * na_PTs) / V_PTs
    d/dt(ur_PTs) <- (qin_PTs * ur_sys - qout_PTs * ur_PTs - kpUr_PTs * (ur_PTs - ur_INc)) / V_PTs
    d/dt(na_DHLs) <- (qin_DHLs * na_PTs - qout_DHLs * na_DHLs) / V_DHLs
    d/dt(ur_DHLs) <- (qin_DHLs * ur_PTs - qout_DHLs * ur_DHLs) / V_DHLs
    d/dt(na_AHLs) <- (qin_AHLs * na_DHLs - qout_AHLs * na_AHLs - ka_AHLs * na_AHLs) / V_AHLs
    d/dt(ur_AHLs) <- (qin_AHLs * ur_DHLs - qout_AHLs * ur_AHLs) / V_AHLs
    d/dt(na_DTs) <- (qin_DTs * na_AHLs - qout_DTs * na_DTs - ka_DTs * na_DTs) / V_DTs
    d/dt(ur_DTs) <- (qin_DTs * ur_AHLs - qout_DTs * ur_DTs) / V_DTs

    # --- long-loop tubules ---
    d/dt(na_PTl) <- (qin_PTl * na_sys - qout_PTl * na_PTl - ka_PTl * na_PTl) / V_PTl
    d/dt(ur_PTl) <- (qin_PTl * ur_sys - qout_PTl * ur_PTl - kpUr_PTl * (ur_PTl - ur_INc)) / V_PTl
    d/dt(na_DHLl) <- (qin_DHLl * na_PTl - qout_DHLl * na_DHLl) / V_DHLl
    d/dt(ur_DHLl) <- (qin_DHLl * ur_PTl - qout_DHLl * ur_DHLl) / V_DHLl
    d/dt(na_DHL1) <- (qin_DHL1 * na_DHLl - qout_DHL1 * na_DHL1) / V_DHL1
    d/dt(ur_DHL1) <- (qin_DHL1 * ur_DHLl - qout_DHL1 * ur_DHL1) / V_DHL1
    d/dt(na_DHL2) <- (qin_DHL2 * na_DHL1 - qout_DHL2 * na_DHL2) / V_DHL2
    d/dt(ur_DHL2) <- (qin_DHL2 * ur_DHL1 - qout_DHL2 * ur_DHL2) / V_DHL2
    d/dt(na_AHL2) <- (qin_AHL2 * na_DHL2 - qout_AHL2 * na_AHL2 - kpna_AHL2 * (na_AHL2 - na_IN2)) / V_AHL2
    d/dt(ur_AHL2) <- (qin_AHL2 * ur_DHL2 - qout_AHL2 * ur_AHL2 - kpUr_AHL2 * (ur_AHL2 - ur_IN2)) / V_AHL2
    d/dt(na_AHL1) <- (qin_AHL1 * na_AHL2 - qout_AHL1 * na_AHL1 - kpna_AHL1 * (na_AHL1 - na_IN1)) / V_AHL1
    d/dt(ur_AHL1) <- (qin_AHL1 * ur_AHL2 - qout_AHL1 * ur_AHL1) / V_AHL1
    d/dt(na_AHLl) <- (qin_AHLl * na_AHL1 - qout_AHLl * na_AHLl - ka_AHLl * na_AHLl) / V_AHLl
    d/dt(ur_AHLl) <- (qin_AHLl * ur_AHL1 - qout_AHLl * ur_AHLl) / V_AHLl
    d/dt(na_DTl) <- (qin_DTl * na_AHLl - qout_DTl * na_DTl - ka_DTl * na_DTl) / V_DTl
    d/dt(ur_DTl) <- (qin_DTl * ur_AHLl - qout_DTl * ur_DTl) / V_DTl

    # --- collecting duct (short and long loops merge at the cortical CD) ---
    d/dt(na_CDc) <- (qout_DTs * na_DTs + qout_DTl * na_DTl - qout_CDc * na_CDc) / V_CDc
    d/dt(ur_CDc) <- (qout_DTs * ur_DTs + qout_DTl * ur_DTl - qout_CDc * ur_CDc) / V_CDc
    d/dt(na_CDom) <- (qin_CDom * na_CDc - qout_CDom * na_CDom) / V_CDom
    d/dt(ur_CDom) <- (qin_CDom * ur_CDc - qout_CDom * ur_CDom) / V_CDom
    d/dt(na_CD1) <- (qin_CD1 * na_CDom - qout_CD1 * na_CD1) / V_CD1
    d/dt(ur_CD1) <- (qin_CD1 * ur_CDom - qout_CD1 * ur_CD1 - kpUr_CD1 * (ur_CD1 - ur_IN1)) / V_CD1
    d/dt(na_CD2) <- (qin_CD2 * na_CD1 - qout_CD2 * na_CD2) / V_CD2
    d/dt(ur_CD2) <- (qin_CD2 * ur_CD1 - qout_CD2 * ur_CD2 - kpUr_CD2 * (ur_CD2 - ur_IN2)) / V_CD2

    # --- interstitium (Eqs 6-7): active + passive solute in, water-reabsorption and plasma exchange out ---
    d/dt(na_INc) <- (ka_PTs * na_PTs + ka_PTl * na_PTl + ka_DTs * na_DTs + ka_DTl * na_DTl - sqr_c * na_INc - PS_per * (na_INc - na_PER)) / V_INc
    d/dt(ur_INc) <- (kpUr_PTs * (ur_PTs - ur_INc) + kpUr_PTl * (ur_PTl - ur_INc) - sqr_c * ur_INc - PS_per * (ur_INc - ur_PER)) / V_INc
    d/dt(na_INom) <- (ka_AHLs * na_AHLs + ka_AHLl * na_AHLl - sqr_o * na_INom - PS_DVRom * (na_INom - na_DVRom) - PS_AVRom * (na_INom - na_AVRom)) / V_INom
    d/dt(ur_INom) <- (-sqr_o * ur_INom - PS_DVRom_ur * (ur_INom - ur_DVRom) - PS_AVRom * (ur_INom - ur_AVRom)) / V_INom
    d/dt(na_IN1) <- (kpna_AHL1 * (na_AHL1 - na_IN1) - sqr_1 * na_IN1 - PS_DVR1 * (na_IN1 - na_DVR1) - PS_AVR1 * (na_IN1 - na_AVR1)) / V_IN1
    d/dt(ur_IN1) <- (kpUr_CD1 * (ur_CD1 - ur_IN1) - sqr_1 * ur_IN1 - PS_DVR1 * (ur_IN1 - ur_DVR1) - PS_AVR1 * (ur_IN1 - ur_AVR1)) / V_IN1
    d/dt(na_IN2) <- (kpna_AHL2 * (na_AHL2 - na_IN2) - sqr_2 * na_IN2 - PS_DVR2 * (na_IN2 - na_DVR2) - PS_AVR2 * (na_IN2 - na_AVR2)) / V_IN2
    d/dt(ur_IN2) <- (kpUr_AHL2 * (ur_AHL2 - ur_IN2) + kpUr_CD2 * (ur_CD2 - ur_IN2) - sqr_2 * ur_IN2 - PS_DVR2 * (ur_IN2 - ur_DVR2) - PS_AVR2 * (ur_IN2 - ur_AVR2)) / V_IN2

    # --- peritubular plasma (Eq 8) ---
    d/dt(na_PER) <- (uin_per * na_sys - uout_per * na_PER + sqr_c * na_INc + PS_per * (na_INc - na_PER)) / V_PER
    d/dt(ur_PER) <- (uin_per * ur_sys - uout_per * ur_PER + sqr_c * ur_INc + PS_per * (ur_INc - ur_PER)) / V_PER

    # --- descending vasa recta (Eq 11) ---
    d/dt(na_DVRom) <- (uin_DVRom * na_sys - uout_DVRom * na_DVRom + PS_DVRom * (na_INom - na_DVRom)) / V_DVRom
    d/dt(ur_DVRom) <- (uin_DVRom * ur_sys - uout_DVRom * ur_DVRom + PS_DVRom_ur * (ur_INom - ur_DVRom)) / V_DVRom
    d/dt(na_DVR1) <- (uin_DVR1 * na_DVRom - uout_DVR1 * na_DVR1 + PS_DVR1 * (na_IN1 - na_DVR1)) / V_DVR1
    d/dt(ur_DVR1) <- (uin_DVR1 * ur_DVRom - uout_DVR1 * ur_DVR1 + PS_DVR1 * (ur_IN1 - ur_DVR1)) / V_DVR1
    d/dt(na_DVR2) <- (uin_DVR2 * na_DVR1 - uout_DVR2 * na_DVR2 + PS_DVR2 * (na_IN2 - na_DVR2)) / V_DVR2
    d/dt(ur_DVR2) <- (uin_DVR2 * ur_DVR1 - uout_DVR2 * ur_DVR2 + PS_DVR2 * (ur_IN2 - ur_DVR2)) / V_DVR2

    # --- ascending vasa recta (Eq 14): fed by the turnaround of the DVR ---
    d/dt(na_AVR2) <- (uin_AVR2 * na_DVR2 - uout_AVR2 * na_AVR2 + sqr_2 * na_IN2 + PS_AVR2 * (na_IN2 - na_AVR2)) / V_AVR2
    d/dt(ur_AVR2) <- (uin_AVR2 * ur_DVR2 - uout_AVR2 * ur_AVR2 + sqr_2 * ur_IN2 + PS_AVR2 * (ur_IN2 - ur_AVR2)) / V_AVR2
    d/dt(na_AVR1) <- (uin_AVR1 * na_AVR2 - uout_AVR1 * na_AVR1 + sqr_1 * na_IN1 + PS_AVR1 * (na_IN1 - na_AVR1)) / V_AVR1
    d/dt(ur_AVR1) <- (uin_AVR1 * ur_AVR2 - uout_AVR1 * ur_AVR1 + sqr_1 * ur_IN1 + PS_AVR1 * (ur_IN1 - ur_AVR1)) / V_AVR1
    d/dt(na_AVRom) <- (uin_AVRom * na_AVR1 - uout_AVRom * na_AVRom + sqr_o * na_INom + PS_AVRom * (na_INom - na_AVRom)) / V_AVRom
    d/dt(ur_AVRom) <- (uin_AVRom * ur_AVR1 - uout_AVRom * ur_AVRom + sqr_o * ur_INom + PS_AVRom * (ur_INom - ur_AVRom)) / V_AVRom

    # Initial conditions seed a cortico-medullary gradient. A counter-current
    # multiplier has no stable attractor at the flat iso-osmotic state, so a
    # uniform (systemic) start diverges numerically; these region-wise seeds let
    # the solver relax to the physiological steady state (Na mmol/L, urea mmol/L).
    na_PTs(0) <- 150
    ur_PTs(0) <- 6
    na_PTl(0) <- 150
    ur_PTl(0) <- 6
    na_DHLs(0) <- 180
    ur_DHLs(0) <- 60
    na_DHLl(0) <- 180
    ur_DHLl(0) <- 60
    na_DHL1(0) <- 180
    ur_DHL1(0) <- 250
    na_DHL2(0) <- 160
    ur_DHL2(0) <- 500
    na_AHL2(0) <- 160
    ur_AHL2(0) <- 500
    na_AHL1(0) <- 180
    ur_AHL1(0) <- 250
    na_AHLl(0) <- 180
    ur_AHLl(0) <- 60
    na_AHLs(0) <- 180
    ur_AHLs(0) <- 60
    na_DTs(0) <- 150
    ur_DTs(0) <- 6
    na_DTl(0) <- 150
    ur_DTl(0) <- 6
    na_CDc(0) <- 150
    ur_CDc(0) <- 6
    na_CDom(0) <- 180
    ur_CDom(0) <- 60
    na_CD1(0) <- 180
    ur_CD1(0) <- 250
    na_CD2(0) <- 160
    ur_CD2(0) <- 500
    na_INc(0) <- 150
    ur_INc(0) <- 6
    na_INom(0) <- 180
    ur_INom(0) <- 60
    na_IN1(0) <- 180
    ur_IN1(0) <- 250
    na_IN2(0) <- 160
    ur_IN2(0) <- 500
    na_PER(0) <- 150
    ur_PER(0) <- 6
    na_DVRom(0) <- 180
    ur_DVRom(0) <- 60
    na_DVR1(0) <- 180
    ur_DVR1(0) <- 250
    na_DVR2(0) <- 160
    ur_DVR2(0) <- 500
    na_AVR2(0) <- 160
    ur_AVR2(0) <- 500
    na_AVR1(0) <- 180
    ur_AVR1(0) <- 250
    na_AVRom(0) <- 180
    ur_AVRom(0) <- 60

    # ---- derived observable outputs (steady-state readouts) ----
    urine_na <- na_CD2 # urine sodium concentration (mmol/L); Fig 5B
    urine_urea <- ur_CD2 # urine urea concentration (mmol/L); Fig 5B
    urine_flow <- qout_CD2 * 1e6 # urine flow (uL/min); Fig 5B / text (5.6 uL/min)

    # fractional tubular fluid reabsorption, % of filtered load GFR0 (Fig 5A)
    reabs_PT <- (qr_PTs + qr_PTl) / gfr * 100 # proximal convolution
    reabs_LoH <- (qr_DHLs + qr_DHLl + qr_DHL1 + qr_DHL2) / gfr * 100 # loop of Henle (descending limbs)
    reabs_DTCD <- (qr_DTs + qr_DTl + qr_CDc + qr_CDom + qr_CD1 + qr_CD2) / gfr * 100 # distal + collecting duct

    # tissue (volume-weighted mean) Na & urea per region (Fig 4). Weights are the
    # Table-1 compartment volumes (mL; the ratio cancels units). Cellular Na is
    # fixed (cellna_other, cellna_im2); cellular urea = interstitial urea; the
    # glomerular-plasma pool is at the systemic concentration.
    tissue_na_cortex <- (0.0772 * na_sys + 0.206 * na_PER + 0.0664 * na_INc + 0.172 * na_PTs + 0.0737 * na_PTl + 0.0383 * na_DTs + 0.0164 * na_DTl + 0.0548 * na_CDc + 1.03 * cellna_other) / (0.0772 + 0.206 + 0.0664 + 0.172 + 0.0737 + 0.0383 + 0.0164 + 0.0548 + 1.03)
    tissue_na_outerMed <- (0.0442 * na_DVRom + 0.0442 * na_AVRom + 0.0392 * na_INom + 0.0787 * na_DHLs + 0.0392 * na_AHLs + 0.0337 * na_DHLl + 0.0168 * na_AHLl + 0.0488 * na_CDom + 0.50 * cellna_other) / (0.0442 + 0.0442 + 0.0392 + 0.0787 + 0.0392 + 0.0337 + 0.0168 + 0.0488 + 0.50)
    tissue_na_innerMed1 <- (0.00318 * na_DVR1 + 0.00318 * na_AVR1 + 0.00467 * na_IN1 + 0.00553 * na_DHL1 + 0.00553 * na_AHL1 + 0.00213 * na_CD1 + 0.0139 * cellna_other) / (0.00318 + 0.00318 + 0.00467 + 0.00553 + 0.00553 + 0.00213 + 0.0139)
    tissue_na_innerMed2 <- (0.00287 * na_DVR2 + 0.00287 * na_AVR2 + 0.0076 * na_IN2 + 0.0038 * na_DHL2 + 0.0038 * na_AHL2 + 0.0016 * na_CD2 + 0.0157 * cellna_im2) / (0.00287 + 0.00287 + 0.0076 + 0.0038 + 0.0038 + 0.0016 + 0.0157)
    tissue_urea_cortex <- (0.0772 * ur_sys + 0.206 * ur_PER + 0.0664 * ur_INc + 0.172 * ur_PTs + 0.0737 * ur_PTl + 0.0383 * ur_DTs + 0.0164 * ur_DTl + 0.0548 * ur_CDc + 1.03 * ur_INc) / (0.0772 + 0.206 + 0.0664 + 0.172 + 0.0737 + 0.0383 + 0.0164 + 0.0548 + 1.03)
    tissue_urea_outerMed <- (0.0442 * ur_DVRom + 0.0442 * ur_AVRom + 0.0392 * ur_INom + 0.0787 * ur_DHLs + 0.0392 * ur_AHLs + 0.0337 * ur_DHLl + 0.0168 * ur_AHLl + 0.0488 * ur_CDom + 0.50 * ur_INom) / (0.0442 + 0.0442 + 0.0392 + 0.0787 + 0.0392 + 0.0337 + 0.0168 + 0.0488 + 0.50)
    tissue_urea_innerMed1 <- (0.00318 * ur_DVR1 + 0.00318 * ur_AVR1 + 0.00467 * ur_IN1 + 0.00553 * ur_DHL1 + 0.00553 * ur_AHL1 + 0.00213 * ur_CD1 + 0.0139 * ur_IN1) / (0.00318 + 0.00318 + 0.00467 + 0.00553 + 0.00553 + 0.00213 + 0.0139)
    tissue_urea_innerMed2 <- (0.00287 * ur_DVR2 + 0.00287 * ur_AVR2 + 0.0076 * ur_IN2 + 0.0038 * ur_DHL2 + 0.0038 * ur_AHL2 + 0.0016 * ur_CD2 + 0.0157 * ur_IN2) / (0.00287 + 0.00287 + 0.0076 + 0.0038 + 0.0038 + 0.0016 + 0.0157)
  })
}
