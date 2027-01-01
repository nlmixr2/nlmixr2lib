Okuneye_2021_bladder_fgfr3_qsp_mouse <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Okuneye 2021 quantitative systems pharmacology",
    "model of FGFR3-mediated bladder tumor growth and anti-PD-L1 immune",
    "checkpoint therapy, calibrated and validated against MB49 and",
    "MB49-FGFR3(G370C) subcutaneous tumor volumes in female C57BL/6 mice. Five",
    "ODE states: free FGFR3 monomer and active FGFR3 dimer on tumor cells",
    "(ligand-independent dimerization with internalization and recycling), the",
    "tumor cell population (FGFR3-dimer-occupancy-enhanced proliferation and",
    "cytotoxic-T-cell-mediated death), the cytotoxic T lymphocyte (CTL)",
    "population (tumor-antigen-driven expansion suppressed through the",
    "PD-1/PD-L1 checkpoint), and the anti-PD-L1 antibody. PD-1 and PD-L1 are",
    "algebraic (cell-count-proportional) concentrations; the checkpoint",
    "suppression factor F(PD,L,A) relieves T-cell inhibition as anti-PD-L1",
    "antibody binds PD-L1. The FGFR3 mutation is toggled by setting the",
    "FGFR3-mediated proliferation rate alpha2 and survival sensitivity gammaT",
    "to zero. Deterministic mechanism model: the source reports point",
    "estimates with parameter-uncertainty CIs, no IIV and no residual-error",
    "magnitudes, so no etas and no error model are encoded. This file is the",
    "pretreatment + anti-PD-L1 model (paper Equations 1-10); the anti-FGFR3",
    "(rogaratinib) plasma PK is a separate model file",
    "(Okuneye_2021_rogaratinib_mouse), and the full FGFR3/rogaratinib",
    "receptor-complex combination model (paper Appendix C) is documented in",
    "the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Okuneye K, Bergman D, Bloodworth JC, Pearson AT, Sweis RF, Jackson TL",
    "(2021). A validated mathematical model of FGFR3-mediated tumor growth",
    "reveals pathways to harness the benefits of combination targeted therapy",
    "and immunotherapy in bladder cancer. Comput Syst Oncol 1(4):e1019.",
    "doi:10.1002/cso2.1019. PMCID: PMC8722426.",
    "Model equations from Equations 1-10; parameter values from Tables 1-3;",
    "initial conditions T(0) = 1e6 and Y(0) = 3.2e5 cells from Section 3.3.",
    sep = " "
  )
  vignette <- "Okuneye_2021_bladder_fgfr3_qsp"

  # Every state is a paper-mechanistic FGFR3 / tumor / immune / antibody
  # species; none maps onto a canonical PK compartment role. Names are
  # readable lower-case forms of the paper's R / D / T / Y / A variables
  # (Table 1), renamed off the single letters that collide with R reserved
  # words (T = TRUE) and to self-document the molecule each state holds.
  paper_specific_compartments <- c(
    "receptor",
    "dimer",
    "tumor",
    "ctl",
    "antipdl1"
  )

  # Anti-PD-L1 antibody is administered by intraperitoneal injection as a
  # concentration bolus into the `antipdl1` state (Equation 8 initial
  # condition A(0)); 100 ug = 166.67 nmol/L by the Appendix A conversion.
  dosing <- "antipdl1"

  paper_specific_parameters <- c(
    "receptor_fgfr3_total",
    "receptor_pd1_per_ctl",
    "receptor_pdl1_per_cell",
    "ratio_pdl1_upregulation"
  )

  units <- list(
    time = "day",
    dosing = "nmol/L (anti-PD-L1 antibody dosed as a concentration bolus; 100 ug = 166.67 nmol/L, Appendix A)",
    concentration = "nmol/L (PD-1, PD-L1 and anti-PD-L1 antibody); receptor species in nmol; cell counts in cells"
  )

  covariateData <- list()

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Table 1 (variable descriptions and
  # units) and the Equation 1-10 definitions.
  compartmentData <- list(
    receptor = list(
      analyte = "free FGFR3 monomer receptor",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    dimer = list(
      analyte = "active FGFR3 dimer complex",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor = list(
      analyte = "MB49 bladder tumor cells",
      units = "cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    ctl = list(
      analyte = "cytotoxic T lymphocytes",
      units = "cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    antipdl1 = list(
      analyte = "anti-PD-L1 antibody",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female C57BL/6)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    sex_female_pct = 100,
    disease_state = paste(
      "Subcutaneous MB49 urothelial (bladder) carcinoma; the",
      "MB49-FGFR3(G370C) line carries an exogenously introduced",
      "ligand-independent FGFR3 activating mutation.",
      sep = " "
    ),
    dose_range = paste(
      "Anti-PD-L1 antibody (clone 10F.9G2) 100 ug intraperitoneally every 3",
      "days from day 7; anti-FGFR3 (rogaratinib) 25-75 mg/kg orally (modeled",
      "separately). Baseline (Schedule 1) dosing schedule is Figure 3.",
      sep = " "
    ),
    notes = paste(
      "Tumor growth curves fit to n = 5 mice per arm (with and without the",
      "FGFR3 mutation), tumor volume measured twice weekly to a 2000 mm^3",
      "survival threshold. Tumor volume in mm^3 is the tumor cell count",
      "divided by 1e6 (Section 3.1). alpha1, alpha2 and gammaT were estimated",
      "in this paper (least-squares, MATLAB lsqcurvefit with ode15s); the",
      "remaining pretreatment parameters are taken from the cited literature",
      "(Table 2 Source column). muLA and KD were estimated from the anti-PD-L1",
      "monotherapy data (Table 3).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Okuneye 2021 Tables 2-3. Time is in DAYS. Deterministic simulation
    # model: all parameters are wrapped in fixed() because the file is for
    # forward simulation only (no data, no IIV, no residual error). Whether
    # each value was estimated by this paper ("best fit") or taken from the
    # cited literature is recorded in the trailing source-trace comment, per
    # the deterministic-QSP convention of Anbari_2023_atezolizumab_cibisatamab
    # and Ugolkov_2026_bcell_mouse_qsp.
    # =====================================================================

    # --- FGFR3 receptor dynamics (Table 2, "FGFR3 related") ---
    kon_fgfr3_dimer <- fixed(4.16e11) ; label("FGFR3 ligand-independent association rate (1/(nmol*day))")  # Table 2 kf = 4.16e11 nmol^-1 d^-1, baseline of (1-5)e11, ref [22]
    koff_fgfr3_dimer <- fixed(864)     ; label("FGFR3 dimer dissociation rate (1/day)")                     # Table 2 kr = 864 d^-1, baseline of 10-2000, ref [22]
    kint_fgfr3_dimer <- fixed(112.32)  ; label("FGFR3 internalization/recycling rate (1/day)")              # Table 2 kp = 112.32 d^-1, baseline of 10-150, ref [22]
    receptor_fgfr3_total <- fixed(1.66e-11); label("Total FGFR3 receptors per tumor cell (nmol/cell)")          # Table 2 RT = 1.66e-11 nmol cell^-1, baseline of (1.49-1.74)e-11, ref [23]

    # --- Tumor cell dynamics (Table 2, "Tumor related") ---
    kgrow <- fixed(0.337)  ; label("Intrinsic (FGFR3-independent) tumor proliferation rate (1/day)")  # Table 2 alpha1 = 0.337 d^-1 (best fit, this paper; 95% CI 0.33-0.3439)
    kgrow_fgfr3 <- fixed(0.00774); label("FGFR3-mediated tumor proliferation rate (1/day)")                 # Table 2 alpha2 = 0.00774 d^-1 (best fit, this paper; 95% CI 0.0072-0.01)
    kkill_ctl <- fixed(1.1e-7) ; label("Cytotoxic-T-cell-mediated tumor death rate (1/(cell*day))")       # Table 2 delta1 = 1.1e-7 cell^-1 d^-1, baseline of (1-2.5)e-7, ref [19]
    slope_inhibition_kkill_ctl_fgfr3 <- fixed(0.3018) ; label("FGFR3-enhanced tumor survival sensitivity (unitless)")            # Table 2 gammaT = 0.3018 (best fit, this paper; 95% CI 0.3-0.304)

    # --- Cytotoxic T cell dynamics (Table 2, "T cell related") ---
    kin_ctl     <- fixed(1.3e4)    ; label("T cell recruitment/activation rate (cell/day)")             # Table 2 mu = 1.3e4, baseline of (1-2)e4, ref [19] (table prints cell^-1 d^-1; dimensionally cell d^-1)
    kgrow_ctl_max <- fixed(0.3044)   ; label("Maximum T cell proliferation rate (1/day)")                 # Table 2 alphaY = 0.3044 d^-1, baseline of 0.1-0.5, refs [19,20,24]
    ec50_tumor_ctl_prolif  <- fixed(2.019e7)  ; label("Tumor cell count for half-maximal T cell proliferation (cell)") # Table 2 kappa = 2.019e7 cell, baseline of 1e6 to 3e7, ref [19]
    kdeath_ctl_tumor <- fixed(3.422e-10); label("Tumor-mediated T cell death rate (1/(cell*day))")           # Table 2 delta2 = 3.422e-10 cell^-1 d^-1, baseline of (2-4)e-10, ref [19]
    kdeath_ctl <- fixed(0.0412)   ; label("Natural T cell death rate (1/day)")                         # Table 2 deltaY = 0.0412 d^-1, baseline of 0-0.05, ref [18]

    # --- PD-1 / PD-L1 checkpoint (Table 2, "T cell related") ---
    receptor_pd1_per_ctl    <- fixed(1.258e-8); label("PD-1 molar expression per T cell (nM/cell)")        # Table 2 rhoP = 1.258e-8, baseline of 1e-9 to 1e-7, ref [18]
    receptor_pdl1_per_cell    <- fixed(2.51e-8) ; label("PD-L1 molar expression per cell (nM/cell)")         # Table 2 rhoL = 2.51e-8, baseline of 1e-9 to 2e-7, ref [18]
    ratio_pdl1_upregulation <- fixed(50)      ; label("Tumor-to-immune PD-L1 upregulation ratio (unitless)")  # Table 2 epsilon = 50, baseline of 1-100, refs [18,20,24]
    ic50_pd1_pdl1_product     <- fixed(1.296e-3); label("Immune checkpoint inhibition constant (nM^2)")      # Table 2 KYQ = 1.296e-3 nM^2, baseline of 1e-4 to 1e-2, ref [18]

    # --- Anti-PD-L1 antibody (Table 3) ---
    kdeg_antipdl1_target_mediated   <- fixed(2.66e-5); label("Anti-PD-L1 depletion rate via PD-L1 binding (1/(nM*day))")  # Table 3 muLA = 2.66e-5 nM^-1 d^-1 (best fit, this paper)
    kdeg_antipdl1 <- fixed(0.3466) ; label("Anti-PD-L1 natural degradation rate (1/day)")               # Table 3 deltaA = 0.3466 d^-1 = ln(2)/2 (computed from the 2-day half-life)
    kd     <- fixed(0.1005) ; label("PD-L1/anti-PD-L1 dissociation constant (nM)")               # Table 3 KD = 0.1005 nM (best fit, this paper)

    # --- Initial conditions (Section 3.3) ---
    tumor0 <- fixed(1e6)  ; label("Initial tumor cell count (cell)")          # Section 3.3 T(0) = 1e6 cells
    rbase_ctl   <- fixed(3.2e5); label("Initial cytotoxic T cell count (cell)")    # Section 3.3 Y(0) = 3.2e5 cells, ref [19]
  })

  model({
    # ===================================================================
    # Algebraic quantities. Equations 2, 5, 6, 10.
    # ===================================================================
    # Fractional occupancy of active FGFR3 dimer per cell (Equation 2).
    phiD <- dimer / (receptor_fgfr3_total * tumor)

    # FGFR-dependent tumor proliferation P(T,phiD) and cytotoxic death
    # D(T,Y,phiD), as defined inside Equation 3 (each includes the T factor).
    pprolif <- (kgrow + kgrow_fgfr3 * phiD) * tumor
    ddeath <- kkill_ctl * ctl / (1 + slope_inhibition_kkill_ctl_fgfr3 * phiD) * tumor

    # Molar PD-1 and PD-L1 within the tumor microenvironment (Equations 5-6).
    pd1 <- receptor_pd1_per_ctl * ctl
    pdl1 <- receptor_pdl1_per_cell * (ctl + ratio_pdl1_upregulation * tumor)

    # T cell suppression factor through the PD-1/PD-L1 checkpoint with
    # anti-PD-L1 relief (Equation 10). Reduces to Equation 7 when the
    # anti-PD-L1 antibody is absent (antipdl1 = 0).
    fsup <- 1 / (1 + pd1 * pdl1 / ic50_pd1_pdl1_product * (1 - antipdl1 / (antipdl1 + kd)))

    # ===================================================================
    # ODE system. Equations 1, 3, 4/9, 8.
    # ===================================================================
    # Free FGFR3 monomer and active dimer (Equation 1). The receptor loss
    # on tumor death is partitioned by the free fraction receptor/(receptor
    # + 2*dimer); the conservation law receptor + 2*dimer = rt*tumor holds.
    d/dt(receptor) <- -2 * kon_fgfr3_dimer * receptor^2 + 2 * koff_fgfr3_dimer * dimer + 2 * kint_fgfr3_dimer * dimer +
      receptor_fgfr3_total * pprolif - receptor / (receptor + 2 * dimer) * receptor_fgfr3_total * ddeath
    d/dt(dimer) <- kon_fgfr3_dimer * receptor^2 - koff_fgfr3_dimer * dimer - kint_fgfr3_dimer * dimer -
      dimer / (receptor + 2 * dimer) * receptor_fgfr3_total * ddeath

    # Tumor cells (Equation 3).
    d/dt(tumor) <- pprolif - ddeath

    # Cytotoxic T cells (Equation 4, or Equation 9 under anti-PD-L1 therapy;
    # the checkpoint factor fsup carries the anti-PD-L1 effect).
    d/dt(ctl) <- (kin_ctl + kgrow_ctl_max * tumor / (ec50_tumor_ctl_prolif + tumor) * ctl) * fsup -
      kdeath_ctl_tumor * tumor * ctl - kdeath_ctl * ctl

    # Anti-PD-L1 antibody (Equation 8): depletion through PD-L1 binding plus
    # natural degradation. Dosed as a concentration bolus into this state.
    d/dt(antipdl1) <- -kdeg_antipdl1_target_mediated * pdl1 * antipdl1 - kdeg_antipdl1 * antipdl1

    # ===================================================================
    # Initial conditions (Section 3.3). Total FGFR3 starts as free monomer
    # (receptor(0) = rt*T(0), dimer(0) = 0) and dimerizes to its fast
    # quasi-steady-state well within the first timestep; the all-monomer
    # split is the natural "receptors start unbound" choice the source does
    # not state explicitly (see the vignette Assumptions and deviations).
    # ===================================================================
    receptor(0) <- receptor_fgfr3_total * tumor0
    tumor(0) <- tumor0
    ctl(0) <- rbase_ctl

    # Reported tumor volume in mm^3 (Section 3.1: tumor volume = T / 1e6).
    tumorVolume <- tumor / 1e6
  })
}
