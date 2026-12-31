Lu_2014_lipoprotein_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic Lipoprotein Metabolism and Kinetics (LMK) model of",
    "human high-density lipoprotein (HDL) biology and reverse cholesterol",
    "transport (RCT) (Lu 2014): six plasma mass-balance ODEs tracking",
    "alpha-HDL particle concentration (n_alpha, mmol/dL), lipid-poor ApoA-I",
    "(a_lp, mg/dL), alpha-HDL ApoA-I (a_alpha, mg/dL), and cholesteryl ester",
    "in alpha-HDL, LDL, and VLDL (ce_alpha, ce_ldl, ce_vldl, mg/dL as",
    "equivalent free cholesterol mass). Incorporates the updated Shen",
    "geometric model of spherical HDL linking core radius to surface free",
    "cholesterol, phospholipid, and ApoA-I stoichiometry, remodeling flux",
    "regenerating lipid-poor ApoA-I from excess surface ApoA-I, nascent HDL",
    "particle fusion, SR-B1 selective CE uptake, CETP-mediated CE exchange,",
    "and linear size-dependent alpha-HDL holo-particle uptake. Calibrated",
    "by Bayesian maximum a posteriori (MAP) estimation to pooled human",
    "normal and CETP-deficiency clinical data; includes the November 2014",
    "erratum correction for k_f (50000 vs 5000 1/(mmol/dL)). Deterministic:",
    "virtual populations in the paper are generated externally by sampling",
    "the 16 parameters from uncorrelated normal distributions (15% relative",
    "SD), so no IIV or residual error is included. Three intervention",
    "multipliers (scale_cetp, scale_abca1, scale_apoa1_syn; default 1) carry",
    "genetic mutations and pharmacologic target modulations. Time in days.",
    sep = " "
  )
  reference <- paste(
    "Lu J, Hubner K, Nanjee MN, Brinton EA, Mazer NA (2014).",
    "An In-Silico Model of Lipoprotein Metabolism and Kinetics for the",
    "Evaluation of Targets and Biomarkers in the Reverse Cholesterol",
    "Transport Pathway.",
    "PLoS Comput Biol 10(3):e1003509. doi:10.1371/journal.pcbi.1003509.",
    "Erratum: PLoS Comput Biol 10(11):e1004001.",
    "doi:10.1371/journal.pcbi.1004001 (corrects Table 5 k_f from",
    "5000 +/- 1544 to 50000 +/- 15440 1/(mmol/dL)).",
    "Equations and full-precision MAP parameter values are from Supporting",
    "Information File S1 (ODE_LMK_Model.m, run_LMK_Model.m, F_remodel.m,",
    "HDL_C.m, HDL_size.m).",
    sep = " "
  )
  vignette <- "Lu_2014_lipoprotein_qsp"

  paper_specific_compartments <- c(
    "n_alpha",
    "a_lp",
    "a_alpha",
    "ce_alpha",
    "ce_ldl",
    "ce_vldl"
  )
  paper_specific_parameters <- c(
    "area_aa",
    "area_fc",
    "area_pl",
    "d_holo_ref",
    "f_apoa1_prot",
    "f_ldl_ce",
    "k_holo_l",
    "la_alpha0",
    "la_lp0",
    "lce_alpha0",
    "lce_ldl0",
    "lce_vldl0",
    "lk_abca1",
    "lk_cetp_hl",
    "lk_cetp_hv",
    "lk_cetp_lh",
    "lk_dissoc",
    "lk_holo_c",
    "lk_kidney",
    "lk_out_ldl",
    "lk_out_vldl",
    "lk_srb1",
    "lk_ce_vldl_ce_ldl",
    "ln_alpha0",
    "lr_in_vldl",
    "n_aa_apoa1",
    "n_apoa1_nascent",
    "r_tg_ce",
    "scale_abca1",
    "scale_apoa1_syn",
    "scale_cetp",
    "t_surf",
    "lstoichiometry_fc_apoa1",
    "molecular_volume_cholesteryl_ester",
    "molecular_volume_triglyceride"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/dL"
  )

  compartmentData <- list(
    n_alpha = list(
      analyte = "alpha-HDL particles",
      units = "mmol/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    a_lp = list(
      analyte = "lipid-poor ApoA-I (pre-beta1)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    a_alpha = list(
      analyte = "ApoA-I in alpha-HDL",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_alpha = list(
      analyte = "cholesteryl ester in alpha-HDL (equivalent free cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_ldl = list(
      analyte = "cholesteryl ester in LDL (equivalent free cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_vldl = list(
      analyte = "cholesteryl ester in VLDL (equivalent free cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 149L,
    weight_median = "70 kg",
    disease_state = paste(
      "Healthy normolipidemic adults (n = 86 pooled in Table 6; n = 10 in",
      "Table 7) and subjects with heterozygous (n = 40 in Table 6; n = 23 in",
      "Table 7) or homozygous (n = 23 in Table 6) CETP deficiency; validated",
      "against ABCA1 and ApoA-I mutation cohorts and healthy ApoA-I tracer",
      "kinetics (n = 4).",
      sep = " "
    ),
    dose_range = paste(
      "No drug PK. Target modulations represented by scaling CETP rate",
      "constants (0-100% of nominal), ABCA1 activity (0-300% of nominal),",
      "and ApoA-I synthesis rate (0-100% of nominal).",
      sep = " "
    ),
    notes = paste(
      "Nominal 70 kg adult human with plasma volume 3.15 L (Results p. 4,",
      "citing [22]). Calibration pools HDL-C and ApoA-I from Inazu [81],",
      "Yamashita [82], and Asztalos [83] (Table 6, n = 149 total), ApoB CE",
      "pools and CE transfer fluxes from Ouguerram [20] and Schwartz [21]",
      "(Tables 7-8), and ApoA-I FCR vs HDL-C/ApoA-I from Brinton [43],",
      "Schaefer [44] (n = 20), and Ikewaki [45] (Figure 4). Population",
      "simulations in Figures 7, 8, 10, 12, 14, and 15 use 2,000 virtual",
      "subjects sampled from uncorrelated normal distributions (15%",
      "relative SD around the nominal MAP posterior parameters).",
      sep = " "
    )
  )

  ini({
    # --- MAP-calibrated model parameters (Table 4, Table 5, Erratum e1004001, File S1 run_LMK_Model.m) ---
    # Full-precision values are from File S1 run_LMK_Model.m and round to
    # the posterior mean values in Table 5 (with Erratum e1004001 for k_f).
    # Positive parameters are log-transformed; k_holo_l is negative and kept linear.

    lstoichiometry_fc_apoa1 <- log(10.17); label("Stoichiometry of FC to ApoA-I in nascent discs (unitless)") # Table 5 posterior 10.17 +/- 2.19; run_LMK_Model.m param(1) 10.17
    lksyn_apoa1 <- log(28.459157); label("Synthesis rate of lipid-poor ApoA-I (mg/dL/day)") # Table 5 posterior 28.46 +/- 1.13; run_LMK_Model.m param(2) 28.459157
    lk_holo_c <- log(0.13435245); label("Constant contribution to alpha-HDL holo-particle uptake rate (1/day)") # Table 5 posterior 0.13 +/- 0.022 pool/day; run_LMK_Model.m param(3) 0.13435245
    lk_abca1 <- log(95.17932912596007); label("Rate constant for lipidation of lipid-poor ApoA-I via ABCA1 (1/day)") # Table 5 posterior 95.18 +/- 15.73 pool/day; run_LMK_Model.m param(4) 95.17932912596007
    lk_kidney <- log(2.418164310790759); label("Rate constant of kidney elimination of lipid-poor ApoA-I (1/day)") # Table 5 posterior 2.42 +/- 0.78 pool/day; run_LMK_Model.m param(5) 2.418164310790759
    lk_dissoc <- log(170.4510672697131); label("Dissociation rate constant of excess ApoA-I from alpha-HDL (1/day)") # Table 5 posterior 170 +/- 191 pool/day; run_LMK_Model.m param(6) 170.4510672697131
    lk_cetp_hv <- log(1.492732825160365); label("Rate constant of CETP-mediated CE transfer from HDL to VLDL (1/day)") # Table 5 posterior 1.49 +/- 0.24 pool/day; run_LMK_Model.m param(7) 1.492732825160365
    lk_srb1 <- log(0.595601042179105); label("Rate constant of SR-B1-mediated CE elimination from HDL (1/day)") # Table 5 posterior 0.60 +/- 0.08 pool/day; run_LMK_Model.m param(8) 0.595601042179105
    lr_in_vldl <- log(1.504162679013121); label("Synthesis rate of CE in VLDL (mg/dL/day)") # Table 5 posterior 1.50 +/- 0.45; run_LMK_Model.m param(9) 1.504162679013121
    lk_out_vldl <- log(1.297809662065914); label("Rate constant of CE elimination from VLDL (1/day)") # Table 5 posterior 1.30 +/- 0.35 pool/day; run_LMK_Model.m param(10) 1.297809662065914
    lk_ce_vldl_ce_ldl <- log(7.7032); label("Rate constant of CE transfer from VLDL to LDL via lipolysis (1/day)") # Table 5 posterior 7.70 +/- 0.84 pool/day; run_LMK_Model.m param(11) 7.7032
    lk_cetp_lh <- log(2.88450252517575); label("Rate constant of CETP-mediated CE transfer from LDL to HDL (1/day)") # Table 5 posterior 2.89 +/- 0.34 pool/day; run_LMK_Model.m param(12) 2.88450252517575
    lk_cetp_hl <- log(6.923659948740105); label("Rate constant of CETP-mediated CE transfer from HDL to LDL (1/day)") # Table 5 posterior 6.92 +/- 0.81 pool/day; run_LMK_Model.m param(13) 6.923659948740105
    lk_out_ldl <- log(0.644091339983471); label("Rate constant of CE elimination from LDL (1/day)") # Table 5 posterior 0.64 +/- 0.07 pool/day; run_LMK_Model.m param(14) 0.644091339983471
    lslope_hdl_fusion <- log(49999.61845385841); label("Particle concentration dependence of nascent HDL fusion rate (1/(mmol/dL))") # Erratum e1004001 corrects Table 5 from 5000 to 50000 +/- 15440; run_LMK_Model.m param(15) 49999.61845385841
    k_holo_l <- -0.015916899032753; label("Size-dependent slope of alpha-HDL holo-particle uptake rate (1/(day*nm))") # Table 5 posterior -0.016 +/- 0.004 pool/day/nm; run_LMK_Model.m param(16) -0.015916899032753

    # --- Physicochemical, geometric, and physiological constants (Table 3, Methods Eqs. 6-15, File S1) ---
    mw_apoa1 <- fixed(28500); label("Molecular weight of ApoA-I (g/mol)") # Table 3 mA = 28500; ODE_LMK_Model.m massApoAI
    mw_fc <- fixed(386); label("Molecular weight of cholesterol, free and esterified equivalent (g/mol)") # Table 3 mC = 386; ODE_LMK_Model.m massFC
    molecular_volume_cholesteryl_ester <- fixed(1068); label("Molecular volume of cholesteryl ester in Angstrom^3 ((0.1 nm)^3)") # Table 3 VCE = 1068 A^3; ODE_LMK_Model.m VCE
    molecular_volume_triglyceride <- fixed(1556); label("Molecular volume of triglyceride in Angstrom^3 ((0.1 nm)^3)") # Table 3 VTG = 1556 A^3; ODE_LMK_Model.m VTG
    t_surf <- fixed(20.2); label("Thickness of HDL surface monolayer in Angstrom (0.1 nm)") # Table 3 t = 20.2 A; ODE_LMK_Model.m 20.2
    r_tg_ce <- fixed(0.13); label("Assumed TG-to-CE molar ratio in HDL core (unitless)") # Methods p. 13 TG/CE = 0.13; ODE_LMK_Model.m nominalTGtoCERatio
    area_fc <- fixed(39.1); label("Cross-sectional surface area of free cholesterol in Angstrom^2 ((0.1 nm)^2)") # Methods Eq. 11 AC = 39.1 A^2; ODE_LMK_Model.m AC
    area_pl <- fixed(68.5); label("Cross-sectional surface area of phospholipid in Angstrom^2 ((0.1 nm)^2)") # Methods Eq. 11 APL = 68.5 A^2; ODE_LMK_Model.m APL
    area_aa <- fixed(15.6); label("Cross-sectional surface area of an amino acid in Angstrom^2 ((0.1 nm)^2)") # Methods Eq. 12 AAA = 15.6 A^2; ODE_LMK_Model.m AAA
    f_apoa1_prot <- fixed(0.6); label("Weight fraction of ApoA-I in the HDL proteome (fraction)") # Methods Eq. 13 0.6; ODE_LMK_Model.m FApoAI
    n_aa_apoa1 <- fixed(243); label("Number of amino acids per ApoA-I molecule (unitless)") # Methods Eq. 13 243; ODE_LMK_Model.m 243
    n_apoa1_nascent <- fixed(2); label("Number of ApoA-I molecules per nascent HDL particle (unitless)") # Results p. 4 factor 2 in reaction 2; ODE_LMK_Model.m numApoAIPerNascentHDL
    d_holo_ref <- fixed(7.0); label("Reference HDL diameter for size-dependent holo-particle uptake (nm)") # Methods Eq. 15 7 nm; ODE_LMK_Model.m 7.0
    v_plasma <- fixed(3.15); label("Plasma volume of a nominal 70 kg adult (L)") # Results p. 4 plasma volume = 3.15 L in a 70 kg adult
    f_ldl_ce <- fixed(0.7); label("Ratio of LDL-CE to total LDL-C (fraction)") # Methods p. 23 LDL-CE = LDL-C * (0.7 +/- 0.05)

    # --- Target-modulation / genetic-perturbation multipliers (1 = nominal subject) ---
    scale_cetp <- fixed(1); label("Multiplier on CETP activity across HV, HL, and LH transfers (unitless)") # Figure 2 and 9 CETP level 0-100% of nominal; Figure 10 20%
    scale_abca1 <- fixed(1); label("Multiplier on ABCA1 lipidation rate k_abca1 (unitless)") # Figure 5 ABCA1 mutations 0-50%; Figure 11-12 upregulation 100-300%
    scale_apoa1_syn <- fixed(1); label("Multiplier on ApoA-I synthesis rate r_in (unitless)") # Figure 5 ApoA-I mutations 0-50% of nominal

    # --- Nominal steady-state initial conditions ---
    # Exact steady state of the File S1 run_LMK_Model.m parameter set
    # (within 0.02% of the approximate IC vector printed in run_LMK_Model.m).
    ln_alpha0 <- fixed(log(0.00147047985354495)); label("Nominal steady-state alpha-HDL particle concentration (mmol/dL)") # Steady state of run_LMK_Model.m (IC(1) 0.001470343001665)
    la_lp0 <- fixed(log(6.35850986946704)); label("Nominal steady-state lipid-poor ApoA-I concentration (mg/dL)") # Steady state of run_LMK_Model.m (IC(2) 6.358974610632341)
    la_alpha0 <- fixed(log(135.034252471026)); label("Nominal steady-state alpha-HDL ApoA-I concentration (mg/dL)") # Steady state of run_LMK_Model.m (IC(3) 135.0175286997272)
    lce_alpha0 <- fixed(log(35.1030994753935)); label("Nominal steady-state alpha-HDL cholesteryl ester concentration (mg/dL)") # Steady state of run_LMK_Model.m (IC(4) 35.09525437599175)
    lce_ldl0 <- fixed(log(81.951492672293)); label("Nominal steady-state LDL cholesteryl ester concentration (mg/dL)") # Steady state of run_LMK_Model.m (IC(5) 81.93326526230962)
    lce_vldl0 <- fixed(log(5.98862944875793)); label("Nominal steady-state VLDL cholesteryl ester concentration (mg/dL)") # Steady state of run_LMK_Model.m (IC(6) 5.987311601347317)
  })

  model({
    # 1. Back-transform positive parameters
    stoichiometry_fc_apoa1 <- exp(lstoichiometry_fc_apoa1)
    ksyn_apoa1 <- exp(lksyn_apoa1) * scale_apoa1_syn
    k_holo_c <- exp(lk_holo_c)
    k_abca1 <- exp(lk_abca1) * scale_abca1
    k_kidney <- exp(lk_kidney)
    k_dissoc <- exp(lk_dissoc)
    k_cetp_hv <- exp(lk_cetp_hv) * scale_cetp
    k_srb1 <- exp(lk_srb1)
    r_in_vldl <- exp(lr_in_vldl)
    k_out_vldl <- exp(lk_out_vldl)
    k_ce_vldl_ce_ldl <- exp(lk_ce_vldl_ce_ldl)
    k_cetp_lh <- exp(lk_cetp_lh) * scale_cetp
    k_cetp_hl <- exp(lk_cetp_hl) * scale_cetp
    k_out_ldl <- exp(lk_out_ldl)
    slope_hdl_fusion <- exp(lslope_hdl_fusion)

    # 2. Updated Shen geometric model of spherical alpha-HDL (Eqs. 6-14; ODE_LMK_Model.m)
    ce_per_particle <- (ce_alpha / mw_fc) / n_alpha
    r_core_ang <- (3 / (4 * pi) * ce_per_particle * (molecular_volume_cholesteryl_ester + r_tg_ce * molecular_volume_triglyceride))^(1 / 3)
    hdl_size <- 2 * (r_core_ang + t_surf) / 10

    n_fc_particle <- ((r_core_ang + t_surf)^3 - r_core_ang^3) *
      exp(-84.4 / (r_core_ang + t_surf) - 6.09)
    n_pl_particle <- (4 * pi * r_core_ang^2 - n_fc_particle * area_fc) / area_pl
    n_aa_particle <- (4 * pi * (r_core_ang + t_surf)^2 - n_pl_particle * area_pl) / area_aa
    n_apoa1_shen <- n_aa_particle * f_apoa1_prot / n_aa_apoa1

    apoa1_per_particle <- (a_alpha / mw_apoa1) / n_alpha
    f_remodel <- mw_apoa1 * (apoa1_per_particle - n_apoa1_shen) * n_alpha

    # 3. Size-dependent alpha-HDL holo-particle uptake rate (Eq. 15; ODE_LMK_Model.m)
    k_holo <- max(0, k_holo_c + k_holo_l * (hdl_size - d_holo_ref))

    # 4. ODE system (Eqs. 1a-1f; File S1 ODE_LMK_Model.m)
    d/dt(n_alpha) <- (1 / n_apoa1_nascent) * k_abca1 * (a_lp / mw_apoa1) /
      (1 + slope_hdl_fusion * n_alpha) - k_holo * n_alpha
    d/dt(a_lp) <- ksyn_apoa1 - k_abca1 * a_lp - k_kidney * a_lp + k_dissoc * f_remodel
    d/dt(a_alpha) <- k_abca1 * a_lp - k_dissoc * f_remodel - k_holo * a_alpha
    d/dt(ce_alpha) <- stoichiometry_fc_apoa1 * (mw_fc / mw_apoa1) * k_abca1 * a_lp +
      k_cetp_lh * ce_ldl -
      (k_cetp_hv + k_cetp_hl + k_srb1 + k_holo) * ce_alpha
    d/dt(ce_ldl) <- k_ce_vldl_ce_ldl * ce_vldl + k_cetp_hl * ce_alpha -
      (k_cetp_lh + k_out_ldl) * ce_ldl
    d/dt(ce_vldl) <- r_in_vldl + k_cetp_hv * ce_alpha -
      (k_ce_vldl_ce_ldl + k_out_vldl) * ce_vldl

    # 5. Initial conditions (nominal steady state)
    n_alpha(0) <- exp(ln_alpha0)
    a_lp(0) <- exp(la_lp0)
    a_alpha(0) <- exp(la_alpha0)
    ce_alpha(0) <- exp(lce_alpha0)
    ce_ldl(0) <- exp(lce_ldl0)
    ce_vldl(0) <- exp(lce_vldl0)

    # 6. Derived clinical biomarkers and fluxes (Eqs. 2, 8; HDL_C.m; Table 8)
    hdl_c <- mw_fc * n_alpha * (ce_per_particle + n_fc_particle)
    apoa1_total <- a_lp + a_alpha
    pct_lp_apoa1 <- 100 * a_lp / apoa1_total
    hdl_p_um <- n_alpha * 10000
    ldl_c <- ce_ldl / f_ldl_ce
    rct_rate <- (v_plasma * 10 / 1000) * stoichiometry_fc_apoa1 * (mw_fc / mw_apoa1) * k_abca1 * a_lp
    fcr_apoa1 <- ksyn_apoa1 / apoa1_total
    flux_hv <- k_cetp_hv * ce_alpha
    flux_hl <- k_cetp_hl * ce_alpha
    flux_lh <- k_cetp_lh * ce_ldl
    remodel_flux <- k_dissoc * f_remodel
  })
}
