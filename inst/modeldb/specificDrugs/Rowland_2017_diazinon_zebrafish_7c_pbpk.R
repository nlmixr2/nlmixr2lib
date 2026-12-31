Rowland_2017_diazinon_zebrafish_7c_pbpk <- function() {
  description <- paste(
    "Preclinical (zebrafish, Danio rerio). PBPK/PBTK (7-compartment,",
    "flow-limited, mass-action liver metabolism) model of aqueous chemical",
    "uptake and tissue distribution in adult female zebrafish from Rowland",
    "et al. (2017), adapted from Pery et al. (2014) by linearising hepatic",
    "metabolism to first-order clearance under constant ambient water",
    "exposure (default: 10 uM diazinon, log10 Kow = 3.81). Seven organ",
    "amount states (pmol): arterial blood (a_arterial), venous blood",
    "(a_venous), brain (a_brain), gonads (a_gonads), liver (a_liver),",
    "poorly perfused tissues (a_slowly_perfused), and richly perfused",
    "tissues (a_rapidly_perfused). Gill uptake enters arterial blood with",
    "assimilation efficiency alpha_gill and exits venous blood via the",
    "blood:water partition ratio P_bw; gonads and richly perfused tissues",
    "drain into the liver before entering venous blood. Deterministic (no",
    "fitted IIV or residual error); all physiological and chemical",
    "parameters are fixed literature values. Encodes the figure-reproducing",
    "forms of alpha_gill and tissue:blood partition coefficients (P_i",
    "without the printed +0.72 intercept) and cl_metabolic (the paper's kmet) in uL/s per the ODEs;",
    "see the shared vignette for printed-vs-figure deviations and",
    "1,2-dichloroethane parameterisation.",
    sep = " "
  )
  reference <- paste(
    "Rowland MA, Perkins EJ, Mayo ML.",
    "Physiological fidelity or model parsimony? The relative performance",
    "of reverse-toxicokinetic modeling approaches.",
    "BMC Syst Biol. 2017;11:35. doi:10.1186/s12918-017-0407-3.",
    "PMID: 28284215; PMCID: PMC5346271.",
    "ODEs and parameters: Additional file 1 (Supplemental Information),",
    "Section 3.1 (Eqs. S5-S9, pp. 8-12) and Section 6.1 (pp. 22-24);",
    "adapted from the zebrafish PBTK model of Pery AR et al.",
    "Environ Sci Technol. 2014;48(1):781-790 (doi:10.1021/es404301q).",
    sep = " "
  )
  vignette <- "Rowland_2017_fish_pbtk"
  paper_specific_parameters <- c(
    "w_liver",
    "w_brain",
    "w_gonads",
    "w_body",
    "l_liver",
    "l_brain",
    "l_gonads",
    "l_other",
    "log_kow",
    "c_water"
  )

  units <- list(
    time = "s",
    dosing = "none",
    concentration = "umol/L"
  )

  compartmentData <- list(
    a_arterial = list(analyte = "diazinon", units = "pmol", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "diazinon", units = "pmol", specimen = "whole blood", verified = TRUE),
    a_brain = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE),
    a_gonads = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "zebrafish (Danio rerio, adult female)",
    n_subjects = NA_integer_,
    age_range = "adult",
    weight_range = "1071.7 mg female reference mass (male reference 617.6 mg also listed in Supplement p. 11)",
    sex_female_pct = 100,
    disease_state = "healthy teleost fish exposed to constant aqueous chemical concentration",
    dose_range = "10 uM constant ambient water exposure (10.1 uM step perturbation in relaxation study)",
    notes = paste(
      "Deterministic PBTK model parameterized for an adult female zebrafish",
      "(mtot = 1071.7 mg, body density 1 mg/uL, cardiac output 11.1 uL/min =",
      "0.185 uL/s, gill ventilation 0.55 mL/min = 9.167 uL/s) from",
      "Additional file 1 Section 3.1 (pp. 10-12), adopted from Pery et al.",
      "(2014). No experimental PK subjects were fitted; Figures 3, 5, S1,",
      "S2, S3, and S9 perform Monte Carlo sensitivity analyses around these",
      "literature values.",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Organ blood flows and gill ventilation (Additional file 1 Sec. 3.1,
    # Table p. 10; computed from fcar = 11.1 uL/min = 0.185 uL/s and
    # fwat = 0.55 mL/min, p. 11).
    # -----------------------------------------------------------------
    q_brain <- fixed(0.010175)
    label("Blood flow to brain Fbrn (uL/s)") # Supplement Sec. 3.1 Table p. 10: Fbrn = 0.010175 uL/s
    q_gonads <- fixed(0.01221)
    label("Blood flow to gonads Fgon (uL/s)") # Supplement Sec. 3.1 Table p. 10: Fgon = 0.01221 uL/s
    q_slowly_perfused <- fixed(0.12469)
    label("Blood flow to poorly perfused tissues Fppt (uL/s)") # Supplement Sec. 3.1 Table p. 10: Fppt = 0.12469 uL/s
    q_rapidly_perfused <- fixed(0.034225)
    label("Blood flow to richly perfused tissues Frpt (uL/s)") # Supplement Sec. 3.1 Table p. 10: Frpt = 0.034225 uL/s
    q_liver <- fixed(0.0037)
    label("Arterial blood flow to liver Fliv (uL/s)") # Supplement Sec. 3.1 Table p. 10: Fliv = 0.0037 uL/s
    q_gill <- fixed(9.167)
    label("Volumetric water flow rate through gills Fgill (uL/s)") # Supplement Sec. 3.1 Table p. 10: Fgill = 9.167 uL/s

    # -----------------------------------------------------------------
    # Compartment volumes for adult female zebrafish (mtot = 1071.7 mg,
    # density rho = 1 mg/uL; Additional file 1 Sec. 3.1 Table p. 10).
    # -----------------------------------------------------------------
    v_arterial <- fixed(5.716)
    label("Volume of arterial blood Vart (uL)") # Supplement Sec. 3.1 Table p. 10: Vart = 5.716 uL
    v_venous <- fixed(11.431)
    label("Volume of venous blood Vven (uL)") # Supplement Sec. 3.1 Table p. 10: Vven = 11.431 uL
    v_brain <- fixed(7.502)
    label("Volume of brain Vbrn (uL)") # Supplement Sec. 3.1 Table p. 10: Vbrn = 7.502 uL
    v_gonads <- fixed(182.189)
    label("Volume of gonads Vgon (uL)") # Supplement Sec. 3.1 Table p. 10: Vgon = 182.189 uL (female mgon = 17%)
    v_slowly_perfused <- fixed(788.771)
    label("Volume of poorly perfused tissues Vppt (uL)") # Supplement Sec. 3.1 Table p. 10: Vppt = 788.771 uL
    v_rapidly_perfused <- fixed(53.585)
    label("Volume of richly perfused tissues Vrpt (uL)") # Supplement Sec. 3.1 Table p. 10: Vrpt = 53.585 uL
    v_liver <- fixed(22.506)
    label("Volume of liver Vliv (uL)") # Supplement Sec. 3.1 Table p. 10: Vliv = 22.506 uL

    # -----------------------------------------------------------------
    # Female zebrafish tissue water and lipid contents (Additional file 1
    # Sec. 3.1 Table p. 11, 'Value - female' column, from Pery et al.).
    # -----------------------------------------------------------------
    w_liver <- fixed(0.69)
    label("Water content of liver Wliv (fraction)") # Supplement Sec. 3.1 Table p. 11 female Wliv = 0.69
    w_brain <- fixed(0.76)
    label("Water content of brain Wbrn (fraction)") # Supplement Sec. 3.1 Table p. 11 female Wbrn = 0.76
    w_gonads <- fixed(0.65)
    label("Water content of gonads Wgon (fraction)") # Supplement Sec. 3.1 Table p. 11 female Wgon = 0.65
    w_body <- fixed(0.65)
    label("Water content of total body / other tissues Wtot (fraction)") # Supplement Sec. 3.1 Table p. 11 female Wtot = 0.65
    l_liver <- fixed(0.059)
    label("Lipid content of liver Lliv (fraction)") # Supplement Sec. 3.1 Table p. 11 female Lliv = 0.059
    l_brain <- fixed(0.076)
    label("Lipid content of brain Lbrn (fraction)") # Supplement Sec. 3.1 Table p. 11 female Lbrn = 0.076
    l_gonads <- fixed(0.076)
    label("Lipid content of gonads Lgon (fraction)") # Supplement Sec. 3.1 Table p. 11 female Lgon = 0.076
    l_other <- fixed(0.046)
    label("Lipid content of rest of body Loth (fraction)") # Supplement Sec. 3.1 Table p. 11 female Loth = 0.046

    # -----------------------------------------------------------------
    # Chemical-specific and exposure parameters (Additional file 1
    # Sec. 3.1 p. 12). Default chemical: diazinon (log10 Kow = 3.81,
    # hepatic clearance parameter 0.25/3600 = 6.944444e-5 uL/s).
    # For 1,2-dichloroethane, override log_kow = 1.48 and
    # k_met = 2.67925e-6 uL/s (9 hr^-1 kg^-1 * 0.0010717 kg / 3600).
    # -----------------------------------------------------------------
    log_kow <- fixed(3.81)
    label("Base-10 log octanol-water partition coefficient log10(Kow) (unitless)") # Supplement Sec. 3.1 p. 12: diazinon log10 Kow = 3.81
    cl_metabolic <- fixed(6.944444e-5)
    label("Hepatic metabolic clearance parameter kmet (uL/s)") # Supplement Sec. 3.1 p. 12: diazinon 0.25 hr^-1 = 6.944444e-5; Eqs. S6 and S17 require uL/s
    c_water <- fixed(10)
    label("Constant ambient water exposure concentration CH2O (umol/L)") # Supplement Sec. 3.1 p. 12: CH2O = 10 uM
  })

  model({
    # =================================================================
    # Derived physiological totals (uL/s and uL)
    # =================================================================
    q_cardiac <- q_brain + q_gonads + q_slowly_perfused + q_rapidly_perfused + q_liver
    v_total <- v_arterial + v_venous + v_brain + v_gonads +
      v_slowly_perfused + v_rapidly_perfused + v_liver

    # =================================================================
    # Chemical-dependent partition ratios and gill assimilation
    # efficiency (Additional file 1 Sec. 3.1 pp. 9 and 12).
    # Figure-reproducing forms confirmed against Figs. 3, 5b, 6b, S1,
    # S2B, and S7:
    # - alpha_gill = 10^(...) keeping the printed -0.281 intercept
    #   (matches Fig. S7A Cart and the log10 Kow = 4.7 cliff in Fig. 6b).
    # - kp_i omits the printed +0.72 intercept (matches all 7 curves of
    #   Fig. S7 and all 16 relaxation t1/2 peaks in Figs. 5b and S2B;
    #   see vignette Assumptions and deviations for the 5.25x ratio).
    # =================================================================
    pbw <- 10^(0.78 * log_kow - 0.82)
    log10_alpha <- (log_kow < 4.7) * (0.577 * log_kow - 0.281) +
      (log_kow >= 4.7) * (log_kow <= 6.75) * log10(0.8) +
      (log_kow > 6.75) * (-0.731 * log_kow + 4.84)
    alpha_gill <- 10^log10_alpha

    kp_brain <- w_brain + 10^(0.74 * log_kow + log10(l_brain))
    kp_gonads <- w_gonads + 10^(0.74 * log_kow + log10(l_gonads))
    kp_liver <- w_liver + 10^(0.74 * log_kow + log10(l_liver))
    kp_slowly_perfused <- w_body + 10^(0.74 * log_kow + log10(l_other))
    kp_rapidly_perfused <- w_body + 10^(0.74 * log_kow + log10(l_other))

    # =================================================================
    # Compartment concentrations (pmol / uL = umol/L = uM)
    # =================================================================
    c_arterial <- a_arterial / v_arterial
    c_venous <- a_venous / v_venous
    c_brain <- a_brain / v_brain
    c_gonads <- a_gonads / v_gonads
    c_liver <- a_liver / v_liver
    c_slowly_perfused <- a_slowly_perfused / v_slowly_perfused
    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    c_body <- (a_arterial + a_venous + a_brain + a_gonads +
      a_liver + a_slowly_perfused + a_rapidly_perfused) / v_total

    # =================================================================
    # Mass-balance ODEs (pmol/s; dividing each state by its constant
    # volume v_i yields Additional file 1 Eqs. S5-S9 identically).
    # =================================================================
    d/dt(a_brain) <- q_brain * (c_arterial - c_brain / kp_brain)
    d/dt(a_gonads) <- q_gonads * (c_arterial - c_gonads / kp_gonads)
    d/dt(a_slowly_perfused) <- q_slowly_perfused *
      (c_arterial - c_slowly_perfused / kp_slowly_perfused)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused *
      (c_arterial - c_rapidly_perfused / kp_rapidly_perfused)
    d/dt(a_liver) <- q_liver * (c_arterial - c_liver / kp_liver) +
      q_gonads * (c_gonads / kp_gonads - c_liver / kp_liver) +
      q_rapidly_perfused * (c_rapidly_perfused / kp_rapidly_perfused - c_liver / kp_liver) -
      cl_metabolic * (c_liver / kp_liver)
    d/dt(a_arterial) <- alpha_gill * q_gill * c_water -
      q_cardiac * (c_arterial - c_venous)
    d/dt(a_venous) <- -alpha_gill * (q_gill / pbw) * c_venous -
      q_liver * (c_venous - c_liver / kp_liver) -
      q_gonads * (c_venous - c_liver / kp_liver) -
      q_rapidly_perfused * (c_venous - c_liver / kp_liver) -
      q_slowly_perfused * (c_venous - c_slowly_perfused / kp_slowly_perfused) -
      q_brain * (c_venous - c_brain / kp_brain)

    # Primary systemic concentration output (arterial blood, umol/L = uM).
    # Deterministic PBTK model: no fitted IIV or residual-error model.
    Cc <- c_arterial
  })
}
