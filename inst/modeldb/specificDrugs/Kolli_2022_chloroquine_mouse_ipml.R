Kolli_2022_chloroquine_mouse_ipml <- function() {
  description <- paste(
    "Ex vivo (isolated perfused mouse lung, IPML). Mechanistic 6-compartment",
    "ion-trapping and P-gp efflux transport model of aerosolized chloroquine",
    "(CQ) across the mouse pulmonary alveolar barrier (surfactant, cytosol,",
    "nested lysosomes, interstitial space, vascular space, and recirculating",
    "perfusate reservoir). Passive transport uses the Trapp diprotic-base Fick",
    "plus Nernst-Planck formalism with dynamic lysosomal pH buffering; active",
    "apical efflux includes both rodent P-gp variants (set vmax_pgp1 and",
    "vmax_pgp2 to 0 for P-gp knockout IPML). Unit conversions from the source",
    "SI tables (Trapp permeability m/s to cm/min by x6000, lysosome diameter",
    "m to cm by x100, and buffering capacity mM to ng/mL) are applied",
    "explicitly. Deterministic typical-value model: no IIV or residual error",
    "reported. Companion models: Kolli_2022_hydroxychloroquine_invitro,",
    "Kolli_2022_chloroquine_pbpk, Kolli_2022_hydroxychloroquine_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Kolli AR, Zivkovic Semren T, Bovard D, Majeed S, van der Toorn M,",
    "Scheuner S, Guy P, Kuczaj A, Mazurov A, Frentzel S, Calvino-Martin F,",
    "Ivanov N, O'Mullane J, Peitsch MC, Hoeng J. Pulmonary Delivery of",
    "Aerosolized Chloroquine and Hydroxychloroquine to Treat COVID-19: In",
    "Vitro Experimentation to Human Dosing Predictions. AAPS J.",
    "2022;24(1):33. doi:10.1208/s12248-021-00666-x. PMID 35132508.",
    "PMCID PMC8821864. Ex-vivo IPML equations are Eqs. 1-11 and 18-23;",
    "parameters are Tables I-II; experimental data are from Price et al.",
    "[26]; validation target is Figure 5.",
    sep = " "
  )
  vignette <- "Kolli_2022_chloroquine_hydroxychloroquine"
  paper_specific_parameters <- c(
    "logkow",
    "offset_logkow_diffusion",
    "d_lys",
    "w_cell",
    "l_cell",
    "ion_str",
    "cov_cyt",
    "cov_lys",
    "buffer_capacity_lysosome",
    "t_muc",
    "t_tissue",
    "sa_pa",
    "ph_muc",
    "ph_cyt",
    "ph_lys0",
    "ph_inter"
  )

  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  dosing <- "surfactant"

  paper_specific_compartments <- c(
    "surfactant",
    "cytosol",
    "lysosome",
    "interstitial",
    "vascular",
    "reservoir"
  )

  compartmentData <- list(
    surfactant = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    cytosol = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    lysosome = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "endosome",
      verified = TRUE
    ),
    interstitial = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    vascular = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "culture medium",
      verified = TRUE
    ),
    reservoir = list(
      analyte = "chloroquine",
      units = "ug",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (ex vivo isolated perfused mouse lung, IPML; P-gp wild-type and mdr knockout)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Ex vivo isolated perfused mouse lung (P-gp wild-type vs P-gp knockout from Price et al. [26])",
    dose_range = "Aerosolized chloroquine deposited in pulmonary alveolar surfactant (80% deposition fraction; 30-min recirculation)",
    notes = "Recirculating perfusate reservoir volume 10 mL at 1 mL/min flow rate; pulmonary alveolar surface area 500 cm^2 (Table II, Figure 5)."
  )

  ini({
    # Physicochemical properties of CQ (Table I)
    pka1 <- fixed(9.4); label("First basic dissociation constant pKa1 (unitless)") # Table I row 'CQ' [59]
    pka2 <- fixed(8.2); label("Second basic dissociation constant pKa2 (unitless)") # Table I row 'CQ' [59]
    logkow <- fixed(4.89); label("Log octanol-water partition coefficient logKow (unitless)") # Table I row 'CQ' [59]
    offset_logkow_diffusion <- fixed(7.4); label("Relative diffusivity factor delta_s (unitless)") # Table I row 'CQ', optimized to MacIntyre et al. [79]
    mw_cq <- fixed(319.87); label("Molecular weight of chloroquine free base (g/mol)") # Standard MW matching Fig. 9 uM-to-ng/mL conversion (362 ng/mL = 1.13 uM)

    # Ion-trapping cell and lysosome properties (Table I)
    d_lys <- fixed(0.5e-6); label("Lysosome diameter (m)") # Table I row 'Lysosome' [79]
    w_cell <- fixed(0.95); label("Cell and lysosome water fraction W (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    l_cell <- fixed(0.05); label("Cell and lysosome lipid fraction L (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    ion_str <- fixed(0.3); label("Cytosolic and lysosomal ionic strength Io (mol/L)") # Table I rows 'Cell' and 'Lysosome' [5]
    cov_cyt <- fixed(-70); label("Cell membrane potential E_cyt (mV)") # Table I row 'Cell' [5]
    cov_lys <- fixed(100); label("Lysosomal membrane potential E_lys (mV)") # Table I row 'Lysosome' [5]
    buffer_capacity_lysosome <- fixed(46); label("Lysosomal buffering capacity beta (mM)") # Table I row 'Lysosome' [25]

    # IPML geometry, perfusate flow, pH, and P-gp kinetics (Table II)
    t_muc <- fixed(1e-5); label("Alveolar surfactant thickness T_muc (cm)") # Table II [80]
    t_tissue <- fixed(4e-4); label("Alveolar tissue layer thickness T_tissue (cm)") # Table II [29]
    v_res <- fixed(10); label("Perfusate reservoir volume V_res (mL)") # Table II [26]
    v_lys_pct <- fixed(0.1); label("Lysosomal volume as percentage of cellular volume (%)") # Table II [7]
    v_inter_pct <- fixed(33.6); label("Interstitial volume as percentage of total tissue volume (%)") # Table II [81]
    v_vas_pct <- fixed(18.5); label("Vascular volume as percentage of total tissue volume (%)") # Table II [82]
    q_pfr <- fixed(1); label("Perfusate flow rate Q_PFR (mL/min)") # Table II [26]
    sa_pa <- fixed(500); label("Pulmonary alveolar surface area SA_PA (cm^2)") # Table II [29]
    ph_muc <- fixed(7.0); label("Surfactant pH (unitless)") # Table II [41]
    ph_cyt <- fixed(7.0); label("Cytosol pH (unitless)") # Table II [42]
    ph_lys0 <- fixed(5.0); label("Initial lysosomal pH (unitless)") # Table II [5]
    ph_inter <- fixed(7.4); label("Interstitial pH (unitless)") # Table II
    vmax_pgp1 <- fixed(4e6); label("P-gp variant 1 maximum efflux rate Vmax_pgp1 (ng/cm^2/min)") # Table II [26]
    km_pgp1 <- fixed(2.75e3); label("P-gp variant 1 Michaelis constant Km_pgp1 (ng/mL)") # Table II [26]
    vmax_pgp2 <- fixed(5.44e6); label("P-gp variant 2 maximum efflux rate Vmax_pgp2 (ng/cm^2/min)") # Table II [26]
    km_pgp2 <- fixed(3.38e3); label("P-gp variant 2 Michaelis constant Km_pgp2 (ng/mL)") # Table II [26] (note Table V prints 3.68E3 for rodent PBPK)
  })

  model({
    # Physical constants (SI units)
    faraday <- 96485.33212
    rgas <- 8.314462618
    temp_k <- 310.15

    # Unit conversions: P m/s -> cm/min (x6000); d_lys m -> cm (x100); beta mM -> ng/mL
    p_scale <- 6000
    d_lys_cm <- d_lys * 100
    beta_ngml <- buffer_capacity_lysosome * mw_cq * 1000

    # Compartment volumes (mL = cm^3) and spherical lysosomal surface area (cm^2)
    v_muc <- t_muc * sa_pa
    v_tiss_total <- t_tissue * sa_pa
    v_inter <- v_tiss_total * (v_inter_pct / 100)
    v_vas <- v_tiss_total * (v_vas_pct / 100)
    v_cell_total <- v_tiss_total - v_inter - v_vas
    v_lys <- v_cell_total * (v_lys_pct / 100)
    v_cyt <- v_cell_total - v_lys
    sa_lys <- v_lys * 6 / d_lys_cm

    # Octanol-water partition coefficients, permeabilities (cm/min), and activity coefficients (Eqs. 6-10)
    kow <- 10^logkow
    kow_d1 <- 10^(logkow - 6.5)
    kow_d2 <- 10^(logkow - 13.0)

    pn <- 10^(logkow - offset_logkow_diffusion) * p_scale
    pd1 <- 10^(logkow - 6.5 - offset_logkow_diffusion) * p_scale
    pd2 <- 10^(logkow - 13.0 - offset_logkow_diffusion) * p_scale

    gamma_n <- 10^(0.3 * ion_str)
    gamma_d1 <- 10^(-0.5 * 1 * (sqrt(ion_str) / (1 + sqrt(ion_str)) - 0.3 * ion_str))
    gamma_d2 <- 10^(-0.5 * 4 * (sqrt(ion_str) / (1 + sqrt(ion_str)) - 0.3 * ion_str))

    kn <- 1.22 * l_cell * kow
    kd1 <- 1.22 * l_cell * kow_d1
    kd2 <- 1.22 * l_cell * kow_d2

    # Nernst-Planck factors (Eq. 1)
    nd1_c <- 1 * (cov_cyt / 1000) * faraday / (rgas * temp_k)
    nd2_c <- 2 * (cov_cyt / 1000) * faraday / (rgas * temp_k)
    n_in_c1 <- nd1_c / (exp(nd1_c) - 1)
    n_in_c2 <- nd2_c / (exp(nd2_c) - 1)
    n_out_c1 <- exp(nd1_c) * n_in_c1
    n_out_c2 <- exp(nd2_c) * n_in_c2

    nd1_l <- 1 * (cov_lys / 1000) * faraday / (rgas * temp_k)
    nd2_l <- 2 * (cov_lys / 1000) * faraday / (rgas * temp_k)
    n_in_l1 <- nd1_l / (exp(nd1_l) - 1)
    n_in_l2 <- nd2_l / (exp(nd2_l) - 1)
    n_out_l1 <- exp(nd1_l) * n_in_l1
    n_out_l2 <- exp(nd2_l) * n_in_l2

    # Aqueous outside fractions in surfactant and interstitial fluid (Eqs. 4-5)
    d1_muc <- 10^(pka1 - ph_muc)
    d2_muc <- 10^((pka1 - ph_muc) + (pka2 - ph_muc))
    fn_muc <- 1 / (1 + d1_muc + d2_muc)
    fd1_muc <- fn_muc * d1_muc
    fd2_muc <- fn_muc * d2_muc

    d1_int <- 10^(pka1 - ph_inter)
    d2_int <- 10^((pka1 - ph_inter) + (pka2 - ph_inter))
    fn_int <- 1 / (1 + d1_int + d2_int)
    fd1_int <- fn_int * d1_int
    fd2_int <- fn_int * d2_int

    # Cytosolic fractions (Eqs. 2-5)
    d1_cyt <- 10^(pka1 - ph_cyt)
    d2_cyt <- 10^((pka1 - ph_cyt) + (pka2 - ph_cyt))
    fn_cyt <- 1 / (w_cell / gamma_n + kn / gamma_n +
      d1_cyt * (w_cell + kd1) / gamma_d1 +
      d2_cyt * (w_cell + kd2) / gamma_d2)
    fd1_cyt <- fn_cyt * d1_cyt
    fd2_cyt <- fn_cyt * d2_cyt

    # Directional permeability-weighted transfer coefficients (cm/min)
    j_muc_cyt <- fn_muc * pn + fd1_muc * pd1 * n_in_c1 + fd2_muc * pd2 * n_in_c2
    j_cyt_muc <- fn_cyt * pn + fd1_cyt * pd1 * n_out_c1 + fd2_cyt * pd2 * n_out_c2
    j_out_cyt <- fn_int * pn + fd1_int * pd1 * n_in_c1 + fd2_int * pd2 * n_in_c2
    j_cyt_out <- j_cyt_muc
    j_cyt_lys <- fn_cyt * pn + fd1_cyt * pd1 * n_in_l1 + fd2_cyt * pd2 * n_in_l2

    # State amounts (ug) -> concentrations (ng/mL)
    C_surfactant <- surfactant * 1000 / v_muc
    C_cytosol <- cytosol * 1000 / v_cyt
    C_lysosome <- lysosome * 1000 / v_lys
    C_interstitial <- interstitial * 1000 / v_inter
    C_vascular <- vascular * 1000 / v_vas
    C_reservoir <- reservoir * 1000 / v_res

    # Dynamic lysosomal pH buffering (Eq. 11 with '+' sign per Supplement 1 code)
    ph_lys <- ph_lys0 + C_lysosome / beta_ngml
    d1_lys <- 10^(pka1 - ph_lys)
    d2_lys <- 10^((pka1 - ph_lys) + (pka2 - ph_lys))
    fn_lys <- 1 / (w_cell / gamma_n + kn / gamma_n +
      d1_lys * (w_cell + kd1) / gamma_d1 +
      d2_lys * (w_cell + kd2) / gamma_d2)
    fd1_lys <- fn_lys * d1_lys
    fd2_lys <- fn_lys * d2_lys
    j_lys_cyt <- fn_lys * pn + fd1_lys * pd1 * n_out_l1 + fd2_lys * pd2 * n_out_l2

    # Mass fluxes in ng/min, converted to ug/min via * 1e-3
    c_neu_cyt <- fn_cyt * C_cytosol
    flux_pgp <- sa_pa * (
      vmax_pgp1 * c_neu_cyt / (km_pgp1 + c_neu_cyt) +
      vmax_pgp2 * c_neu_cyt / (km_pgp2 + c_neu_cyt)
    )
    flux_cyt_muc <- sa_pa * (j_cyt_muc * C_cytosol - j_muc_cyt * C_surfactant)
    flux_int_cyt <- sa_pa * (j_out_cyt * C_interstitial - j_cyt_out * C_cytosol)
    flux_cyt_lys <- sa_lys * (j_cyt_lys * C_cytosol - j_lys_cyt * C_lysosome)
    flux_vas_int <- q_pfr * (C_vascular - C_interstitial)

    # ODEs for drug amounts (ug) equivalent to Eqs. 18-23
    d/dt(surfactant) <- (flux_cyt_muc + flux_pgp) * 1e-3
    d/dt(cytosol) <- (-flux_pgp - flux_cyt_muc - flux_cyt_lys + flux_int_cyt) * 1e-3
    d/dt(lysosome) <- flux_cyt_lys * 1e-3
    d/dt(interstitial) <- (flux_vas_int - flux_int_cyt) * 1e-3
    d/dt(vascular) <- (q_pfr * (C_reservoir - C_vascular) - flux_vas_int) * 1e-3
    d/dt(reservoir) <- (q_pfr * (C_vascular - C_reservoir)) * 1e-3

    # Primary output: perfusate reservoir concentration (ng/mL); deterministic
    Cc <- C_reservoir
  })
}
