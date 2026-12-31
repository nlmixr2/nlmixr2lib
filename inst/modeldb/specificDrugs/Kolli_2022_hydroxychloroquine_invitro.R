Kolli_2022_hydroxychloroquine_invitro <- function() {
  description <- paste(
    "In vitro (3D organotypic human bronchial epithelial cells, HBEC, at the",
    "air-liquid interface). Mechanistic 5-compartment ion-trapping and P-gp",
    "efflux transport model of aerosolized hydroxychloroquine (HCQ) across",
    "primary HBEC inserts (apical mucus, periciliary layer, cytosol, nested",
    "lysosomes, and basolateral medium). Passive transport uses the Trapp",
    "diprotic-base Fick plus Nernst-Planck formalism with dynamic lysosomal",
    "pH buffering; active apical efflux uses Michaelis-Menten P-gp kinetics",
    "acting on the unbound neutral cytosolic fraction. Unit conversions from",
    "the source SI tables (Trapp permeability m/s to cm/min by x6000, mucus",
    "diffusivity cm^2/s to cm^2/min by x60, lysosome diameter m to cm by",
    "x100, and buffering capacity mM to ng/mL) are applied explicitly.",
    "Deterministic typical-value model: no IIV or residual error reported.",
    "Companion models: Kolli_2022_chloroquine_mouse_ipml,",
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
    "PMCID PMC8821864. In-vitro HBEC equations are Eqs. 1-17; parameters",
    "are Tables I-II; aerosol deposited doses are Table SII; validation",
    "targets are Figure 4 and Figure S11.",
    sep = " "
  )
  vignette <- "Kolli_2022_chloroquine_hydroxychloroquine"
  paper_specific_parameters <- c(
    "logkow",
    "offset_logkow_diffusion",
    "dc_mucus",
    "d_lys",
    "w_cell",
    "l_cell",
    "ion_str",
    "cov_cyt",
    "cov_lys",
    "buffer_capacity_lysosome",
    "t_muc",
    "t_pcl",
    "t_cyt",
    "ph_pcl",
    "ph_cyt",
    "ph_bas",
    "ph_lys0"
  )

  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  dosing <- "mucus"

  paper_specific_compartments <- c(
    "mucus",
    "pcl",
    "cytosol",
    "lysosome",
    "basal"
  )

  compartmentData <- list(
    mucus = list(
      analyte = "hydroxychloroquine",
      units = "ug",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    pcl = list(
      analyte = "hydroxychloroquine",
      units = "ug",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    cytosol = list(
      analyte = "hydroxychloroquine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    lysosome = list(
      analyte = "hydroxychloroquine",
      units = "ug",
      specimen = "endosome",
      verified = TRUE
    ),
    basal = list(
      analyte = "hydroxychloroquine",
      units = "ug",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (3D organotypic primary human bronchial epithelial cells, HBEC)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Primary human bronchial epithelial cells cultured at air-liquid interface (0.33 cm^2 insert)",
    dose_range = "Vitrocell thermal aerosol deposition: 25 puffs (7.99 ug), 50 puffs (15.9 ug), 100 puffs (28.3 ug) HCQ",
    notes = "Three technical replicates per exposure level; basolateral medium sampled at 1, 2, and 24 h and apical surface at 24 h (Table SII, Figure 4)."
  )

  ini({
    # Physicochemical properties of HCQ (Table I)
    pka1 <- fixed(9.67); label("First basic dissociation constant pKa1 (unitless)") # Table I row 'HCQ'
    pka2 <- fixed(8.27); label("Second basic dissociation constant pKa2 (unitless)") # Table I row 'HCQ'
    logkow <- fixed(3.84); label("Log octanol-water partition coefficient logKow (unitless)") # Table I row 'HCQ'
    offset_logkow_diffusion <- fixed(6.8); label("Relative diffusivity factor delta_s (unitless)") # Table I row 'HCQ', optimized to MacIntyre et al. [79]
    dc_mucus <- fixed(6.42e-11); label("Mucus diffusion coefficient DC (cm^2/s)") # Table I row 'HCQ', calculated via Eq. 17
    mw_hcq <- fixed(335.87); label("Molecular weight of hydroxychloroquine free base (g/mol)") # Standard MW matching Fig. 10 uM-to-ng/mL conversion (242 ng/mL = 0.72 uM)

    # Ion-trapping cell and lysosome properties (Table I)
    d_lys <- fixed(0.5e-6); label("Lysosome diameter (m)") # Table I row 'Lysosome' [79]
    w_cell <- fixed(0.95); label("Cell and lysosome water fraction W (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    l_cell <- fixed(0.05); label("Cell and lysosome lipid fraction L (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    ion_str <- fixed(0.3); label("Cytosolic and lysosomal ionic strength Io (mol/L)") # Table I rows 'Cell' and 'Lysosome' [5]
    cov_cyt <- fixed(-70); label("Cell membrane potential E_cyt (mV)") # Table I row 'Cell' [5]
    cov_lys <- fixed(100); label("Lysosomal membrane potential E_lys (mV)") # Table I row 'Lysosome' [5]
    buffer_capacity_lysosome <- fixed(46); label("Lysosomal buffering capacity beta (mM)") # Table I row 'Lysosome' [25]

    # HBEC insert geometry, pH, and P-gp kinetics (Table II)
    t_muc <- fixed(3e-4); label("Apical mucus layer thickness T_muc (cm)") # Table II, measured
    t_pcl <- fixed(4e-4); label("Periciliary layer thickness T_pcl (cm)") # Table II, measured
    t_cyt <- fixed(40e-4); label("Cytosol layer thickness T_cyt (cm)") # Table II, measured
    v_bas <- fixed(0.25); label("Basolateral compartment volume V_bas (mL)") # Table II, measured
    v_lys_pct <- fixed(8); label("Lysosomal volume as percentage of cellular volume (%)") # Table II [39]
    sainsert <- fixed(0.33); label("Transwell insert surface area SA_insert (cm^2)") # Table II, measured
    ph_pcl <- fixed(7.2); label("Periciliary layer pH (unitless)") # Table II [37]
    ph_cyt <- fixed(7.2); label("Cytosol pH (unitless)") # Table II
    ph_bas <- fixed(7.4); label("Basolateral medium pH (unitless)") # Table II
    ph_lys0 <- fixed(4.7); label("Initial lysosomal pH (unitless)") # Table II [79]
    vmax_pgp <- fixed(4.2e6); label("P-gp efflux maximum transport rate Vmax_pgp (ng/cm^2/min)") # Table II [26]
    km_pgp <- fixed(3.86e3); label("P-gp efflux Michaelis constant Km_pgp (ng/mL)") # Table II [26]
  })

  model({
    # Physical constants (SI units: Faraday C/mol, R J/mol/K, Temp K)
    faraday <- 96485.33212
    rgas <- 8.314462618
    temp_k <- 310.15

    # Unit conversions: DC cm^2/s -> cm^2/min; P m/s -> cm/min (x6000);
    # lysosome diameter m -> cm (x100); buffering capacity mM -> ng/mL
    dc_min <- dc_mucus * 60
    p_scale <- 6000
    d_lys_cm <- d_lys * 100
    beta_ngml <- buffer_capacity_lysosome * mw_hcq * 1000

    # Compartment volumes (mL = cm^3) and total spherical lysosome surface area (cm^2)
    v_muc <- t_muc * sainsert
    v_pcl <- t_pcl * sainsert
    v_cell_total <- t_cyt * sainsert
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

    # Nernst-Planck factors (Eq. 1; potentials converted mV -> V)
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

    # Aqueous outside fractions in PCL and basal medium (Eqs. 4-5)
    d1_pcl <- 10^(pka1 - ph_pcl)
    d2_pcl <- 10^((pka1 - ph_pcl) + (pka2 - ph_pcl))
    fn_pcl <- 1 / (1 + d1_pcl + d2_pcl)
    fd1_pcl <- fn_pcl * d1_pcl
    fd2_pcl <- fn_pcl * d2_pcl

    d1_bas <- 10^(pka1 - ph_bas)
    d2_bas <- 10^((pka1 - ph_bas) + (pka2 - ph_bas))
    fn_bas <- 1 / (1 + d1_bas + d2_bas)
    fd1_bas <- fn_bas * d1_bas
    fd2_bas <- fn_bas * d2_bas

    # Cytosolic neutral and ionic fractions accounting for water, lipid, and ionic activity (Eqs. 2-5)
    d1_cyt <- 10^(pka1 - ph_cyt)
    d2_cyt <- 10^((pka1 - ph_cyt) + (pka2 - ph_cyt))
    fn_cyt <- 1 / (w_cell / gamma_n + kn / gamma_n +
      d1_cyt * (w_cell + kd1) / gamma_d1 +
      d2_cyt * (w_cell + kd2) / gamma_d2)
    fd1_cyt <- fn_cyt * d1_cyt
    fd2_cyt <- fn_cyt * d2_cyt

    # Directional permeability-weighted transfer coefficients (cm/min)
    j_pcl_cyt <- fn_pcl * pn + fd1_pcl * pd1 * n_in_c1 + fd2_pcl * pd2 * n_in_c2
    j_cyt_pcl <- fn_cyt * pn + fd1_cyt * pd1 * n_out_c1 + fd2_cyt * pd2 * n_out_c2
    j_bas_cyt <- fn_bas * pn + fd1_bas * pd1 * n_in_c1 + fd2_bas * pd2 * n_in_c2
    j_cyt_bas <- j_cyt_pcl
    j_cyt_lys <- fn_cyt * pn + fd1_cyt * pd1 * n_in_l1 + fd2_cyt * pd2 * n_in_l2

    # State amounts (ug) -> concentrations (ng/mL; 1 ug/mL = 1000 ng/mL)
    C_mucus <- mucus * 1000 / v_muc
    C_pcl <- pcl * 1000 / v_pcl
    C_cytosol <- cytosol * 1000 / v_cyt
    C_lysosome <- lysosome * 1000 / v_lys
    C_basal <- basal * 1000 / v_bas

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
    # Mucus-PCL diffusion uses T_muc in both equations to conserve mass (per Supplement 1 code)
    flux_muc_pcl <- (dc_min * sainsert / t_muc) * (C_mucus - C_pcl)
    flux_pcl_cyt <- sainsert * (j_pcl_cyt * C_pcl - j_cyt_pcl * C_cytosol)
    flux_bas_cyt <- sainsert * (j_bas_cyt * C_basal - j_cyt_bas * C_cytosol)
    flux_cyt_lys <- sa_lys * (j_cyt_lys * C_cytosol - j_lys_cyt * C_lysosome)
    flux_pgp <- vmax_pgp * sainsert * (fn_cyt * C_cytosol) / (km_pgp + fn_cyt * C_cytosol)

    # ODEs for drug amounts (ug) equivalent to Eqs. 12-16
    d/dt(mucus) <- -flux_muc_pcl * 1e-3
    d/dt(pcl) <- (flux_muc_pcl - flux_pcl_cyt + flux_pgp) * 1e-3
    d/dt(cytosol) <- (flux_pcl_cyt + flux_bas_cyt - flux_cyt_lys - flux_pgp) * 1e-3
    d/dt(lysosome) <- flux_cyt_lys * 1e-3
    d/dt(basal) <- -flux_bas_cyt * 1e-3

    # Primary output: basolateral concentration (ng/mL); deterministic (no residual error)
    Cc <- C_basal
  })
}
