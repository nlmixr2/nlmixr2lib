Jonsdottir_2025_diclofenac <- function() {
  description <- paste(
    "Ex vivo (porcine ear skin, Franz diffusion cell). Four-layer 1-D Fickian",
    "diffusion model of transdermal diclofenac sodium permeation across the",
    "donor compartment (DC), stratum corneum (SC), remaining viable skin (RS),",
    "and stirred PBS receptor compartment (RC) (Jonsdottir 2025, Case 2 final",
    "four-layer model). The source paper solved the 1-D diffusion PDE with",
    "interfacial partitioning (P1, P2, P3) and RS-RC mass-transfer resistance",
    "(K3) by finite elements in MATLAB and calibrated the five unknown",
    "permeation parameters by nonlinear least-squares against receptor",
    "concentration profiles over 51.5 h and endpoint tape-stripping and skin",
    "extraction masses. Here the spatial PDE is encoded by the method of lines",
    "into 5 equal SC slabs (sc_slab1..sc_slab5, 7 um each across 35 um) and 20",
    "equal RS slabs (rs_slab1..rs_slab20, 48.25 um each across 965 um), paired",
    "with well-mixed donor and receptor compartments (27 ODE states total).",
    "Dosing: apply the donor drug mass (5 mg, corresponding to 1 mL of 5 mg/mL",
    "diclofenac sodium solution) as a bolus into the donor compartment at t = 0.",
    "Deterministic model: no between-sample variability or residual error was",
    "estimated."
  )
  reference <- paste(
    "Jonsdottir F, Finsen OI, Snorradottir BS, Sigurdsson S.",
    "A Four-Layer Numerical Model for Transdermal Drug Delivery: Parameter",
    "Optimization and Experimental Validation Using a Franz Diffusion Cell.",
    "Pharmaceutics. 2025;17(10):1333. doi:10.3390/pharmaceutics17101333.",
    "PMID: 41155968. PMCID: PMC12567396.",
    "Model: Section 2.2 Eqs 1-5; final four-layer estimates (Case 2): Table 3;",
    "reduced three-layer baseline (Case 1, P2 = 1): Table 2; endpoint data:",
    "Table 1 and Figures 3-4. Experimental setup and 70-strip SC depth from",
    "Jonsdottir F et al., Pharmaceutics. 2022;14(9):1880",
    "(doi:10.3390/pharmaceutics14091880, PMCID: PMC9505649).",
    sep = " "
  )
  vignette <- "Jonsdottir_2025_diclofenac"
  paper_specific_parameters <- c(
    "area_exp",
    "diffusion_coefficient_viable_skin",
    "ldiffusion_coefficient_stratum_corneum",
    "lperm_rs_rc",
    "lpartition_rs_sc",
    "thickness_stratum_corneum",
    "thickness_viable_skin"
  )
  units <- list(
    time = "h",
    dosing = "mg",
    amount = "mg",
    concentration = "mg/cm^3"
  )
  dosing <- c("donor")
  paper_specific_compartments <- c("donor", "receptor")

  covariateData <- list()

  compartmentData <- list(
    donor = list(analyte = "diclofenac", units = "mg", specimen = "administration site", verified = TRUE),
    sc_slab1 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    sc_slab2 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    sc_slab3 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    sc_slab4 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    sc_slab5 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab1 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab2 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab3 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab4 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab5 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab6 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab7 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab8 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab9 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab10 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab11 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab12 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab13 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab14 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab15 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab16 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab17 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab18 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab19 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    rs_slab20 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    receptor = list(analyte = "diclofenac", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "ex vivo (porcine ear skin)",
    n_studies = 1L,
    system = paste(
      "Franz diffusion cell: orifice diameter 0.9 cm (exposure area 0.64 cm^2),",
      "donor chamber volume 1 mL, receptor chamber volume 12 mL degassed PBS",
      "(pH 7.4) maintained at 32 +/- 1 degC and magnetically stirred (Section 2.1)."
    ),
    tissue = paste(
      "Dermatomed porcine ear skin, nominal total thickness 1 mm (0.10 cm);",
      "stratum corneum (SC) thickness 0.0035 cm (35 um) and remaining viable",
      "skin (RS: viable epidermis, dermis, residual subcutaneous fat) thickness",
      "0.0965 cm (965 um) (Section 2.1, Figures 3-4, and ref 9)."
    ),
    dose_range = paste(
      "1 mL of 5 mg/mL diclofenac sodium aqueous solution (5 mg total) applied",
      "to the donor compartment at t = 0 and sealed against evaporation (Section 2.1)."
    ),
    sampling = paste(
      "Receptor samples (200 uL, replaced with fresh PBS) collected over 51.5 h",
      "and quantified by HPLC; at 51.5 h, 70 sequential adhesive tape strips",
      "quantified SC drug mass, followed by extraction of remaining skin (RS)",
      "and donor assay (Section 2.1, Table 1)."
    ),
    disease_state = "not applicable (healthy ex vivo porcine ear skin)",
    regions = "Iceland (Reykjavik)",
    notes = paste(
      "Replicate count is not reported in Jonsdottir 2025; Table 1 gives mean",
      "endpoint drug masses at 51.5 h (donor 1.41 mg, SC 0.0140 mg, RS 0.280 mg,",
      "receptor 3.29 mg) and Figures 3a/4a plot mean +/- SD receptor",
      "concentrations. Parameters in ini() are the Case 2 final four-layer",
      "nonlinear least-squares estimates (Table 3, MATLAB lsqnonlin weighted",
      "fit); no parameter standard errors, between-sample variability, or",
      "residual error SD were reported."
    )
  )

  ini({
    # Estimated permeation parameters for Case 2 (final four-layer model,
    # Table 3); estimated on the linear scale by MATLAB lsqnonlin and stored
    # log-transformed here for positivity.
    ldiffusion_coefficient_stratum_corneum <- log(1.49e-4); label("Diffusion coefficient in stratum corneum D_SC (cm^2/h)") # Table 3: Diffusion coefficient D_SC = 1.49 x 10^-4 cm^2/h
    lkp_stratum_corneum_donor <- log(4.84); label("Partition coefficient at DC-SC interface P_1 (unitless)") # Table 3: Partition coefficient P_1 = 4.84
    lpartition_rs_sc <- log(0.96); label("Partition coefficient at SC-RS interface P_2 (unitless)") # Table 3: Partition coefficient P_2 = 0.96
    lkp_viable_skin_receptor <- log(0.111); label("Partition coefficient at RS-RC interface P_3 (unitless)") # Table 3: Partition coefficient P_3 = 0.111
    lperm_rs_rc <- log(0.043); label("Mass transfer coefficient at RS-RC interface K_3 (cm/h)") # Table 3: Mass transfer coefficient K_3 = 0.043 cm/h

    # Experimentally measured diffusivity and Franz cell / skin geometry
    diffusion_coefficient_viable_skin <- fixed(1.80e-3); label("Measured diffusion coefficient in remaining skin D_RS (cm^2/h)") # Table 3 (and Table 2): Diffusion coefficient D_RS (measured) = 1.80 x 10^-3 cm^2/h [ref 9]
    area_exp <- fixed(0.64); label("Franz diffusion cell skin exposure area (cm^2)") # Section 2.1: orifice diameter 0.9 cm, exposure area 0.64 cm^2
    v_donor <- fixed(1.0); label("Donor chamber volume (cm^3)") # Section 2.1: donor chamber volume 1 mL = 1 cm^3
    v_receptor <- fixed(12.0); label("Receptor chamber PBS volume (cm^3)") # Section 2.1: receptor chamber volume 12 mL = 12 cm^3
    # Non-paper-text provenance: SC thickness is not printed in Jonsdottir 2025
    # prose/tables; reconstructed from Figures 3b-c & 4b-c (M_SC = 0.014 mg,
    # mean C_SC = 6.29 mg/cm^3, A = 0.64 cm^2 => 0.00348 cm) and matches the
    # 70-strip SC depth in the cited experimental paper Jonsdottir 2022 [ref 9,
    # PMC9505649]: 70 strips x 0.5 um = 0.0035 cm.
    thickness_stratum_corneum <- fixed(0.0035); label("Stratum corneum thickness; reconstructed from Figs 3-4 and ref 9 (cm)") # Reconstructed from Figs 3b-c & 4b-c and Jonsdottir 2022 [ref 9, PMC9505649]: 0.0035 cm (35 um)
    thickness_viable_skin <- fixed(0.0965); label("Remaining viable skin thickness, 0.10 cm total minus SC (cm)") # Section 2.1 nominal skin thickness 1 mm (0.10 cm, Figs 3b & 4b) minus h_sc = 0.0035 cm
  })

  model({
    # 1. Permeation parameters
    diffusion_coefficient_stratum_corneum <- exp(ldiffusion_coefficient_stratum_corneum)
    kp_stratum_corneum_donor <- exp(lkp_stratum_corneum_donor)
    partition_rs_sc <- exp(lpartition_rs_sc)
    kp_viable_skin_receptor <- exp(lkp_viable_skin_receptor)
    perm_rs_rc <- exp(lperm_rs_rc)

    # 2. Method-of-lines spatial grid (5 equal SC slabs, 20 equal RS slabs)
    dx_sc <- thickness_stratum_corneum / 5
    dx_rs <- thickness_viable_skin / 20
    v_sc_slab <- area_exp * dx_sc
    v_rs_slab <- area_exp * dx_rs

    # 3. Slab and chamber concentrations (mg/cm^3 = mg/mL)
    C_donor <- donor / v_donor
    C_receptor <- receptor / v_receptor

    c_sc1 <- sc_slab1 / v_sc_slab
    c_sc2 <- sc_slab2 / v_sc_slab
    c_sc3 <- sc_slab3 / v_sc_slab
    c_sc4 <- sc_slab4 / v_sc_slab
    c_sc5 <- sc_slab5 / v_sc_slab

    c_rs1 <- rs_slab1 / v_rs_slab
    c_rs2 <- rs_slab2 / v_rs_slab
    c_rs3 <- rs_slab3 / v_rs_slab
    c_rs4 <- rs_slab4 / v_rs_slab
    c_rs5 <- rs_slab5 / v_rs_slab
    c_rs6 <- rs_slab6 / v_rs_slab
    c_rs7 <- rs_slab7 / v_rs_slab
    c_rs8 <- rs_slab8 / v_rs_slab
    c_rs9 <- rs_slab9 / v_rs_slab
    c_rs10 <- rs_slab10 / v_rs_slab
    c_rs11 <- rs_slab11 / v_rs_slab
    c_rs12 <- rs_slab12 / v_rs_slab
    c_rs13 <- rs_slab13 / v_rs_slab
    c_rs14 <- rs_slab14 / v_rs_slab
    c_rs15 <- rs_slab15 / v_rs_slab
    c_rs16 <- rs_slab16 / v_rs_slab
    c_rs17 <- rs_slab17 / v_rs_slab
    c_rs18 <- rs_slab18 / v_rs_slab
    c_rs19 <- rs_slab19 / v_rs_slab
    c_rs20 <- rs_slab20 / v_rs_slab

    # 4. Diffusive resistances (h/cm) and interface conductances (cm/h),
    #    incorporating quasi-equilibrium partitioning at DC-SC (Eq 5, K1 -> inf)
    #    and SC-RS (Eq 5, K2 -> inf), and finite resistance K3 at RS-RC (Eq 3).
    r_sc_half <- dx_sc / (2 * diffusion_coefficient_stratum_corneum)
    r_rs_half <- dx_rs / (2 * diffusion_coefficient_viable_skin)

    g_dc_sc <- 1 / r_sc_half
    g_sc <- diffusion_coefficient_stratum_corneum / dx_sc
    g_sc_rs <- 1 / (r_sc_half + r_rs_half / partition_rs_sc)
    g_rs <- diffusion_coefficient_viable_skin / dx_rs
    g_rs_rc <- 1 / (r_rs_half + 1 / perm_rs_rc)

    # 5. Inter-slab and interfacial mass fluxes (mg/h)
    f_dc_sc <- area_exp * g_dc_sc * (kp_stratum_corneum_donor * C_donor - c_sc1)

    f_sc1_2 <- area_exp * g_sc * (c_sc1 - c_sc2)
    f_sc2_3 <- area_exp * g_sc * (c_sc2 - c_sc3)
    f_sc3_4 <- area_exp * g_sc * (c_sc3 - c_sc4)
    f_sc4_5 <- area_exp * g_sc * (c_sc4 - c_sc5)

    f_sc_rs <- area_exp * g_sc_rs * (c_sc5 - c_rs1 / partition_rs_sc)

    f_rs1_2 <- area_exp * g_rs * (c_rs1 - c_rs2)
    f_rs2_3 <- area_exp * g_rs * (c_rs2 - c_rs3)
    f_rs3_4 <- area_exp * g_rs * (c_rs3 - c_rs4)
    f_rs4_5 <- area_exp * g_rs * (c_rs4 - c_rs5)
    f_rs5_6 <- area_exp * g_rs * (c_rs5 - c_rs6)
    f_rs6_7 <- area_exp * g_rs * (c_rs6 - c_rs7)
    f_rs7_8 <- area_exp * g_rs * (c_rs7 - c_rs8)
    f_rs8_9 <- area_exp * g_rs * (c_rs8 - c_rs9)
    f_rs9_10 <- area_exp * g_rs * (c_rs9 - c_rs10)
    f_rs10_11 <- area_exp * g_rs * (c_rs10 - c_rs11)
    f_rs11_12 <- area_exp * g_rs * (c_rs11 - c_rs12)
    f_rs12_13 <- area_exp * g_rs * (c_rs12 - c_rs13)
    f_rs13_14 <- area_exp * g_rs * (c_rs13 - c_rs14)
    f_rs14_15 <- area_exp * g_rs * (c_rs14 - c_rs15)
    f_rs15_16 <- area_exp * g_rs * (c_rs15 - c_rs16)
    f_rs16_17 <- area_exp * g_rs * (c_rs16 - c_rs17)
    f_rs17_18 <- area_exp * g_rs * (c_rs17 - c_rs18)
    f_rs18_19 <- area_exp * g_rs * (c_rs18 - c_rs19)
    f_rs19_20 <- area_exp * g_rs * (c_rs19 - c_rs20)

    f_rs_rc <- area_exp * g_rs_rc * (c_rs20 - C_receptor / kp_viable_skin_receptor)

    # 6. Mass-balance ODE system (mg/h); Eq 1 discretized by method of lines
    #    with zero-flux outer boundaries (Figure 2).
    d/dt(donor) <- -f_dc_sc

    d/dt(sc_slab1) <- f_dc_sc - f_sc1_2
    d/dt(sc_slab2) <- f_sc1_2 - f_sc2_3
    d/dt(sc_slab3) <- f_sc2_3 - f_sc3_4
    d/dt(sc_slab4) <- f_sc3_4 - f_sc4_5
    d/dt(sc_slab5) <- f_sc4_5 - f_sc_rs

    d/dt(rs_slab1) <- f_sc_rs - f_rs1_2
    d/dt(rs_slab2) <- f_rs1_2 - f_rs2_3
    d/dt(rs_slab3) <- f_rs2_3 - f_rs3_4
    d/dt(rs_slab4) <- f_rs3_4 - f_rs4_5
    d/dt(rs_slab5) <- f_rs4_5 - f_rs5_6
    d/dt(rs_slab6) <- f_rs5_6 - f_rs6_7
    d/dt(rs_slab7) <- f_rs6_7 - f_rs7_8
    d/dt(rs_slab8) <- f_rs7_8 - f_rs8_9
    d/dt(rs_slab9) <- f_rs8_9 - f_rs9_10
    d/dt(rs_slab10) <- f_rs9_10 - f_rs10_11
    d/dt(rs_slab11) <- f_rs10_11 - f_rs11_12
    d/dt(rs_slab12) <- f_rs11_12 - f_rs12_13
    d/dt(rs_slab13) <- f_rs12_13 - f_rs13_14
    d/dt(rs_slab14) <- f_rs13_14 - f_rs14_15
    d/dt(rs_slab15) <- f_rs14_15 - f_rs15_16
    d/dt(rs_slab16) <- f_rs15_16 - f_rs16_17
    d/dt(rs_slab17) <- f_rs16_17 - f_rs17_18
    d/dt(rs_slab18) <- f_rs17_18 - f_rs18_19
    d/dt(rs_slab19) <- f_rs18_19 - f_rs19_20
    d/dt(rs_slab20) <- f_rs19_20 - f_rs_rc

    d/dt(receptor) <- f_rs_rc

    # 7. Layer masses (mg) and interface concentrations (mg/cm^3) for validation
    M_sc <- sc_slab1 + sc_slab2 + sc_slab3 + sc_slab4 + sc_slab5
    M_rs <- rs_slab1 + rs_slab2 + rs_slab3 + rs_slab4 + rs_slab5 +
      rs_slab6 + rs_slab7 + rs_slab8 + rs_slab9 + rs_slab10 +
      rs_slab11 + rs_slab12 + rs_slab13 + rs_slab14 + rs_slab15 +
      rs_slab16 + rs_slab17 + rs_slab18 + rs_slab19 + rs_slab20
    C_sc_mean <- M_sc / (area_exp * thickness_stratum_corneum)
    C_rs_mean <- M_rs / (area_exp * thickness_viable_skin)

    C_sc_left <- kp_stratum_corneum_donor * C_donor
    C_sc_right <- ((2 * diffusion_coefficient_stratum_corneum / dx_sc) * c_sc5 + (2 * diffusion_coefficient_viable_skin / dx_rs) * c_rs1) /
      (2 * diffusion_coefficient_stratum_corneum / dx_sc + 2 * diffusion_coefficient_viable_skin * partition_rs_sc / dx_rs)
    C_rs_left <- partition_rs_sc * C_sc_right
    C_rs_right <- c_rs20 - (f_rs_rc / area_exp) * r_rs_half
  })
}
