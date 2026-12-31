Zekavat_2017_retinal_cholesterol_qsp <- function() {
  description <- paste(
    "QSP. In silico Retinal Cholesterol Dynamics (RCD) model for human outer",
    "retina physiology and dry age-related macular degeneration (AMD)",
    "(Zekavat 2017): 13 ODEs spanning three modules on a day time scale.",
    "Module 1 models rod outer segment (ROS) cholesterol turnover via a",
    "10-compartment disc transit chain (ros_ch1..ros_ch10, molecules/disc)",
    "with first-order transit (kt = 0.85 1/day), cholesterol efflux from",
    "compartments 2 to 10 (kout_ros = 0.19 1/day), and quasi-steady-state",
    "recycling governed by f_recycling = k2/(k1 + k2) (range 0 to 1;",
    "individual k1 and k2 were not estimated by the authors), yielding a",
    "steady-state cholesterol turnover flux KinCh of 0.97 to 5.84 pg/mm^2/min.",
    "Module 2 models systemic LDL-cholesterol delivery to the retinal pigment",
    "epithelium (RPE) via bidirectional transcytosis across the choroidal",
    "capillary (CC) endothelium into Bruch's membrane (ldl_brm, mg/dL, Eq.",
    "S3.2) and saturable LDLR-mediated uptake (Eq. S3.1), plus apical",
    "ABCA1-mediated transport (KinABCA1 = 6.73 pg/mm^2/min). Module 3 models",
    "basal RPE ABCA1 efflux (KoutABCA1 = KinABCA1/6.37) and macrophage ABCA1",
    "efflux into ApoA-I-cholesterol in Bruch's membrane (apoa1_ch_brm, mg/dL,",
    "Eq. S6.5) cleared across CC fenestrations, together with drusen thickness",
    "(drusen_height, um) driven by ApoB-cholesterol deposition (Eq. S8.1,",
    "0.7 to 4.2 um/year) and macrophage-mediated clearance (Eq. S9.2).",
    "Deterministic: no IIV or residual error is reported. Default ini() values",
    "hold ros_ch1..ros_ch10, ldl_brm, and apoa1_ch_brm at exact steady state",
    "with f_recycling = 0.5, c_ldl_cc = 100 mg/dL, p_out_in_ratio = 1,",
    "f_apob_dep = 1, c_retina_mac = 0 cells/mm^2, and h_drusen0 = 0 um.",
    sep = " "
  )
  reference <- paste(
    "Zekavat SM, Lu J, Maugeais C, Mazer NA (2017).",
    "An in silico model of retinal cholesterol dynamics (RCD model): insights",
    "into the pathophysiology of dry AMD.",
    "J Lipid Res 58(7):1325-1337. doi:10.1194/jlr.M074088.",
    "PMID: 28442497. PMCID: PMC5496031.",
    "Model equations (S1.1-S9.2) and parameter derivations are in the",
    "Supplementary Material (Sections S1-S10, Table S1, Table S9.1) and",
    "Tables 1-3 of the main article.",
    sep = " "
  )
  vignette <- "Zekavat_2017_retinal_cholesterol_qsp"

  paper_specific_compartments <- c(
    "ros_ch1",
    "ros_ch2",
    "ros_ch3",
    "ros_ch4",
    "ros_ch5",
    "ros_ch6",
    "ros_ch7",
    "ros_ch8",
    "ros_ch9",
    "ros_ch10",
    "ldl_brm",
    "apoa1_ch_brm",
    "drusen_height"
  )

  paper_specific_parameters <- c(
    "c_apoa1_brm",
    "c_ldl_cc",
    "c_retina_mac",
    "f_apob_dep",
    "f_ch_pl",
    "f_pl_rhod",
    "f_recycling",
    "la_disc",
    "lf_apical_basal",
    "ln_discs_cmt",
    "lsurface_density_rhodopsin",
    "lsurface_density_ros",
    "scale_vmax_mac",
    "lperm_ldl_choriocapillaris_influx",
    "ratio_perm_ldl_efflux_influx",
    "lperm_apoa1_choriocapillaris"
  )
  units <- list(
    time = "day",
    dosing = "pg",
    concentration = "mg/dL"
  )

  compartmentData <- list(
    ros_ch1 = list(
      analyte = "cholesterol (ROS disc transit compartment 1, newest discs)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch2 = list(
      analyte = "cholesterol (ROS disc transit compartment 2)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch3 = list(
      analyte = "cholesterol (ROS disc transit compartment 3)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch4 = list(
      analyte = "cholesterol (ROS disc transit compartment 4)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch5 = list(
      analyte = "cholesterol (ROS disc transit compartment 5)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch6 = list(
      analyte = "cholesterol (ROS disc transit compartment 6)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch7 = list(
      analyte = "cholesterol (ROS disc transit compartment 7)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch8 = list(
      analyte = "cholesterol (ROS disc transit compartment 8)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch9 = list(
      analyte = "cholesterol (ROS disc transit compartment 9)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ros_ch10 = list(
      analyte = "cholesterol (ROS disc transit compartment 10, oldest discs)",
      units = "molecules/disc",
      specimen = "retina",
      verified = TRUE
    ),
    ldl_brm = list(
      analyte = "LDL-cholesterol (Bruch's membrane)",
      units = "mg/dL",
      specimen = "retina",
      verified = TRUE
    ),
    apoa1_ch_brm = list(
      analyte = "ApoA-I-cholesterol (Bruch's membrane)",
      units = "mg/dL",
      specimen = "retina",
      verified = TRUE
    ),
    drusen_height = list(
      analyte = "drusen and basal linear deposit thickness (Bruch's membrane)",
      units = "um",
      specimen = "retina",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Healthy adult human outer retina (physiological cholesterol turnover)",
      "and dry age-related macular degeneration (AMD; drusen growth and",
      "macrophage-mediated drusen regression). No patient-level data were",
      "fitted directly.",
      sep = " "
    ),
    dose_range = paste(
      "No drug dosing. Scenario analyses vary fractional ROS cholesterol",
      "recycling (0 to 1), choroidal capillary LDL-cholesterol (0 to 200",
      "mg/dL), transcytosis permeability ratio P_out/P_in (0.1, 0.5, 1),",
      "macrophage density (0 to 5000 cells/mm^2), macrophage ABCA1 Vmax",
      "(0 to 10-fold of baseline 0.0579 pg/cell/min), and Bruch's membrane",
      "lipid-poor ApoA-I (0 to 10-fold of baseline 25 ug/mL).",
      sep = " "
    ),
    notes = paste(
      "Mechanistic QSP model parameterised from published literature across",
      "multiple species and in vitro assays: rhesus monkey ROS disc renewal",
      "(Young 1971, Table S1), bovine ROS disc lipid composition",
      "(Boesze-Battaglia 1989/1990, Table S1), murine ROS diameter (Nickell",
      "2007, Table S1), brain endothelial LDL transcytosis (Dehouck 1997, S2),",
      "RPE LDLR uptake (Hayes 1989, S3), human hepatic RCT and ApoB flux",
      "(Lu 2014, Maugeais 1996, S4/S7), mouse RPE ABCA1 polarity (Ananth 2014,",
      "S5), human macrophage ABCA1 efflux (S9), and human AMD sub-RPE",
      "leukocyte histology (Penfold 1985, Table S9.1) and serial OCT drusen",
      "regression (Ouyang 2013, S9). Parameter uncertainties (CV%) are",
      "reported in Tables 1-3 and Table S1.",
      sep = " "
    )
  )

  ini({
    # All parameters are calibrated or derived from published experimental data
    # (Tables 1-3, Table S1, Supplementary Material S1-S9), not estimated from
    # individual clinical data.

    # --- Module 1: ROS cholesterol turnover transit chain (Table 1, Table S1, S1)
    lkin_discs <- fixed(log(85)); label("Rate of new discs entering a rod outer segment (1/day)") # Table 1, Table S1: 85 (6%) discs/ROS/day
    ln_discs_cmt <- fixed(log(100)); label("Number of discs per ROS transit-chain compartment (unitless)") # S1 Eq S1.1 p. 2: 10 compartments x 100 discs = 1000 discs/ROS
    lkout_ros <- fixed(log(0.19)); label("First-order rate constant of cholesterol efflux from ROS compartments 2 to 10 (1/day)") # Table 1, S1 p. 3: 0.19 (34%) day^-1
    f_ch_pl <- fixed(0.3); label("Molar ratio of cholesterol to phospholipid in newly formed ROS discs (unitless)") # Table S1: 0.3 (17%) mol/mol
    f_pl_rhod <- fixed(72.3); label("Molar ratio of phospholipid to rhodopsin in ROS discs (unitless)") # Table S1: 72.3 (18%) mol/mol
    lsurface_density_rhodopsin <- fixed(log(29800)); label("Surface density of rhodopsin in the ROS disc membrane (molecules/um^2)") # Table S1: 29,800 (37%) molecules/um^2
    la_disc <- fixed(log(2.53)); label("Membrane surface area of a single ROS disc, two bilayers (um^2)") # Table S1: 2.53 (0%) um^2/disc
    lsurface_density_ros <- fixed(log(94000)); label("Surface density of rod outer segments in retinal tissue (1/mm^2)") # Table S1: 94,000 (20%) ROS/mm^2
    f_recycling <- fixed(0.5); label("Fractional cholesterol recycling from recyclable pool to RIS, k2/(k1+k2); range 0 to 1 (fraction)") # Table 1, Fig 5B: ranges 0 to 1; midpoint 0.5 default

    # --- Module 2: CC-to-RPE LDL-cholesterol delivery (Table 2, S2-S4) --------
    lperm_ldl_choriocapillaris_influx <- fixed(log(1.2e-7)); label("Effective permeability for luminal-to-abluminal LDL transcytosis across CC endothelium (cm/s)") # Table 2, S2 p. 6: 1.2e-7 (7%) cm/s
    ratio_perm_ldl_efflux_influx <- fixed(1); label("Ratio of abluminal-to-luminal to luminal-to-abluminal LDL permeability; range 0.1 to 1 (unitless)") # Table 2, Fig 6: PoutLDL/PinLDL in {0.1, 0.5, 1}
    lvmax_ldlr <- fixed(log(13.1)); label("Maximal LDLR-mediated cholesterol uptake flux per basal RPE area, downregulated state (pg/(mm^2*min))") # Table 2, S3 p. 7: 13.1 (50%) pg/mm^2/min
    lkm_ldlr <- fixed(log(5.4)); label("Michaelis constant for LDLR-mediated uptake as LDL-cholesterol concentration (mg/dL)") # Table 2, S3 p. 7: 5.4 (9%) mg/dL
    lh_brm <- fixed(log(3)); label("Physiological thickness of Bruch's membrane (um)") # S3 p. 7: h_BrM = 3 um
    c_ldl_cc <- fixed(100); label("LDL-cholesterol concentration in choroidal capillaries; normal physiological serum level (mg/dL)") # Results p. 1331: ~100 mg/dL; swept 0-200 mg/dL in Fig 6
    lkin_abca1 <- fixed(log(6.73)); label("ABCA1-mediated cholesterol transport flux from apical RPE to outer retina (pg/(mm^2*min))") # Table 2, S4 p. 7: 6.73 (50%) pg/mm^2/min

    # --- Module 3: RPE efflux, ApoA-I-Ch clearance, drusen growth & macrophage clearance (Table 3, S5-S9)
    lf_apical_basal <- fixed(log(6.37)); label("Apical-to-basal ABCA1 expression ratio in RPE cells (unitless)") # S5 Eq S5.1 & Fig S5.1 p. 8: 6.37 (yields KoutABCA1 = 1.06 pg/mm^2/min)
    lperm_apoa1_choriocapillaris <- fixed(log(1.2e-4)); label("Permeability coefficient of 6.3 nm ApoA-I-cholesterol particles across CC fenestrations (cm/s)") # Table 3, S6 p. 10: 1.2e-4 (41%) cm/s
    ldensity_cholesterol <- fixed(log(1.0)); label("Mass density of unesterified cholesterol (g/cm^3)") # S8 p. 12: rho_C = 1 g/cm^3
    ldensity_cholesteryl_ester <- fixed(log(0.991)); label("Mass density of cholesteryl ester (g/cm^3)") # S8 p. 12: rho_CE = 0.991 g/cm^3
    lmw_ce <- fixed(log(650)); label("Molecular weight of cholesteryl ester (g/mol)") # S8 p. 12: M_CE = 650 g/mol
    lvmax_mac <- fixed(log(0.0579)); label("Maximal ABCA1-mediated cholesterol efflux rate per macrophage (pg/(cell*min))") # Table 3, S9 p. 13: 5.79e-2 (27%) pg/cell/min
    lkm_mac <- fixed(log(5)); label("Michaelis constant for macrophage ABCA1 cholesterol efflux as ApoA-I concentration (ug/mL)") # Table 3, S9 p. 13: 5 (35%) ug/mL
    scale_vmax_mac <- fixed(1); label("Fold-change multiplier on macrophage ABCA1 maximal efflux capacity; Fig 8B range 0 to 10 (unitless)") # Fig 8B: 0, 0.5, 1, 5, 10
    f_apob_dep <- fixed(1); label("Fraction of ROS cholesterol turnover deposited in Bruch's membrane via ApoB-Ch particles (fraction)") # S8 p. 12: 1 for Fig 7 growth; 0 for Fig 8 isolated clearance
    c_retina_mac <- fixed(0); label("Retinal macrophage density in 100 um sub-RPE/BrM zone; Fig 8 baseline 1000, range 0 to 5000 (cells/mm^2)") # S9 p. 14, Fig 8A: 0 for Fig 7 growth; 1000 baseline in Fig 8
    c_apoa1_brm <- fixed(25); label("Lipid-poor ApoA-I concentration in Bruch's membrane proximal to macrophages; Fig 8 baseline (ug/mL)") # S9 p. 14, Fig 8C: 25 ug/mL baseline, swept 0-10 fold
    h_drusen0 <- fixed(0); label("Initial drusen thickness; 0 for Fig 7 growth, 120 for Fig 8 clearance (um)") # S8/Fig 7: 0 um; S9/Fig 8 p. 14: 120 um
  })

  model({
    # Back-transform log-scale parameters
    kin_discs <- exp(lkin_discs)
    n_discs_cmt <- exp(ln_discs_cmt)
    kout_ros <- exp(lkout_ros)
    surface_density_rhodopsin <- exp(lsurface_density_rhodopsin)
    a_disc <- exp(la_disc)
    surface_density_ros <- exp(lsurface_density_ros)

    perm_ldl_choriocapillaris_influx <- exp(lperm_ldl_choriocapillaris_influx)
    p_out_ldl <- ratio_perm_ldl_efflux_influx * perm_ldl_choriocapillaris_influx
    vmax_ldlr <- exp(lvmax_ldlr)
    km_ldlr <- exp(lkm_ldlr)
    h_brm <- exp(lh_brm)
    kin_abca1 <- exp(lkin_abca1)

    f_apical_basal <- exp(lf_apical_basal)
    perm_apoa1_choriocapillaris <- exp(lperm_apoa1_choriocapillaris)
    density_cholesterol <- exp(ldensity_cholesterol)
    density_cholesteryl_ester <- exp(ldensity_cholesteryl_ester)
    mw_ce <- exp(lmw_ce)
    vmax_mac <- exp(lvmax_mac) * scale_vmax_mac
    km_mac <- exp(lkm_mac)

    # =========================================================================
    # Module 1: Cholesterol turnover in the rod outer segment (ROS) (S1)
    # =========================================================================
    # Disc transit rate constant (Eq. S1.1): 85 / 100 = 0.85 1/day
    kt_ros <- kin_discs / n_discs_cmt
    # Retention factor per transit step (Eq. S1.4): alpha = kt / (kt + kout)
    alpha_ros <- kt_ros / (kt_ros + kout_ros)
    # Newly formed disc cholesterol content (Eq. S1.17, molecules/disc)
    c1_ch_disc <- f_ch_pl * f_pl_rhod * surface_density_rhodopsin * a_disc
    # Steady-state zero-order cholesterol input per disc in cmt 1 (Eq. S1.13,
    # molecules/disc/day); maintains ros_ch1 = c1_ch_disc at steady state.
    kin_ch_disc_day <- kt_ros * c1_ch_disc * (1 - f_recycling * (1 - alpha_ros^9))

    # Conversion from molecules/(disc*day) across n_discs_cmt discs per ROS
    # to retinal area flux in pg/(mm^2*min) (Eq. S1.16; MW_Ch = 386.65 g/mol,
    # N_A = 6.02e23 molecules/mol, 1440 min/day).
    conv_ros_flux <- n_discs_cmt * surface_density_ros * (386.65 / 6.02e23) * 1e12 / 1440
    kin_ch <- kin_ch_disc_day * conv_ros_flux

    # Quasi-steady-state recyclable pool efflux (Eq. S1.5 with f_recycling =
    # k2/(k1 + k2); individual k1 and k2 are not estimated in Table 1).
    ros_efflux_sum <- kout_ros * (
      ros_ch2 + ros_ch3 + ros_ch4 + ros_ch5 + ros_ch6 +
        ros_ch7 + ros_ch8 + ros_ch9 + ros_ch10
    )

    # 10-compartment ROS transit-chain ODEs (Fig. 2, Eqs. S1.2-S1.5, day^-1)
    d/dt(ros_ch1) <- kin_ch_disc_day + f_recycling * ros_efflux_sum - kt_ros * ros_ch1
    d/dt(ros_ch2) <- kt_ros * ros_ch1 - (kt_ros + kout_ros) * ros_ch2
    d/dt(ros_ch3) <- kt_ros * ros_ch2 - (kt_ros + kout_ros) * ros_ch3
    d/dt(ros_ch4) <- kt_ros * ros_ch3 - (kt_ros + kout_ros) * ros_ch4
    d/dt(ros_ch5) <- kt_ros * ros_ch4 - (kt_ros + kout_ros) * ros_ch5
    d/dt(ros_ch6) <- kt_ros * ros_ch5 - (kt_ros + kout_ros) * ros_ch6
    d/dt(ros_ch7) <- kt_ros * ros_ch6 - (kt_ros + kout_ros) * ros_ch7
    d/dt(ros_ch8) <- kt_ros * ros_ch7 - (kt_ros + kout_ros) * ros_ch8
    d/dt(ros_ch9) <- kt_ros * ros_ch8 - (kt_ros + kout_ros) * ros_ch9
    d/dt(ros_ch10) <- kt_ros * ros_ch9 - (kt_ros + kout_ros) * ros_ch10

    # Initialize ROS compartments at exact analytical steady state (Eq. S1.4)
    ros_ch1(0) <- c1_ch_disc
    ros_ch2(0) <- c1_ch_disc * alpha_ros
    ros_ch3(0) <- c1_ch_disc * alpha_ros^2
    ros_ch4(0) <- c1_ch_disc * alpha_ros^3
    ros_ch5(0) <- c1_ch_disc * alpha_ros^4
    ros_ch6(0) <- c1_ch_disc * alpha_ros^5
    ros_ch7(0) <- c1_ch_disc * alpha_ros^6
    ros_ch8(0) <- c1_ch_disc * alpha_ros^7
    ros_ch9(0) <- c1_ch_disc * alpha_ros^8
    ros_ch10(0) <- c1_ch_disc * alpha_ros^9

    # Total dynamic Ch delivery from ROS to RPE (phagocytosis + non-recycled
    # recyclable-pool uptake, pg/(mm^2*min)); equals kin_ch at steady state.
    flux_ros_to_rpe <- (kt_ros * ros_ch10 + (1 - f_recycling) * ros_efflux_sum) * conv_ros_flux

    # =========================================================================
    # Module 2: Delivery of LDL-Ch from CC to BrM to RPE (S2-S4)
    # =========================================================================
    # Permeability-to-flux conversion: 1 cm/s = 600 mm/min and
    # 1 mg/dL = 1e4 pg/mm^3 -> factor = 6e6 (pg/(mm^2*min)) / ((cm/s)*(mg/dL)).
    p_in_ldl_flux <- perm_ldl_choriocapillaris_influx * 6e6
    p_out_ldl_flux <- p_out_ldl * 6e6

    # Flux-to-concentration-rate conversion in Bruch's membrane:
    # (pg/(mm^2*min)) * (1440 min/day) / (h_brm * 1e-3 mm) / (1e4 pg/mm^3 per mg/dL)
    # = (144 / h_brm) (mg/dL/day) / (pg/(mm^2*min)).
    brm_rate_scale <- 144 / h_brm

    # LDLR-mediated Ch uptake flux into basal RPE (Eq. S3.1, pg/(mm^2*min))
    v_ldlr <- vmax_ldlr * ldl_brm / (km_ldlr + ldl_brm)

    # BrM LDL-Ch concentration ODE (Eq. S3.2, mg/dL/day)
    d/dt(ldl_brm) <- (p_in_ldl_flux * c_ldl_cc - p_out_ldl_flux * ldl_brm - v_ldlr) * brm_rate_scale

    # Exact steady-state quadratic solution for ldl_brm(0) (Eq. S3.3)
    quad_b <- p_out_ldl_flux * km_ldlr + vmax_ldlr - p_in_ldl_flux * c_ldl_cc
    quad_c <- -p_in_ldl_flux * c_ldl_cc * km_ldlr
    ldl_brm_ss <- (-quad_b + sqrt(quad_b^2 - 4 * p_out_ldl_flux * quad_c)) / (2 * p_out_ldl_flux)
    ldl_brm(0) <- ldl_brm_ss

    # =========================================================================
    # Module 3: RPE efflux, BrM ApoA-I-Ch, drusen growth & clearance (S5-S9)
    # =========================================================================
    # Basal RPE ABCA1 efflux flux (Eq. S5.1, pg/(mm^2*min))
    kout_abca1 <- kin_abca1 / f_apical_basal

    # Macrophage ABCA1 efflux per cell (Eq. S9.1, pg/(cell*min)) and area flux
    # (pg/(mm^2*min))
    v_abca1_mac <- vmax_mac * c_apoa1_brm / (km_mac + c_apoa1_brm)
    flux_apoa1_mac <- v_abca1_mac * c_retina_mac

    # BrM ApoA-I-Ch concentration ODE (Eq. S6.5, mg/dL/day)
    p_apoa1_cc_flux <- perm_apoa1_choriocapillaris * 6e6
    d/dt(apoa1_ch_brm) <- (kout_abca1 + flux_apoa1_mac - p_apoa1_cc_flux * apoa1_ch_brm) * brm_rate_scale
    # Exact steady state (Eq. S6.6, mg Ch/dL)
    apoa1_ch_brm(0) <- (kout_abca1 + flux_apoa1_mac) / p_apoa1_cc_flux

    # Volume conversion from unesterified-Ch mass flux (pg/(mm^2*min)) to
    # drusen thickness rate (um/day) assuming an equimolar mixture of
    # unesterified Ch and cholesteryl ester (Eq. S8.1; 1440 min/day vs
    # 525,600 = 365 * 1440 min/year, giving 0.7086 um/year per pg/(mm^2*min)).
    conv_ch_to_um_day <- 1e-12 * 0.5 * (1 / density_cholesterol + (mw_ce / 386.65) / density_cholesteryl_ester) * 1e6 * 1440

    # Drusen growth rate (Eq. S8.1) and macrophage clearance rate (Eq. S9.2)
    # in um/day
    rate_drusen_growth <- f_apob_dep * flux_ros_to_rpe * conv_ch_to_um_day
    rate_drusen_clear <- flux_apoa1_mac * conv_ch_to_um_day

    d/dt(drusen_height) <- rate_drusen_growth - rate_drusen_clear
    drusen_height(0) <- h_drusen0

    # Derived diagnostic outputs
    ch_pl_ratio_disc1 <- ros_ch1 / (f_pl_rhod * surface_density_rhodopsin * a_disc)
    ch_pl_ratio_disc10 <- ros_ch10 / (f_pl_rhod * surface_density_rhodopsin * a_disc)
    drusen_height_pos <- ifelse(drusen_height > 0, drusen_height, 0)
  })
}
