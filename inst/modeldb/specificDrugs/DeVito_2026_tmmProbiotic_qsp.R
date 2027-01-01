DeVito_2026_tmmProbiotic_qsp <- function() {
  description <- paste(
    "QSP. Bacterial Compartmental Absorption and Transit (BCAT) model of",
    "human gastrointestinal choline transit, endogenous gut microbiome",
    "conversion of choline to trimethylamine (TMA), and competitive luminal",
    "TMA degradation by an orally administered engineered probiotic expressing",
    "trimethylamine monooxygenase (TMM) for trimethylaminuria (TMAU)",
    "(DeVito and Karamched 2026). 34 mass-balance ODEs track choline (stomach,",
    "7 small intestinal, 3 colonic, and cumulative plasma absorption), TMA",
    "(7 small intestinal, 3 colonic, and cumulative plasma absorption), and",
    "passive probiotic transit (stomach, 7 small intestinal, and 3 colonic",
    "compartments). Deterministic mechanistic model with no IIV or residual",
    "error. Time in hours; choline and TMA states in umol; probiotic states",
    "in CFU.",
    sep = " "
  )
  reference <- paste(
    "DeVito VL, Karamched BR (2026).",
    "Signed, sealed, delivered: a generalizable model for living",
    "biotherapeutic dosing and metabolism.",
    "npj Systems Biology and Applications, 2026.",
    "doi:10.1038/s41540-026-00685-4. PMID: 41872195. PMCID: PMC13053713.",
    "Tables 1-3, Table 6, and Eqs. 7, 26-30.",
    sep = " "
  )
  vignette <- "DeVito_2026_bcat_probiotic_qsp"

  units <- list(time = "h", dosing = "umol", concentration = "uM")
  dosing <- c("choline_stomach", "probiotic_stomach")

  paper_specific_compartments <- c(
    "choline_stomach",
    "choline_si1",
    "choline_si2",
    "choline_si3",
    "choline_si4",
    "choline_si5",
    "choline_si6",
    "choline_si7",
    "choline_co1",
    "choline_co2",
    "choline_co3",
    "choline_plasma",
    "tma_si1",
    "tma_si2",
    "tma_si3",
    "tma_si4",
    "tma_si5",
    "tma_si6",
    "tma_si7",
    "tma_co1",
    "tma_co2",
    "tma_co3",
    "tma_plasma",
    "probiotic_stomach",
    "probiotic_si1",
    "probiotic_si2",
    "probiotic_si3",
    "probiotic_si4",
    "probiotic_si5",
    "probiotic_si6",
    "probiotic_si7",
    "probiotic_co1",
    "probiotic_co2",
    "probiotic_co3"
  )
  paper_specific_parameters <- c(
    "bact_co",
    "bact_si1",
    "eeq_tmm",
    "k_colon_transit",
    "k_gastric_emptying",
    "vol_co1",
    "vol_co2",
    "vol_co3",
    "k_small_intestine_transit"
  )

  compartmentData <- list(
    choline_stomach = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si1 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si2 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si3 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si4 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si5 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si6 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_si7 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_co1 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_co2 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_co3 = list(analyte = "choline", units = "umol", specimen = "administration site", verified = TRUE),
    choline_plasma = list(analyte = "choline", units = "umol", specimen = "plasma", verified = TRUE),
    tma_si1 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si2 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si3 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si4 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si5 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si6 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_si7 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_co1 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_co2 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_co3 = list(analyte = "trimethylamine", units = "umol", specimen = "administration site", verified = TRUE),
    tma_plasma = list(analyte = "trimethylamine", units = "umol", specimen = "plasma", verified = TRUE),
    probiotic_stomach = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si1 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si2 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si3 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si4 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si5 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si6 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_si7 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_co1 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_co2 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    ),
    probiotic_co3 = list(
      analyte = "engineered TMM-expressing probiotic",
      units = "CFU",
      specimen = "administration site",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 3L,
    age_range = "adult",
    disease_state = paste(
      "Trimethylaminuria (TMAU, impaired hepatic FMO3 oxidation) and healthy",
      "adult gastrointestinal physiology for native choline microbiome validation.",
      sep = " "
    ),
    dose_range = paste(
      "Dietary choline bolus: 1760 umol (Figs. 2-3; Sobol sensitivity 800-3200 umol)",
      "and 15-60 mmol (15000-60000 umol) in native microbiome validation (Fig. 6).",
      "Engineered TMM-expressing probiotic: 0 (untreated) or 10^8-10^12 CFU",
      "(optimal ~10^9.7 CFU given 3-4 h before meal; simultaneous ~10^10.25 CFU).",
      sep = " "
    ),
    notes = paste(
      "Deterministic mechanistic QSP model parameterized from literature (Tables 1",
      "and 3), with colonic compartment count (N = 3) and transit rate Kct = 3/35 h",
      "= 0.086 1/h fitted by sum-of-squared-errors minimization to healthy human",
      "radiopaque marker excretion data (Metcalf et al. 1987). Native microbiome",
      "choline-to-TMA conversion validated against 3 clinical urinary TMA/TMAO",
      "excretion studies (De la Huerga and Popper 1951; Zeisel et al. 1983, n = 6;",
      "Zhang et al. 1999, n = 6 healthy males). No IIV or residual error reported.",
      sep = " "
    )
  )

  ini({
    # ---- Gastrointestinal transit rate constants (Table 1) ----------------
    k_gastric_emptying <- fixed(0.984); label("Gastric emptying rate constant, Ke (1/h)") # Table 1, row Ke = 0.984 h^-1 (ref 79, Siegel et al. 1988)
    k_small_intestine_transit <- fixed(2.069); label("Small intestinal transit rate constant, Kt (1/h)") # Table 1, row Kt = 2.069 h^-1 (ref 33, Yu & Amidon 1999)
    k_colon_transit <- fixed(0.086); label("Colonic transit rate constant, Kct = 3 / 35 h (1/h)") # Table 1 & Methods 'Extending BCAT to the colon', N = 3, <Tco> = 35 h (ref 64, Metcalf et al. 1987)

    # ---- Intestinal absorption rate constants (Table 1) -------------------
    ka_choline_si <- fixed(0.14); label("Choline absorption rate constant in small intestine, Kac (1/h)") # Table 1, row Kac = 0.14 h^-1 (ref 80, Crowe et al. 2002)
    ka_choline_co <- fixed(0); label("Choline absorption rate constant in colon, Kac,co (1/h)") # Table 1 & Methods, row Kac,co = 0 h^-1 (This work)
    ka_tma_si <- fixed(0.744); label("TMA absorption rate constant in small intestine, Ka_phi (1/h)") # Table 1, row Ka_phi = 0.744 h^-1 (ref 81, Shimizu et al. 2018)
    ka_tma_co <- fixed(0.372); label("TMA absorption rate constant in colon, Ka_phi,co (1/h)") # Table 1, row Ka_phi,co = 0.372 h^-1 (This work; 50% of SI rate)

    # ---- Endogenous gut microbiome choline-to-TMA kinetics (Table 1, Eqs. 26-28)
    vmax_bact <- fixed(1.3e-7); label("Endogenous bacterial Vmax per CFU/mL, 130 fM/h/(CFU/mL) (uM*mL/(h*CFU))") # Table 1, row Vmax = 130 fM h^-1 (CFU/mL)^-1 = 1.3e-7 uM h^-1 (CFU/mL)^-1 (ref 66, Day-Walsh et al. 2021)
    km_bact <- fixed(151); label("Endogenous bacterial Michaelis constant for choline, Kmb (uM)") # Table 1, row Kmb = 151 uM (ref 66, Day-Walsh et al. 2021)
    bact_si1 <- fixed(100); label("Endogenous bacterial density in small intestine compartment 1, b1 = 10^2 (CFU/mL)") # Eq. 26: b_i = 10^(i+1) CFU/mL for i = 1..7 (Table 7 nominal BSI = 10^2)
    bact_co <- fixed(3.16227766016838e11); label("Endogenous bacterial density in colon compartments, b_co = 10^11.5 (CFU/mL)") # Eq. 27: b_co,j = 10^11.5 CFU/mL for j = 1..3

    # ---- Engineered probiotic TMM enzyme kinetics (Table 3, Eq. 29) -------
    km_tmm <- fixed(21.6); label("TMM Michaelis constant for TMA, Km (uM)") # Table 3, row Km = 21.6 +/- 1.9 uM (ref 55, Chen et al. 2011)
    kcat_tmm <- fixed(68.016); label("TMM catalytic velocity, 1133.6 nmol/min/mg (umol/(h*mg))") # Table 3, row kcat = 1133.6 nmol min^-1 mg^-1 = 68.016 umol h^-1 mg^-1 (ref 55; Table 7 prints 68.02)
    eeq_tmm <- fixed(1e-9); label("Equilibrium TMM enzyme mass per probiotic cell, Eeq (mg/CFU)") # Table 3, row Eeq = 1.0e-9 mg/CFU (ref 82, Dyson et al. 2004)

    # ---- Luminal fluid volumes (Methods 'Extending BCAT to the colon') ----
    v_small_intestine <- fixed(0.1); label("Small intestinal fluid volume per compartment; assumed, not stated in source (L)") # Assumed 100 mL; TMA output is insensitive across 0.05-0.25 L because 99.8% of TMA production is colonic
    vol_co1 <- fixed(0.05); label("Ascending colon luminal fluid volume, 50 mL (L)") # Methods 'Extending BCAT to the colon': 50 mL
    vol_co2 <- fixed(0.03); label("Transverse colon luminal fluid volume, 30 mL (L)") # Methods 'Extending BCAT to the colon': 30 mL
    vol_co3 <- fixed(0.02); label("Descending colon luminal fluid volume, 20 mL (L)") # Methods 'Extending BCAT to the colon': 20 mL
  })

  model({
    # Per-cell maximal TMA oxidation velocity (umol/(h*CFU)); Eq. 29
    vmax_tmm_cell <- kcat_tmm * eeq_tmm

    # Endogenous bacterial densities along the 7 SI compartments (CFU/mL); Eq. 26
    b_si1 <- bact_si1
    b_si2 <- bact_si1 * 10
    b_si3 <- bact_si1 * 100
    b_si4 <- bact_si1 * 1000
    b_si5 <- bact_si1 * 10000
    b_si6 <- bact_si1 * 100000
    b_si7 <- bact_si1 * 1000000

    # ---- Stomach (Tables 2 and 6, Eq. 30) ---------------------------------
    d/dt(choline_stomach) <- -k_gastric_emptying * choline_stomach
    d/dt(probiotic_stomach) <- -k_gastric_emptying * probiotic_stomach

    # ---- Small intestine compartments 1-7 (Tables 2 and 6, Eqs. 28-30) ----
    # Luminal concentrations in uM = umol / L; reaction fluxes in umol/h.
    c_si1_uM <- max(choline_si1, 0) / v_small_intestine
    phi_si1_uM <- max(tma_si1, 0) / v_small_intestine
    g_si1 <- v_small_intestine * vmax_bact * b_si1 * c_si1_uM / (km_bact + c_si1_uM)
    f_si1 <- vmax_tmm_cell * max(probiotic_si1, 0) * phi_si1_uM / (km_tmm + phi_si1_uM)
    d/dt(choline_si1) <- k_gastric_emptying * choline_stomach - (k_small_intestine_transit + ka_choline_si) * choline_si1 - g_si1
    d/dt(tma_si1) <- g_si1 - f_si1 - (k_small_intestine_transit + ka_tma_si) * tma_si1
    d/dt(probiotic_si1) <- k_gastric_emptying * probiotic_stomach - k_small_intestine_transit * probiotic_si1

    c_si2_uM <- max(choline_si2, 0) / v_small_intestine
    phi_si2_uM <- max(tma_si2, 0) / v_small_intestine
    g_si2 <- v_small_intestine * vmax_bact * b_si2 * c_si2_uM / (km_bact + c_si2_uM)
    f_si2 <- vmax_tmm_cell * max(probiotic_si2, 0) * phi_si2_uM / (km_tmm + phi_si2_uM)
    d/dt(choline_si2) <- k_small_intestine_transit * (choline_si1 - choline_si2) - ka_choline_si * choline_si2 - g_si2
    d/dt(tma_si2) <- k_small_intestine_transit * (tma_si1 - tma_si2) + g_si2 - f_si2 - ka_tma_si * tma_si2
    d/dt(probiotic_si2) <- k_small_intestine_transit * (probiotic_si1 - probiotic_si2)

    c_si3_uM <- max(choline_si3, 0) / v_small_intestine
    phi_si3_uM <- max(tma_si3, 0) / v_small_intestine
    g_si3 <- v_small_intestine * vmax_bact * b_si3 * c_si3_uM / (km_bact + c_si3_uM)
    f_si3 <- vmax_tmm_cell * max(probiotic_si3, 0) * phi_si3_uM / (km_tmm + phi_si3_uM)
    d/dt(choline_si3) <- k_small_intestine_transit * (choline_si2 - choline_si3) - ka_choline_si * choline_si3 - g_si3
    d/dt(tma_si3) <- k_small_intestine_transit * (tma_si2 - tma_si3) + g_si3 - f_si3 - ka_tma_si * tma_si3
    d/dt(probiotic_si3) <- k_small_intestine_transit * (probiotic_si2 - probiotic_si3)

    c_si4_uM <- max(choline_si4, 0) / v_small_intestine
    phi_si4_uM <- max(tma_si4, 0) / v_small_intestine
    g_si4 <- v_small_intestine * vmax_bact * b_si4 * c_si4_uM / (km_bact + c_si4_uM)
    f_si4 <- vmax_tmm_cell * max(probiotic_si4, 0) * phi_si4_uM / (km_tmm + phi_si4_uM)
    d/dt(choline_si4) <- k_small_intestine_transit * (choline_si3 - choline_si4) - ka_choline_si * choline_si4 - g_si4
    d/dt(tma_si4) <- k_small_intestine_transit * (tma_si3 - tma_si4) + g_si4 - f_si4 - ka_tma_si * tma_si4
    d/dt(probiotic_si4) <- k_small_intestine_transit * (probiotic_si3 - probiotic_si4)

    c_si5_uM <- max(choline_si5, 0) / v_small_intestine
    phi_si5_uM <- max(tma_si5, 0) / v_small_intestine
    g_si5 <- v_small_intestine * vmax_bact * b_si5 * c_si5_uM / (km_bact + c_si5_uM)
    f_si5 <- vmax_tmm_cell * max(probiotic_si5, 0) * phi_si5_uM / (km_tmm + phi_si5_uM)
    d/dt(choline_si5) <- k_small_intestine_transit * (choline_si4 - choline_si5) - ka_choline_si * choline_si5 - g_si5
    d/dt(tma_si5) <- k_small_intestine_transit * (tma_si4 - tma_si5) + g_si5 - f_si5 - ka_tma_si * tma_si5
    d/dt(probiotic_si5) <- k_small_intestine_transit * (probiotic_si4 - probiotic_si5)

    c_si6_uM <- max(choline_si6, 0) / v_small_intestine
    phi_si6_uM <- max(tma_si6, 0) / v_small_intestine
    g_si6 <- v_small_intestine * vmax_bact * b_si6 * c_si6_uM / (km_bact + c_si6_uM)
    f_si6 <- vmax_tmm_cell * max(probiotic_si6, 0) * phi_si6_uM / (km_tmm + phi_si6_uM)
    d/dt(choline_si6) <- k_small_intestine_transit * (choline_si5 - choline_si6) - ka_choline_si * choline_si6 - g_si6
    d/dt(tma_si6) <- k_small_intestine_transit * (tma_si5 - tma_si6) + g_si6 - f_si6 - ka_tma_si * tma_si6
    d/dt(probiotic_si6) <- k_small_intestine_transit * (probiotic_si5 - probiotic_si6)

    c_si7_uM <- max(choline_si7, 0) / v_small_intestine
    phi_si7_uM <- max(tma_si7, 0) / v_small_intestine
    g_si7 <- v_small_intestine * vmax_bact * b_si7 * c_si7_uM / (km_bact + c_si7_uM)
    f_si7 <- vmax_tmm_cell * max(probiotic_si7, 0) * phi_si7_uM / (km_tmm + phi_si7_uM)
    d/dt(choline_si7) <- k_small_intestine_transit * (choline_si6 - choline_si7) - ka_choline_si * choline_si7 - g_si7
    d/dt(tma_si7) <- k_small_intestine_transit * (tma_si6 - tma_si7) + g_si7 - f_si7 - ka_tma_si * tma_si7
    d/dt(probiotic_si7) <- k_small_intestine_transit * (probiotic_si6 - probiotic_si7)

    # ---- Colon compartments 1-3 (Tables 2 and 6, Eqs. 27-30) --------------
    c_co1_uM <- max(choline_co1, 0) / vol_co1
    phi_co1_uM <- max(tma_co1, 0) / vol_co1
    g_co1 <- vol_co1 * vmax_bact * bact_co * c_co1_uM / (km_bact + c_co1_uM)
    f_co1 <- vmax_tmm_cell * max(probiotic_co1, 0) * phi_co1_uM / (km_tmm + phi_co1_uM)
    d/dt(choline_co1) <- k_small_intestine_transit * choline_si7 - (k_colon_transit + ka_choline_co) * choline_co1 - g_co1
    d/dt(tma_co1) <- k_small_intestine_transit * tma_si7 - (k_colon_transit + ka_tma_co) * tma_co1 + g_co1 - f_co1
    d/dt(probiotic_co1) <- k_small_intestine_transit * probiotic_si7 - k_colon_transit * probiotic_co1

    c_co2_uM <- max(choline_co2, 0) / vol_co2
    phi_co2_uM <- max(tma_co2, 0) / vol_co2
    g_co2 <- vol_co2 * vmax_bact * bact_co * c_co2_uM / (km_bact + c_co2_uM)
    f_co2 <- vmax_tmm_cell * max(probiotic_co2, 0) * phi_co2_uM / (km_tmm + phi_co2_uM)
    d/dt(choline_co2) <- k_colon_transit * (choline_co1 - choline_co2) - ka_choline_co * choline_co2 - g_co2
    d/dt(tma_co2) <- k_colon_transit * (tma_co1 - tma_co2) + g_co2 - f_co2 - ka_tma_co * tma_co2
    d/dt(probiotic_co2) <- k_colon_transit * (probiotic_co1 - probiotic_co2)

    c_co3_uM <- max(choline_co3, 0) / vol_co3
    phi_co3_uM <- max(tma_co3, 0) / vol_co3
    g_co3 <- vol_co3 * vmax_bact * bact_co * c_co3_uM / (km_bact + c_co3_uM)
    f_co3 <- vmax_tmm_cell * max(probiotic_co3, 0) * phi_co3_uM / (km_tmm + phi_co3_uM)
    d/dt(choline_co3) <- k_colon_transit * (choline_co2 - choline_co3) - ka_choline_co * choline_co3 - g_co3
    d/dt(tma_co3) <- k_colon_transit * (tma_co2 - tma_co3) + g_co3 - f_co3 - ka_tma_co * tma_co3
    d/dt(probiotic_co3) <- k_colon_transit * (probiotic_co2 - probiotic_co3)

    # ---- Cumulative plasma absorption (Eq. 7; Tables 2 and 6) -------------
    # Eq. 7 defines instantaneous TMA absorption flux J_phi(t) with distinct SI
    # (ka_tma_si) and colonic (ka_tma_co) rate constants, preserving mass balance
    # (Tables 2 and 6 last row omit the ',co' subscript on the colon sum).
    tma_flux <- ka_tma_si * (tma_si1 + tma_si2 + tma_si3 + tma_si4 + tma_si5 + tma_si6 + tma_si7) +
      ka_tma_co * (tma_co1 + tma_co2 + tma_co3)
    d/dt(choline_plasma) <- ka_choline_si * (choline_si1 + choline_si2 + choline_si3 + choline_si4 +
      choline_si5 + choline_si6 + choline_si7) +
      ka_choline_co * (choline_co1 + choline_co2 + choline_co3)
    d/dt(tma_plasma) <- tma_flux
  })
}
