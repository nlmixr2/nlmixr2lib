Lebedeva_2012_tamoxifen_qsp <- function() {
  description <- paste(
    "QSP. In vitro / cell-level equilibrium model of estrogen-receptor",
    "(ER-alpha) dependent gene expression and its transcriptional response",
    "to the natural agonist 17-beta-estradiol (hormone, H) and the SERM",
    "tamoxifen (competitive inhibitor, I). ER monomer binds a ligand and",
    "dimerises; the nine receptor-ligand complexes (ER2, ER2H, ER2H2, ER2I,",
    "ER2I2, ER2HI and their monomeric precursors) bind the estrogen response",
    "element (ERE) of DNA to form six transcription complexes. All binding",
    "is in equilibrium and transcription/translation at steady state, so the",
    "published model is algebraic: given the conserved totals of receptor",
    "(ER_t), hormone (H_t), inhibitor (I_t) and ERE DNA (D_t) it solves the",
    "four mass-conservation equations for the free concentrations and returns",
    "the steady-state ER-dependent protein expression p (eq. 22). Each DNA-",
    "bound complex drives transcription with its own rate constant (hormone",
    "complexes ksr_h, inhibitor complexes ksr_i, the heterodimer ksr_hi, the",
    "unliganded dimer ksr_b), which reproduces the dual agonist/antagonist",
    "action of tamoxifen and the non-monotonic (prozone) dependence of the",
    "response on ER level. The four conservation equations are solved here by",
    "relaxing the free concentrations to their equilibrium (a numerical device",
    "equivalent to the authors' DBSolve equilibrium solve; the relaxation rate",
    "sets only the approach, not the fixed point). Concentrations in nM.",
    "Deterministic: no between-subject variability and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Lebedeva G, Yamaguchi A, Langdon SP, Macleod K, Harrison DJ (2012).",
    "A model of estrogen-related gene expression reveals non-linear effects",
    "in transcriptional response to tamoxifen. BMC Syst Biol 6:138.",
    "doi:10.1186/1752-0509-6-138. PMID: 23134774. PMCID: PMC3573949.",
    "Dissociation constants from Table 1; transcription rate constants and",
    "kappa from Table 2; equilibrium species and mass-conservation equations",
    "from Methods eq. (1)-(24) and Additional file 1.",
    sep = " "
  )
  vignette <- "Lebedeva_2012_tamoxifen_qsp"

  units <- list(
    time = "arbitrary (relaxation to the binding/transcription equilibrium)",
    dosing = "not applicable (totals ER_t, H_t, I_t, D_t are set as parameters)",
    concentration = "nM"
  )

  # The four relaxation states carry the free concentrations of receptor,
  # hormone, inhibitor and DNA ERE as logits: free = total / (1 + exp(-s)),
  # so a zero total gives a zero free concentration and a positive total a
  # strictly positive one (every bound species is a monomial in the free
  # concentrations). None maps onto a canonical PK compartment role.
  paper_specific_compartments <- c(
    "s_er",
    "s_h",
    "s_i",
    "s_d"
  )

  # Dissociation constants (Table 1, nM), transcription rate constants
  # (Table 2), the lumped ratio kappa, the conserved totals (experimental
  # conditions, varied in the vignette) and the numerical relaxation
  # constants. kd_n stands for the paper's K_n; the six dependent constants
  # K5, K6, K10, K11, K12 and K14 do not appear because the species
  # monomials (eq. 1-14) are written with the independent constants only.
  paper_specific_parameters <- c(
    "ksr_h",
    "ksr_i",
    "ksr_hi",
    "ksr_b",
    "ratio_kdeg_translation",
    "er_tot",
    "i_tot",
    "d_tot",
    "krelax",
    "offset_log_total"
  )

  covariateData <- list()

  # The four states are logits of the free concentrations, not measured
  # analytes; free = total / (1 + exp(-s)) and the equilibrium free
  # concentration (nM) is recovered from each at steady state.
  compartmentData <- list(
    s_er = list(
      analyte = "logit of free estrogen receptor ER (free ER = er_tot/(1+exp(-s_er)))",
      units = "unitless (logit); free ER in nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    s_h = list(
      analyte = "logit of free hormone 17-beta-estradiol H",
      units = "unitless (logit); free H in nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    s_i = list(
      analyte = "logit of free inhibitor tamoxifen I",
      units = "unitless (logit); free I in nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    s_d = list(
      analyte = "logit of free ERE DNA D",
      units = "unitless (logit); free D in nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = paste(
      "in vitro / cell-level (human ER-alpha); calibrated against purified",
      "recombinant hER-alpha binding data and a HEK293/hER-alpha reporter",
      "cell line, explored over breast-cancer cell parameter ranges",
      sep = " "
    ),
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "ER-positive breast cancer / SERM pharmacology: ER-dependent",
      "transcriptional response to tamoxifen as a function of ER expression,",
      "background estradiol and the number of ER-responsive genes.",
      sep = " "
    ),
    dose_range = paste(
      "Biologically plausible ranges (Additional file 4): ER_t 0.001-300 nM",
      "(wild-type MCF-7 ~10-50 nM), hormone H_t 0.03-3 nM, tamoxifen I_t",
      "0.001-3 uM (plasma 10-200 nM, tumour 0.1-2 uM), ERE DNA D_t 0.01-1 nM.",
      sep = " "
    ),
    notes = paste(
      "Equilibrium binding parameters fitted to purified-hERalpha binding",
      "data (Obourn 1993; Bolger 1998) and hER-ERE binding; transcription",
      "rate constants fitted to tamoxifen/estradiol dose-response of an ALP",
      "reporter gene in HEK293/hER-alpha cells (Barkhem 1998). Model built",
      "and fitted with DBSolve (Hooke-Jeeves). An equilibrium/steady-state",
      "approximation reduces the full 16-ODE, 45-parameter network to 23",
      "independent parameters. No uncertainty, IIV or residual error is",
      "reported, so every value is fixed.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Dissociation constants K_n, Table 1 (nM). The six constants marked (*)
    # in Table 1 (K5, K6, K10, K11, K12, K14) are determined by detailed
    # balance and are not needed here (see header). K20 is reported as a
    # range 10-20 nM; its midpoint is used (minor heterodimer-DNA species).
    # =====================================================================
    kd_er_dimer <- fixed(25) ; label("ER + ER = ER2 dissociation constant, K1 (nM)")  # Table 1 K1 = 25
    kd_estradiol_er2 <- fixed(0.2) ; label("ER2 + H = ER2H dissociation constant, K2 (nM)")  # Table 1 K2 = 0.2
    kd_estradiol_er2h <- fixed(0.1) ; label("ER2H + H = ER2H2 dissociation constant, K3 (nM)")  # Table 1 K3 = 0.1
    kd_estradiol_er <- fixed(0.25) ; label("ER + H = ERH dissociation constant, K4 (nM)")  # Table 1 K4 = 0.25
    kd_tamoxifen_er2 <- fixed(10) ; label("ER2 + I = ER2I dissociation constant, K7 (nM)")  # Table 1 K7 = 10
    kd_tamoxifen_er2i <- fixed(150) ; label("ER2I + I = ER2I2 dissociation constant, K8 (nM)")  # Table 1 K8 = 150
    kd_tamoxifen_er <- fixed(30) ; label("ER + I = ERI dissociation constant, K9 (nM)")  # Table 1 K9 = 30
    kd_estradiol_er2i <- fixed(0.8) ; label("ER2I + H = ER2HI dissociation constant, K13 (nM)")  # Table 1 K13 = 0.8
    kd_ere_er2 <- fixed(8) ; label("ER2 + D = ER2D dissociation constant, K15 (nM)")  # Table 1 K15 = 8
    kd_ere_er2h <- fixed(2.4) ; label("ER2H + D = ER2HD dissociation constant, K16 (nM)")  # Table 1 K16 = 2.4
    kd_ere_er2h2 <- fixed(1.2) ; label("ER2H2 + D = ER2H2D dissociation constant, K17 (nM)")  # Table 1 K17 = 1.2
    kd_ere_er2i <- fixed(50) ; label("ER2I + D = ER2ID dissociation constant, K18 (nM)")  # Table 1 K18 = 50
    kd_ere_er2i2 <- fixed(87) ; label("ER2I2 + D = ER2I2D dissociation constant, K19 (nM)")  # Table 1 K19 = 87
    kd_ere_er2hi <- fixed(15) ; label("ER2HI + D = ER2HID dissociation constant, K20 (nM)")  # Table 1 K20 = 10-20, midpoint 15

    # =====================================================================
    # Transcription rate constants, Table 2 (1/s), and the lumped ratio
    # kappa = kdp*kdr/ksp (eq. 24). The main text names the hormone-complex
    # constant ksr; Additional file 1 eq. v21 names it ksr,h.
    # =====================================================================
    ksr_h <- fixed(0.195) ; label("Transcription rate by ER2H, ER2H2 complexes, ksr/ksr,h (1/s)")  # Table 2 ksr = 0.195
    ksr_i <- fixed(0.02) ; label("Transcription rate by ER2I, ER2I2 complexes, ksr,i (1/s)")  # Table 2 ksr,i = 0.02
    ksr_hi <- fixed(0.05) ; label("Transcription rate by ER2HI heterodimer, ksr,hi (1/s)")  # Table 2 ksr,hi = 0.05
    ksr_b <- fixed(0.001) ; label("Basal transcription rate by free ER2 dimer, ksr,b (1/s)")  # Table 2 ksr,b = 0.001
    ratio_kdeg_translation <- fixed(5e-5) ; label("Lumped ratio kdp*kdr/ksp of eq. 24 (1/s)")  # Table 2 kappa = 5e-5

    # =====================================================================
    # Conserved totals (experimental conditions). Defaults are an
    # illustrative ER-positive point (cf. Figure 8: ER_t 50, H_t 0.5 nM);
    # the vignette overrides them to sweep tamoxifen, ER and estradiol.
    # =====================================================================
    er_tot <- fixed(50) ; label("Total estrogen receptor, ER_t (nM)")  # experimental input; eq. (15)
    h_tot <- fixed(0.5) ; label("Total hormone 17-beta-estradiol, H_t (nM)")  # experimental input; eq. (16)
    i_tot <- fixed(100) ; label("Total inhibitor tamoxifen, I_t (nM)")  # experimental input; eq. (17)
    d_tot <- fixed(0.5) ; label("Total ERE DNA, D_t (nM)")  # experimental input; eq. (18)

    # =====================================================================
    # Numerical relaxation constants (not from the paper): krelax sets the
    # rate of approach to the equilibrium and tiny guards log(0) when a
    # total is zero; neither affects the equilibrium the model returns.
    # =====================================================================
    krelax <- fixed(4) ; label("Numerical relaxation rate to equilibrium (not stated)")  # numerical solver constant
    offset_log_total <- fixed(1e-30) ; label("Numerical guard against log(0) at a zero total (nM)")  # numerical solver constant
  })
  model({
    # Free concentrations as logits of the (possibly zero) totals: a zero
    # total gives a zero free concentration, so Methods eq. (1)-(18) hold
    # with no special case for H_t = 0 or I_t = 0 (Figures 2D, 4A).
    ER <- er_tot / (1 + exp(-s_er))
    H <- h_tot / (1 + exp(-s_h))
    I <- i_tot / (1 + exp(-s_i))
    D <- d_tot / (1 + exp(-s_d))

    # Equilibrium species as monomials in the free concentrations
    # (Methods eq. 1-14; written with the independent constants only).
    ER2 <- ER * ER / kd_er_dimer
    ER2H <- ER * ER * H / (kd_er_dimer * kd_estradiol_er2)
    ER2H2 <- ER * ER * H * H / (kd_er_dimer * kd_estradiol_er2 * kd_estradiol_er2h)
    ERH <- ER * H / kd_estradiol_er
    ER2I <- ER * ER * I / (kd_er_dimer * kd_tamoxifen_er2)
    ER2I2 <- ER * ER * I * I / (kd_er_dimer * kd_tamoxifen_er2 * kd_tamoxifen_er2i)
    ERI <- ER * I / kd_tamoxifen_er
    ER2HI <- ER * ER * I * H / (kd_er_dimer * kd_tamoxifen_er2 * kd_estradiol_er2i)
    ER2D <- ER * ER * D / (kd_er_dimer * kd_ere_er2)
    ER2HD <- ER * ER * H * D / (kd_er_dimer * kd_estradiol_er2 * kd_ere_er2h)
    ER2H2D <- ER * ER * H * H * D / (kd_er_dimer * kd_estradiol_er2 * kd_estradiol_er2h * kd_ere_er2h2)
    ER2ID <- ER * ER * I * D / (kd_er_dimer * kd_tamoxifen_er2 * kd_ere_er2i)
    ER2I2D <- ER * ER * I * I * D / (kd_er_dimer * kd_tamoxifen_er2 * kd_tamoxifen_er2i * kd_ere_er2i2)
    ER2HID <- ER * ER * I * H * D / (kd_er_dimer * kd_tamoxifen_er2 * kd_estradiol_er2i * kd_ere_er2hi)

    # Total (free + bound) concentrations recovered from the current free
    # concentrations, with ligand stoichiometry (Methods eq. 15-18).
    er_sum <- ER + ERH + ERI +
      2 * (ER2 + ER2H + ER2H2 + ER2I + ER2I2 + ER2HI +
        ER2D + ER2HD + ER2H2D + ER2ID + ER2I2D + ER2HID)
    h_sum <- H + ERH + ER2H + ER2HI + ER2HID + ER2HD + 2 * (ER2H2 + ER2H2D)
    i_sum <- I + ERI + ER2I + ER2HI + ER2HID + ER2ID + 2 * (ER2I2 + ER2I2D)
    d_sum <- D + ER2D + ER2HD + ER2HID + ER2ID + ER2H2D + ER2I2D

    # Relaxation of the free concentrations to the equilibrium where each
    # recovered total equals its conserved input. Each recovered total is
    # strictly increasing in its own free concentration, so the fixed point
    # is unique and the relaxation is stable; krelax sets only the approach.
    d/dt(s_er) <- krelax * (log(er_tot + offset_log_total) - log(er_sum + offset_log_total))
    d/dt(s_h) <- krelax * (log(h_tot + offset_log_total) - log(h_sum + offset_log_total))
    d/dt(s_i) <- krelax * (log(i_tot + offset_log_total) - log(i_sum + offset_log_total))
    d/dt(s_d) <- krelax * (log(d_tot + offset_log_total) - log(d_sum + offset_log_total))

    # Steady-state transcription rate and protein expression (eq. 22-23).
    vtr <- ksr_h * (ER2HD + ER2H2D) + ksr_i * (ER2ID + ER2I2D) +
      ksr_hi * ER2HID + ksr_b * ER2D
    pbar <- vtr / ratio_kdeg_translation

    # Overall transcription rate v_tr (eq. 23). Steady-state mRNA is
    # v_tr / kdr (eq. 21); kdr is not separately identified from the
    # dose-response data, so v_tr is reported directly.
    vtr_out <- vtr

    # Fraction of ER binding sites occupied by hormone, for the binding
    # cooperativity analysis (Figure 3; sites = ER_t monomer ligand sites).
    hb <- (ERH + ER2H + 2 * ER2H2 + ER2HI + ER2HD + 2 * ER2H2D + ER2HID) /
      (er_tot + offset_log_total)
  })
}
