Namakshenas_2026_doxorubicin_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Namakshenas 2026 compartmental model of",
    "hyperthermia-triggered intravascular release of thermosensitive",
    "liposomal doxorubicin (TSL-DOX) to a solid tumor. Seven ODEs in two",
    "coupled layers: liposomal DOX in systemic plasma and tumor",
    "extravascular-extracellular space (EES), and free DOX in systemic",
    "plasma, lumped tissue, tumor plasma, tumor EES and tumor intracellular",
    "space. A temperature-dependent release-rate function (37 C baseline,",
    "42 C hyperthermia) governs both the intravascular burst release during",
    "tumor transit (floss) and the EES release; cellular uptake uses a",
    "linear + saturable + efflux law (El-Kareh and Secomb). The efflux rate",
    "constant k5ci is the multidrug-resistance (MDR) control variable",
    "(baseline 1, raised to 10 for strongly resistant cells). Cellular-uptake",
    "parameters default to the L-DAN NSCLC fit; the MCF-7 and MDA-468 breast",
    "cancer fits are in the ini() comments. Deterministic: the source is a",
    "mechanistic simulation study and reports no IIV or residual error. The",
    "paper's RlsT,e time reference is interpreted as time since heating onset",
    "and floss is floored at 0; see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Namakshenas T, et al. (2026). Exploiting the dynamics of",
    "hyperthermia-enhanced delivery of thermosensitive liposomal doxorubicin",
    "to solid tumors. Drug Deliv 33(1):2670077.",
    "doi:10.1080/10717544.2026.2670077. PMCID: PMC13162552.",
    "Model equations from Equations 1-7; physiological, kinetic and dosing",
    "parameters from Table 1; cellular-uptake parameters from Table 2. The",
    "release-rate framework follows Gasselhuber et al. 2012 and Asemani and",
    "Haemmerich 2017; the cellular-uptake law follows El-Kareh and Secomb",
    "2005. None of those upstream sources are required: every value used here",
    "is tabulated in Namakshenas 2026.",
    sep = " "
  )
  vignette <- "Namakshenas_2026_doxorubicin"

  # Every state is a paper-mechanistic drug concentration in a named
  # compartment; none maps onto a canonical PK compartment role. Names are
  # lower-case forms of the Equation state symbols: Clip,pS -> clip_ps
  # (liposomal DOX, systemic plasma), Clip,eT -> clip_et (liposomal DOX,
  # tumor EES), Cdox,pS -> cdox_ps, Cdox,LT -> cdox_lt, Cdox,pT -> cdox_pt,
  # Cdox,eT -> cdox_et, Cdox,iT -> cdox_it.
  paper_specific_compartments <- c(
    "clip_ps",
    "clip_et",
    "cdox_ps",
    "cdox_lt",
    "cdox_pt",
    "cdox_et",
    "cdox_it"
  )
  paper_specific_parameters <- c(
    "f_release_37c",
    "f_release_42c",
    "c0lip",
    "fiw_tumor",
    "k_uptake_efflux",
    "kelim_dox",
    "kelim_lip",
    "kltsp",
    "ksplt",
    "ppe_dox",
    "ppe_lip",
    "theat_end",
    "theat_start",
    "ttran",
    "vdist"
  )

  units <- list(
    time = "h",
    dosing = paste(
      "none as an event; the TSL-DOX dose enters as the initial liposomal",
      "concentration clip_ps(0) = c0lip (89.3 ug/mL), equivalent to 0.1 mg",
      "DOX in the 1.12 mL systemic plasma volume (5 mg/kg in a 20 g mouse)"
    ),
    concentration = "ug/mL"
  )

  covariateData <- list()

  # What each ODE state holds, in what matrix. All concentrations in ug/mL
  # (Equations 1-7 text). The tumor plasma compartment is NOT a liposomal
  # state: for liposomal DOX the tumor-plasma dynamics are folded into
  # clip_ps via the plug-flow average clip_pt_avg (Eq 1c), per Asemani and
  # Haemmerich 2017.
  compartmentData <- list(
    clip_ps = list(
      analyte = "liposomal doxorubicin",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    clip_et = list(
      analyte = "liposomal doxorubicin",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cdox_ps = list(
      analyte = "free doxorubicin",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    cdox_lt = list(
      analyte = "free doxorubicin",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cdox_pt = list(
      analyte = "free doxorubicin",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    cdox_et = list(
      analyte = "free doxorubicin",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cdox_it = list(
      analyte = "free doxorubicin",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Murine subcutaneous solid tumor (Lewis lung carcinoma for the",
      "validation studies). Tumor cellular-uptake kinetics are taken from",
      "three human cell lines: L-DAN (NSCLC), MCF-7 (ER+/HER2- breast",
      "cancer) and MDA-468 (triple-negative breast cancer).",
      sep = " "
    ),
    dose_range = paste(
      "5 mg/kg TSL-DOX (0.1 mg total in a 20 g mouse) for the Motamarry 2019",
      "validation; 8 umol/kg TSL-encapsulated carboxyfluorescein dye for the",
      "Ten Hagen 2021 EES validation.",
      sep = " "
    ),
    notes = paste(
      "Physiological and transport parameters are murine values from Ten",
      "Hagen et al. 2021, Ramajayam et al. 2021, Gasselhuber et al. 2012 and",
      "Del Monte 2009 (Table 1). The model was calibrated against published",
      "in vivo data (Motamarry 2019 mean tumor DOX uptake; Ten Hagen 2021",
      "tumor-EES tracer) and against in vitro cellular-uptake time courses",
      "(Kerr 1986, Bontenbal 1998, Lankelma 2000). Hyperthermia is a mild",
      "42-43 C tumor heating; the default window is 60 min starting at the",
      "systemic TSL peak (t = 0).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Namakshenas 2026. Model time unit is HOURS. Table 1 mixes time units:
    # the systemic/transfer rate constants are per hour, while FpST is per
    # second and the TSL time constants tau and the transit time ttran are
    # in seconds. The per-second quantities are stored below with their
    # Table 1 values and converted to per-hour inside model(), so every
    # entry here is exactly the Table 1 (or Table 2) number.
    #
    # Deterministic model: no IIV and no residual error are reported, so
    # every parameter is fixed().
    # =====================================================================

    # --- Compartment volumes and tumor volume fractions (Table 1) ---
    v_systemic_plasma <- fixed(1.12)      ; label("Systemic plasma volume (mL)")                 # Table 1 VpS = 1.12 mL (Ten Hagen 2021)
    vdist <- fixed(8.99)    ; label("Systemic distribution volume (mL)")           # Table 1 Vp,distS = 8.99 mL (Ten Hagen 2021)
    v_tumor_plasma <- fixed(0.3e-3)    ; label("Tumor plasma volume (mL)")                    # Table 1 VpT = 0.3e-3 mL (Ten Hagen 2021)
    vp <- fixed(0.23)       ; label("Tumor plasma volume fraction (unitless)")     # Table 1 vp = 0.23 (Ten Hagen 2021)
    few_tumor <- fixed(0.28)       ; label("Tumor EES volume fraction (unitless)")        # Table 1 ve = 0.28 (Ten Hagen 2021)
    fiw_tumor <- fixed(0.49)       ; label("Tumor intracellular volume fraction (unitless)") # Table 1 vi = 0.49 (Ten Hagen 2021)
    density_cell_tumor <- fixed(5e8) ; label("Tumor cell density (cells/mL)")               # Table 1 rho_cells = 5e8 cells/mL (Del Monte 2009)

    # --- Transport parameters (Table 1) ---
    q_tumor_plasma <- fixed(0.047)    ; label("Systemic-to-tumor plasma flow (mL/mL/s)")     # Table 1 FpST = 0.047 mL_blood/(mL_tissue.s) (Ten Hagen 2021); converted to /h in model()
    ppe_dox <- fixed(39.6)  ; label("DOX permeability-surface area product (1/h)") # Table 1 Ppedox.Spe,vas = 39.6 /h (Ramajayam 2021)
    ppe_lip <- fixed(0.245) ; label("TSL permeability-surface area product (1/h)") # Table 1 Ppelip.Spe,vas = 0.245 /h (Gasselhuber 2012)
    ttran <- fixed(5)       ; label("Tumor transit time (s)")                      # Table 1 ttran = 5 s (Ten Hagen 2021); converted to h in model()

    # --- Free DOX systemic rate constants (Table 1) ---
    kelim_dox <- fixed(7.56) ; label("Systemic elimination rate of free DOX (1/h)")        # Table 1 kelim,dox = 7.56 /h (Ramajayam 2021)
    ksplt <- fixed(33.8)     ; label("Free DOX transfer, plasma to lumped tissue (1/h)")   # Table 1 kSPLT = 33.8 /h (Ramajayam 2021)
    kltsp <- fixed(0.252)    ; label("Free DOX transfer, lumped tissue to plasma (1/h)")   # Table 1 kLTSP = 0.252 /h (Ramajayam 2021)

    # --- Dose (Table 1) ---
    c0lip <- fixed(89.3)    ; label("Initial TSL-DOX concentration in systemic plasma (ug/mL)") # Table 1 C0,lip,sys = 89.3 ug/mL (= 0.1 mg / 1.12 mL)

    # --- TSL release parameters (Table 1) ---
    kelim_lip <- fixed(0.8) ; label("Systemic elimination rate of liposomes (1/h)")  # Table 1 kelim,lip = 0.8 /h (Gasselhuber 2012)
    f_release_37c <- fixed(0.2)   ; label("Fractional DOX release at 37 C (unitless)")      # Table 1 alpha37 = 0.2 (Gasselhuber 2012)
    f_release_42c <- fixed(0.8)   ; label("Fractional DOX release at 42 C (unitless)")      # Table 1 alpha42 = 0.8 (Gasselhuber 2012)
    time_constant_release_37c <- fixed(120)     ; label("TSL leakage time constant at 37 C (s)")          # Table 1 tau37 = 120 s (Gasselhuber 2012); R37 = 1/tau37
    time_constant_release_42c <- fixed(2)       ; label("TSL release time constant at 42 C (s)")          # Table 1 tau42 = 2 s (Gasselhuber 2012); R42 = 1/tau42

    # --- Cellular uptake parameters (Table 2). Default = L-DAN (NSCLC), the
    #     cell line used for the Motamarry 2019 Lewis lung carcinoma
    #     validation. Swap to MCF-7 or MDA-468 via params=.
    #       MCF-7   (ER+/HER2-): k1ci 0.017,  k2ci 284.46, k3ci 0.334, kici 3.15
    #       MDA-468 (TNBC):      k1ci 114.07, k2ci 27.44,  k3ci 0.2189, kici 35.22
    slope_uptake <- fixed(0.3274)   ; label("Linear binding rate constant ((ng/1e5 cells)/(ug/mL))") # Table 2 K1ci L-DAN = 0.3274 (Kerr 1986)
    bmax_uptake <- fixed(7.9109)   ; label("Saturable binding constant (ng/1e5 cells)")             # Table 2 K2ci L-DAN = 7.9109 (Kerr 1986)
    k_uptake_efflux <- fixed(0.9599)   ; label("Uptake rate constant (1/h)")                            # Table 2 K3ci L-DAN = 0.9599 (Kerr 1986)
    km_uptake <- fixed(0.5861)   ; label("Half-saturation constant (ug/mL)")                      # Table 2 Kici L-DAN = 0.5861 (Kerr 1986)
    slope_efflux <- fixed(1.0)      ; label("Cellular efflux rate constant / MDR control ((ng/1e5 cells)/(ug/mL))")
    # ^^ k5ci is the paper's MDR control variable. Figures 5-9 vary K5ci over
    #    1-10, with 1 the baseline (DOX-sensitive) and 10 strongly resistant;
    #    Figure 9 uses the mid-range value 5. Table 2 does not tabulate a base
    #    value because K5ci IS the varied quantity, so the baseline is 1.0 in
    #    the same units as k1ci (El-Kareh and Secomb efflux term). Raise it to
    #    represent multidrug resistance.

    # --- Hyperthermia schedule (Methods; default = the 60-min continuous
    #     window applied at the systemic TSL peak used for Figures 3B/4/6). A
    #     single continuous window [theat_start, theat_end]; fractional
    #     schedules use the same equations solved piecewise (vignette Errata).
    theat_start <- fixed(0) ; label("Hyperthermia start time (h)")  # Methods: heating initiated at the TSL plasma peak (t = 0) for the base case
    theat_end <- fixed(1)   ; label("Hyperthermia end time (h)")    # Methods: 60-min continuous hyperthermia for the base case (Figures 3B, 4, 6)
  })

  model({
    # ===================================================================
    # Unit conversions to the HOURS time base.
    # ===================================================================
    r37 <- 3600 / time_constant_release_37c         # 37 C characteristic release rate (1/h)
    r42 <- 3600 / time_constant_release_42c         # 42 C characteristic release rate (1/h)
    fpst_h <- q_tumor_plasma * 3600       # systemic-to-tumor plasma flow (mL/(mL.h))
    ttran_h <- ttran / 3600     # tumor transit time (h)
    # (ng/1e5 cells) -> (ug/mL) using the tumor cell density: a per-cell
    # amount of 1 ng/1e5 cells at rho_cells cells/mL is rho_cells/1e8 ug/mL.
    conv <- density_cell_tumor / 1e8
    # systemic plasma -> (VpT/(VpS.vp)) scales a tumor-volume-referenced flux
    # to a systemic-plasma concentration change (Eqs 1a terms 2 and 4).
    vfac <- v_tumor_plasma / (v_systemic_plasma * vp)

    # ===================================================================
    # Temperature regime. hyper = 1 during the hyperthermia window.
    # ===================================================================
    hyper <- (t >= theat_start) * (t < theat_end)
    alpha_cur <- hyper * f_release_42c + (1 - hyper) * f_release_37c
    r_cur <- hyper * r42 + (1 - hyper) * r37
    # Time reference for the EES release: time since heating onset during
    # hyperthermia, time since dose otherwise. The paper writes RlsT,e with a
    # bare t; regime-relative time is required for the delayed-heating results
    # (Figures 5, 8) to be finite rather than collapsing to zero release. The
    # EES TSL pool is minor (slow Ppelip transvascular transport), so this
    # choice is numerically negligible; see the vignette Errata.
    trel <- hyper * (t - theat_start) + (1 - hyper) * t

    # ===================================================================
    # Release-rate functions (Eqs 1b, 1c, 2b).
    # ===================================================================
    # Systemic plasma TSL release, always at 37 C (Eq 2b, theta = 37).
    rls_s <- f_release_37c * r37 * exp(-r37 * t) /
      (1 - f_release_37c + f_release_37c * exp(-r37 * t))
    # Tumor EES TSL release (Eq 2b, theta = current regime).
    rls_te <- alpha_cur * r_cur * exp(-r_cur * trel) /
      (1 - alpha_cur + alpha_cur * exp(-r_cur * trel))
    # Fraction released during tumor transit (Eq 1b). During hyperthermia it
    # is the 42 C burst alpha42*(1 - exp(-R42*ttran)); at 37 C it is the slow
    # transit-loss form, floored at 0 (the printed 37 C expression evaluates
    # to a negligibly small, marginally negative number near t = 0).
    floss_hot <- f_release_42c * (1 - exp(-r42 * ttran_h))
    floss_cold <- 1 - (1 - f_release_37c + f_release_37c * exp(-r37 * (t - ttran_h))) /
      (1 - f_release_37c + f_release_37c * exp(-r37 * t))
    floss <- hyper * floss_hot + (1 - hyper) * max(floss_cold, 0)
    # Average liposomal DOX concentration in tumor plasma, plug-flow transit
    # with temperature-dependent release (Eq 1c).
    clip_pt_avg <- clip_ps *
      (1 - alpha_cur + (alpha_cur / (r_cur * ttran_h)) * (1 - exp(-r_cur * ttran_h)))

    # ===================================================================
    # Cellular uptake (Eq 6b): linear + saturable influx - efflux, net flux
    # into cells in (ug/mL)/h.
    #
    # El-Kareh and Secomb write the intracellular pool in per-cell units
    # (ng/1e5 cells) with k1ci/k2ci in matching units and k5ci a dimensionless
    # efflux coefficient (the paper's MDR control, varied 1-10). The influx
    # terms are converted to the (ug/mL) state basis via conv (= rho_cells /
    # 1e8). The efflux term is k3ci*k5ci*cdox_it with NO conv: cdox_it is
    # already the (ug/mL) state, and converting it back to per-cell units for
    # the efflux coefficient cancels conv exactly
    # (conv * k5ci * (cdox_it / conv) = k5ci * cdox_it).
    # ===================================================================
    uptake <- conv * k_uptake_efflux * (slope_uptake * cdox_et + bmax_uptake * cdox_et / (km_uptake + cdox_et)) -
      k_uptake_efflux * slope_efflux * cdox_it

    # ===================================================================
    # Liposomal DOX. Eq 1a (systemic plasma) and Eq 2a (tumor EES).
    # ===================================================================
    d/dt(clip_ps) <- -rls_s * clip_ps -
      fpst_h * vfac * clip_ps * floss -
      kelim_lip * clip_ps -
      ppe_lip * vfac * (clip_pt_avg - clip_et)                               # Eq 1a
    d/dt(clip_et) <- -rls_te * clip_et +
      (ppe_lip / few_tumor) * (clip_pt_avg - clip_et)                              # Eq 2a

    # ===================================================================
    # Free DOX. Eqs 3-7.
    # ===================================================================
    d/dt(cdox_ps) <- -(v_tumor_plasma / vdist) * (fpst_h / vp) * (cdox_ps - cdox_pt) -
      kelim_dox * cdox_ps +
      kltsp * cdox_lt -
      ksplt * cdox_ps +
      rls_s * clip_ps * (v_systemic_plasma / vdist)                                       # Eq 3
    d/dt(cdox_lt) <- -kltsp * cdox_lt + ksplt * cdox_ps                     # Eq 4
    d/dt(cdox_pt) <- (fpst_h / vp) * (cdox_ps - cdox_pt) -
      (ppe_dox / vp) * (cdox_pt - cdox_et) +
      (fpst_h / vp) * clip_ps * floss                                       # Eq 5
    d/dt(cdox_et) <- (ppe_dox / few_tumor) * (cdox_pt - cdox_et) -
      (fiw_tumor / few_tumor) * uptake +
      rls_te * clip_et                                                      # Eq 6a
    d/dt(cdox_it) <- uptake                                                 # Eq 7

    # ===================================================================
    # Initial condition: the dose enters as the initial systemic liposomal
    # concentration (Table 1 C0,lip,sys). All other states start at 0.
    # ===================================================================
    clip_ps(0) <- c0lip

    # Mean tumor DOX concentration (Methods: Cmean = Ci*vi + Ce*ve + Cp*vp),
    # the quantity compared against Motamarry 2019 mean tumor uptake.
    cmean <- cdox_it * fiw_tumor + cdox_et * few_tumor + cdox_pt * vp

    # Deterministic mechanistic model: the source reports no between-subject
    # variability and no residual-error magnitude, so no random effects or
    # error model are specified.
  })
}
