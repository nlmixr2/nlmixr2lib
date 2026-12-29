Li_2026_bbt_pei100_mouse <- function() {
  description <- paste(
    "Preclinical (mouse).",
    "One-compartment lymphatic-transport PK model (termed a PBPK model by the",
    "authors) for positively charged 100-nm SICTERS micelles (PEI-100:",
    "DSPE-PEG2000/DSPE-PEG2000-PEI1800 encapsulating BBT, diameter 97.3 nm,",
    "zeta potential +11.5 mV) in the popliteal lymph node (PLN) after a single",
    "subcutaneous footpad injection (0.15 mg BBT in 50 uL). Unidirectional",
    "first-order influx from afferent lymphatic vessels (depot, ka) into the",
    "PLN (lnode) and first-order efflux into efferent lymphatic vessels (kel,",
    "the paper's kb) yield the biexponential concentration profile",
    "C(t) = A * (exp(-kb * t) - exp(-ka * t)) with apparent PLN distribution",
    "mass V/F = ka * X0 / (A * (ka - kb)). Fitted per mouse (n = 3) by",
    "unweighted nonlinear least squares (MATLAB LsqCurvefit); typical values",
    "are arithmetic means across Mice 1-3 and diagonal between-mouse variances",
    "are derived from the sample coefficients of variation. Residual error SD",
    "was not reported and is held at zero.",
    sep = " "
  )
  reference <- paste(
    "Li Y, Lin H, Yu S, Liao Y, Huang T, Xiao Z, Lu W.",
    "Non-Invasively Quantitative Raman Imaging for Calculation of Lymphatic",
    "Transport Kinetics of Micelles in Mice.",
    "Adv Sci (Weinh). 2026;13(65):e77634.",
    "doi:10.1002/advs.77634.",
    sep = " "
  )
  vignette <- "Li_2026_bbt_micelles_mouse"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/g"
  )
  dosing <- "depot"

  compartmentData <- list(
    # Afferent lymphatic vessel / SC footpad absorption pool (Xa in Eqs. 3-5).
    depot = list(analyte = "BBT", units = "mg", specimen = "administration site", verified = TRUE),
    # Draining popliteal lymph node (X in Eqs. 1, 3, 8-9). Concentration is
    # quantified non-invasively by Raman imaging (894 cm-1) calibrated in mg/g
    # and verified against weighed, homogenised PLN tissue extracts (Fig. 2h).
    lnode = list(analyte = "BBT", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female, 6-8 weeks old; C57BL/6 and BALB/c acquired in Methods, imaging strain not separately specified)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    sex_female_pct = 100,
    disease_state = "Healthy (depilated hind limb under isoflurane anesthesia for non-invasive Raman imaging)",
    dose_range = "Single 0.15 mg BBT dose (50 uL of 3 mg/mL PEI-100 SICTERS micellar solution) injected subcutaneously into the footpad.",
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "PEI-100 micelles: DSPE-PEG2000 (0.7 mg) + DSPE-PEG2000-PEI1800 (0.3 mg)",
      "encapsulating BBT (1 mg), hydrodynamic diameter 97.28 +/- 2.11 nm,",
      "PDI 0.14 +/- 0.06, zeta potential +11.47 +/- 0.61 mV, BBT encapsulation",
      "efficiency 56.79 +/- 3.33% (Fig. S1a). Continuous non-invasive Raman",
      "imaging (785 nm, 894 cm-1 peak) acquired at 30, 60, 90, 120, 150, 180,",
      "210 and 240 min post-injection in Mice 1-3 (Figs. 3a, 4b, S6, S7).",
      "Individual mouse fits (R^2 = 0.9969, 0.9974, 0.9961) are printed inside",
      "Figs. 4b, S6c and S7c. Mouse body weight was not reported."
    )
  )

  ini({
    # Typical structural parameters: arithmetic means of the 3 individual mouse
    # LsqCurvefit estimates printed in Fig. 4b (Mouse 1), Fig. S6c (Mouse 2)
    # and Fig. S7c (Mouse 3), with V/F = ka * X0 / (A * (ka - kb)) and
    # X0 = 0.15 mg BBT (Eqs. 9-10).
    lka      <- log(0.010233) ; label("Influx rate constant from afferent lymphatic vessels to popliteal lymph node ka (1/min)")  # Mean of Mice 1-3: 0.0123 (Fig 4b), 0.0100 (Fig S6c), 0.0084 (Fig S7c) 1/min; Fig 4c
    lkel     <- log(0.007333) ; label("Efflux rate constant from popliteal lymph node to efferent lymphatic vessels kb (1/min)")  # Mean of Mice 1-3: 0.0062 (Fig 4b), 0.0084 (Fig S6c), 0.0074 (Fig S7c) 1/min; Fig 4c
    lv_lnode <- log(0.209203) ; label("Apparent popliteal lymph node distribution mass V/F (g)")                                  # Derived via Eq 9-10 from A = 1.2, 5.0, 6.7 mg/g (X0 = 0.15 mg): V/F = 0.2520, 0.1875, 0.1881 g

    # Between-mouse variability: log-normal variance omega^2 = log(1 + CV^2)
    # from the sample SD / mean (n = 3) across Mice 1-3 (Fig 4b, S6c, S7c).
    etalka      ~ 0.036043  # Sample CV of ka across Mice 1-3 = 19.16% (SD 0.001960 / mean 0.010233): log(1 + 0.1916^2)
    etalkel     ~ 0.022311  # Sample CV of kb across Mice 1-3 = 15.02% (SD 0.001102 / mean 0.007333): log(1 + 0.1502^2)
    etalv_lnode ~ 0.030976  # Sample CV of V/F across Mice 1-3 = 17.74% (SD 0.037107 / mean 0.209203): log(1 + 0.1774^2)

    # Residual error: unweighted nonlinear least squares (LsqCurvefit) reports
    # R^2 = 0.9969, 0.9974, 0.9961 (Figs 4b, S6c, S7c) but no residual SD.
    addSd_Clnode <- fixed(0) ; label("Additive residual error on popliteal lymph node concentration; not reported (mg/g)")  # Not reported in Li 2026; LsqCurvefit R^2 > 0.996
  })

  model({
    # 1. Individual PK parameters
    ka      <- exp(lka + etalka)
    kel     <- exp(lkel + etalkel)
    v_lnode <- exp(lv_lnode + etalv_lnode)

    # 2. ODE system -- Li 2026 Eqs. (1), (3) and (5)
    #    dXa/dt = -ka * Xa   (depot holds afferent lymphatic amount Xa)
    #    dX/dt  =  ka * Xa - kb * X   (lnode holds PLN amount X; kel = kb)
    d/dt(depot) <- -ka * depot
    d/dt(lnode) <-  ka * depot - kel * lnode

    # 3. Observation -- Li 2026 Eq. (9): C(t) = X(t) / V
    #    With dose in mg and apparent PLN mass v_lnode = V/F in g, Clnode is in mg/g.
    Clnode <- lnode / v_lnode
    Clnode ~ add(addSd_Clnode)
  })
}
