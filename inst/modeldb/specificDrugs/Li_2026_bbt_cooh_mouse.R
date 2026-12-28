Li_2026_bbt_cooh_mouse <- function() {
  description <- paste(
    "Preclinical (mouse).",
    "One-compartment lymphatic-transport PK model (termed a PBPK model by the",
    "authors) for negatively charged 100-nm SICTERS micelles (COOH:",
    "DSPE-PEG2000-COOH encapsulating BBT, diameter 93.9 nm, zeta potential",
    "-32.1 mV) in the popliteal lymph node (PLN) after a single subcutaneous",
    "footpad injection (0.15 mg BBT in 50 uL). Unidirectional first-order",
    "influx from afferent lymphatic vessels (depot, ka) into the PLN (lnode)",
    "and first-order efflux into efferent lymphatic vessels (kel, the paper's",
    "kb) yield the biexponential concentration profile",
    "C(t) = A * (exp(-kb * t) - exp(-ka * t)) with apparent PLN distribution",
    "mass V/F = ka * X0 / (A * (ka - kb)). Fitted per mouse (n = 3) by",
    "unweighted nonlinear least squares (MATLAB LsqCurvefit); typical values",
    "are arithmetic means across Mice 7-9 and diagonal between-mouse variances",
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
    dose_range = "Single 0.15 mg BBT dose (50 uL of 3 mg/mL COOH SICTERS micellar solution) injected subcutaneously into the footpad.",
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "COOH micelles: DSPE-PEG2000-COOH (1 mg) encapsulating BBT (1 mg),",
      "hydrodynamic diameter 93.85 +/- 3.29 nm, PDI 0.15 +/- 0.02, zeta",
      "potential -32.13 +/- 1.1 mV, BBT encapsulation efficiency",
      "76.36 +/- 4.8% (Fig. S1a). Continuous non-invasive Raman imaging",
      "(785 nm, 894 cm-1 peak) acquired at 30, 60, 90, 120, 150, 180, 210 and",
      "240 min post-injection in Mice 7-9 (Figs. S11, S12, S13). Individual",
      "mouse fits (R^2 = 0.9947, 0.9953, 0.9977) are printed inside Figs. S11c,",
      "S12c and S13c. Mouse body weight was not reported."
    )
  )

  ini({
    # Typical structural parameters: arithmetic means of the 3 individual mouse
    # LsqCurvefit estimates printed in Fig. S11c (Mouse 7), Fig. S12c (Mouse 8)
    # and Fig. S13c (Mouse 9), with V/F = ka * X0 / (A * (ka - kb)) and
    # X0 = 0.15 mg BBT (Eqs. 9-10).
    lka      <- log(0.013767) ; label("Influx rate constant from afferent lymphatic vessels to popliteal lymph node ka (1/min)")  # Mean of Mice 7-9: 0.0129 (Fig S11c), 0.0114 (Fig S12c), 0.0170 (Fig S13c) 1/min; Fig S24
    lkel     <- log(0.006500) ; label("Efflux rate constant from popliteal lymph node to efferent lymphatic vessels kb (1/min)")  # Mean of Mice 7-9: 0.0067 (Fig S11c), 0.0079 (Fig S12c), 0.0049 (Fig S13c) 1/min; Fig S24
    lv_lnode <- log(0.166890) ; label("Apparent popliteal lymph node distribution mass V/F (g)")                                  # Derived via Eq 9-10 from A = 1.96, 3.52, 1.04 mg/g (X0 = 0.15 mg): V/F = 0.1592, 0.1388, 0.2026 g

    # Between-mouse variability: log-normal variance omega^2 = log(1 + CV^2)
    # from the sample SD / mean (n = 3) across Mice 7-9 (Figs S11c-S13c).
    etalka      ~ 0.043385  # Sample CV of ka across Mice 7-9 = 21.06% (SD 0.002899 / mean 0.013767): log(1 + 0.2106^2)
    etalkel     ~ 0.052559  # Sample CV of kb across Mice 7-9 = 23.23% (SD 0.001510 / mean 0.006500): log(1 + 0.2323^2)
    etalv_lnode ~ 0.037450  # Sample CV of V/F across Mice 7-9 = 19.53% (SD 0.032601 / mean 0.166890): log(1 + 0.1953^2)

    # Residual error: unweighted nonlinear least squares (LsqCurvefit) reports
    # R^2 = 0.9947, 0.9953, 0.9977 (Figs S11c-S13c) but no residual SD.
    addSd_Clnode <- fixed(0) ; label("Additive residual error on popliteal lymph node concentration; not reported (mg/g)")  # Not reported in Li 2026; LsqCurvefit R^2 > 0.994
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
