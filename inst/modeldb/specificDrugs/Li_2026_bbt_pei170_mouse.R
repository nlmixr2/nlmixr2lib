Li_2026_bbt_pei170_mouse <- function() {
  description <- paste(
    "Preclinical (mouse).",
    "One-compartment lymphatic-transport PK model (termed a PBPK model by the",
    "authors) for positively charged 170-nm SICTERS micelles (PEI-170:",
    "DSPE-PEG2000/DSPE-PEG2000-PEI1800 encapsulating BBT, diameter 167.7 nm,",
    "zeta potential +10.0 mV) in the popliteal lymph node (PLN) after a single",
    "subcutaneous footpad injection (0.15 mg BBT in 50 uL). Unidirectional",
    "first-order influx from afferent lymphatic vessels (depot, ka) into the",
    "PLN (lnode) and first-order efflux into efferent lymphatic vessels (kel,",
    "the paper's kb) yield the biexponential concentration profile",
    "C(t) = A * (exp(-kb * t) - exp(-ka * t)) with apparent PLN distribution",
    "mass V/F = ka * X0 / (A * (ka - kb)). Fitted per mouse (n = 3) by",
    "unweighted nonlinear least squares (MATLAB LsqCurvefit); typical values",
    "are arithmetic means across Mice 4-6 and diagonal between-mouse variances",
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
    dose_range = "Single 0.15 mg BBT dose (50 uL of 3 mg/mL PEI-170 SICTERS micellar solution) injected subcutaneously into the footpad.",
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "PEI-170 micelles: DSPE-PEG2000 (0.7 mg) + DSPE-PEG2000-PEI1800 (0.3 mg)",
      "encapsulating BBT (1 mg) sonicated 10 min, hydrodynamic diameter",
      "167.67 +/- 3.58 nm, PDI 0.16 +/- 0.01, zeta potential +9.97 +/- 0.61 mV,",
      "BBT encapsulation efficiency 57.12 +/- 1.00% (Fig. S1a). Continuous",
      "non-invasive Raman imaging (785 nm, 894 cm-1 peak) acquired at 30, 60,",
      "90, 120, 150, 180, 210 and 240 min post-injection in Mice 4-6 (Figs. 4b,",
      "S8, S9, S10). Individual mouse fits (R^2 = 0.9953, 0.9907, 0.9917) are",
      "printed inside Figs. 4b, S8c, S9c and S10c. Mouse body weight was not",
      "reported."
    )
  )

  ini({
    # Typical structural parameters: arithmetic means of the 3 individual mouse
    # LsqCurvefit estimates printed in Fig. 4b / Fig. S8c (Mouse 4), Fig. S9c
    # (Mouse 5) and Fig. S10c (Mouse 6), with V/F = ka * X0 / (A * (ka - kb))
    # and X0 = 0.15 mg BBT (Eqs. 9-10).
    lka      <- log(0.028200) ; label("Influx rate constant from afferent lymphatic vessels to popliteal lymph node ka (1/min)")  # Mean of Mice 4-6: 0.0296 (Fig 4b/S8c), 0.0269 (Fig S9c), 0.0281 (Fig S10c) 1/min; Fig 4c
    lkel     <- log(0.004167) ; label("Efflux rate constant from popliteal lymph node to efferent lymphatic vessels kb (1/min)")  # Mean of Mice 4-6: 0.0044 (Fig 4b/S8c), 0.0044 (Fig S9c), 0.0037 (Fig S10c) 1/min; Fig 4c
    lv_lnode <- log(0.471823) ; label("Apparent popliteal lymph node distribution mass V/F (g)")                                  # Derived via Eq 9-10 from A = 0.37, 0.37, 0.38 mg/g (X0 = 0.15 mg): V/F = 0.4762, 0.4847, 0.4546 g

    # Between-mouse variability: log-normal variance omega^2 = log(1 + CV^2)
    # from the sample SD / mean (n = 3) across Mice 4-6 (Figs 4b, S8c-S10c).
    etalka      ~ 0.002299  # Sample CV of ka across Mice 4-6 = 4.80% (SD 0.001353 / mean 0.028200): log(1 + 0.0480^2)
    etalkel     ~ 0.009364  # Sample CV of kb across Mice 4-6 = 9.70% (SD 0.000404 / mean 0.004167): log(1 + 0.0970^2)
    etalv_lnode ~ 0.001080  # Sample CV of V/F across Mice 4-6 = 3.29% (SD 0.015513 / mean 0.471823): log(1 + 0.0329^2)

    # Residual error: unweighted nonlinear least squares (LsqCurvefit) reports
    # R^2 = 0.9953, 0.9907, 0.9917 (Figs 4b, S8c-S10c) but no residual SD.
    addSd_Clnode <- fixed(0) ; label("Additive residual error on popliteal lymph node concentration; not reported (mg/g)")  # Not reported in Li 2026; LsqCurvefit R^2 > 0.990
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
