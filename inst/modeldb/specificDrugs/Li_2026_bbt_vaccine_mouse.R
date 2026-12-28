Li_2026_bbt_vaccine_mouse <- function() {
  description <- paste(
    "Preclinical (mouse).",
    "One-compartment lymphatic-transport PK model (termed a PBPK model by the",
    "authors) for nearly neutral 100-nm SICTERS micellar vaccines (PEI-100",
    "micelles electrostatically loaded with OVA antigen and CpG ODN 1826",
    "adjuvant, diameter 107.4 nm, zeta potential -1.5 mV) in the popliteal",
    "lymph node (PLN) after a single subcutaneous footpad injection (0.15 mg",
    "BBT in 50 uL). Unidirectional first-order influx from afferent lymphatic",
    "vessels (depot, ka) into the PLN (lnode) and first-order efflux into",
    "efferent lymphatic vessels (kel, the paper's kb) yield the biexponential",
    "concentration profile C(t) = A * (exp(-kb * t) - exp(-ka * t)) with",
    "apparent PLN distribution mass V/F = ka * X0 / (A * (ka - kb)). Fitted",
    "per mouse (n = 3) by unweighted nonlinear least squares (MATLAB",
    "LsqCurvefit); typical values are arithmetic means across Mice 10-12 and",
    "diagonal between-mouse variances are derived from the sample coefficients",
    "of variation. Residual error SD was not reported and is held at zero.",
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
    dose_range = "Single 0.15 mg BBT dose (50 uL of 3 mg/mL micellar vaccine solution) injected subcutaneously into the footpad.",
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "Micellar vaccines: PEI-100 micelles (DSPE-PEG2000-PEI1800 to total lipid",
      "mass ratio 0.3) electrostatically adsorbed with OVA (0.4 mg) and CpG ODN",
      "1826 (0.1 mg); hydrodynamic diameter 107.37 +/- 3.40 nm, PDI 0.12 +/- 0.04,",
      "zeta potential -1.5 +/- 0.08 mV, encapsulation efficiency BBT",
      "56.79 +/- 3.33%, OVA 52.15 +/- 2.23%, CpG 51.53 +/- 0.91% (Fig. S1f).",
      "Continuous non-invasive Raman imaging (785 nm, 894 cm-1 peak) acquired at",
      "30, 60, 90, 120, 150, 180, 210 and 240 min post-injection in Mice 10-12",
      "(Figs. S14, S15, S16). Individual mouse fits (R^2 = 0.9950, 0.9939,",
      "0.9973) are printed inside Figs. S14c, S15c and S16c. Mouse body weight",
      "was not reported."
    )
  )

  ini({
    # Typical structural parameters: arithmetic means of the 3 individual mouse
    # LsqCurvefit estimates printed in Fig. S14c (Mouse 10), Fig. S15c
    # (Mouse 11) and Fig. S16c (Mouse 12), with V/F = ka * X0 / (A * (ka - kb))
    # and X0 = 0.15 mg BBT (Eqs. 9-10).
    lka      <- log(0.010700) ; label("Influx rate constant from afferent lymphatic vessels to popliteal lymph node ka (1/min)")  # Mean of Mice 10-12: 0.0094 (Fig S14c), 0.0093 (Fig S15c), 0.0134 (Fig S16c) 1/min; Fig S24
    lkel     <- log(0.007433) ; label("Efflux rate constant from popliteal lymph node to efferent lymphatic vessels kb (1/min)")  # Mean of Mice 10-12: 0.0084 (Fig S14c), 0.0081 (Fig S15c), 0.0058 (Fig S16c) 1/min; Fig S24
    lv_lnode <- log(0.195513) ; label("Apparent popliteal lymph node distribution mass V/F (g)")                                  # Derived via Eq 9-10 from A = 7.62, 7.03, 1.12 mg/g (X0 = 0.15 mg): V/F = 0.1850, 0.1654, 0.2361 g

    # Between-mouse variability: log-normal variance omega^2 = log(1 + CV^2)
    # from the sample SD / mean (n = 3) across Mice 10-12 (Figs S14c-S16c).
    etalka      ~ 0.046671  # Sample CV of ka across Mice 10-12 = 21.86% (SD 0.002339 / mean 0.010700): log(1 + 0.2186^2)
    etalkel     ~ 0.035964  # Sample CV of kb across Mice 10-12 = 19.14% (SD 0.001422 / mean 0.007433): log(1 + 0.1914^2)
    etalv_lnode ~ 0.034317  # Sample CV of V/F across Mice 10-12 = 18.68% (SD 0.036531 / mean 0.195513): log(1 + 0.1868^2)

    # Residual error: unweighted nonlinear least squares (LsqCurvefit) reports
    # R^2 = 0.9950, 0.9939, 0.9973 (Figs S14c-S16c) but no residual SD.
    addSd_Clnode <- fixed(0) ; label("Additive residual error on popliteal lymph node concentration; not reported (mg/g)")  # Not reported in Li 2026; LsqCurvefit R^2 > 0.993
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
