Wang_2019_gadopentetate_aath <- function() {
  description <- paste(
    "Adiabatic Approximation to the Tissue Homogeneity (AATH) DCE-MRI two-compartment exchange",
    "tracer-kinetic model of gadopentetate dimeglumine (Magnevist) in human uterine cervical",
    "tissue (normal cervix and uterine cervical carcinoma). Driven by a measured or assumed",
    "arterial plasma input function (CP_GADOPENTETATE_MM, no dosing events), the tracer traverses",
    "the plug-flow capillary space over mean vascular transit time Tc = Vp/Fp and enters the",
    "well-mixed extravascular extracellular space (isf) with extraction fraction",
    "E = 1 - exp(-PS/Fp) and efflux rate constant kep = E*Fp/Ve (St Lawrence and Lee 1998 /",
    "Koh 2011 AATH form; corrects two typesetting omissions in Wang 2019 Eq. 3). Realised in",
    "rxode2 via two linear ODEs and exact transit-time delay(). Parameters are the Table 3 group",
    "means of per-ROI median voxel fits for normal cervix (103 ROIs) and cervical carcinoma",
    "lesions (107 ROIs), selected by TUMTP_CERVICAL; no between-ROI random effects or",
    "residual-error model were reported.",
    sep = " "
  )
  reference <- paste(
    "Wang X, Lin W, Mao Y, Peng W, Song J, Lu Y, Zhao Y, Koh TS, Hou Z, Yan Z. (2019).",
    "A Comparative Study of Two-Compartment Exchange Models for Dynamic Contrast-Enhanced MRI",
    "in Characterizing Uterine Cervical Carcinoma.",
    "Contrast Media Mol Imaging 2019:3168416. doi:10.1155/2019/3168416.",
    sep = " "
  )
  vignette <- "Wang_2019_gadopentetate"

  # qcum_aif is an auxiliary cumulative arterial delivery state used to compute the exact
  # plug-flow vascular transit boxcar qcum_aif(t) - delay(qcum_aif, Tc); it has no separate
  # anatomical meaning of its own.
  paper_specific_compartments <- c("qcum_aif")

  paper_specific_parameters <- c(
    "fp_cervix_norm",
    "ve_cervix_norm",
    "fp_cervix_tumor",
    "ve_cervix_tumor"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no dosing events; tissue concentration is driven by the measured arterial plasma",
      "input function CP_GADOPENTETATE_MM)"
    ),
    concentration = "mmol/L"
  )

  covariateData <- list(
    CP_GADOPENTETATE_MM = list(
      description = paste(
        "Arterial plasma gadopentetate dimeglumine concentration (arterial input function, AIF)",
        "sampled from the iliac artery during DCE-MRI"
      ),
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates linearly",
        "between DCE-MRI frames (2 s temporal resolution over 180 scans in Wang 2019). Supply",
        "0 before contrast arrival. Because the AATH operator is linear and homogeneous in",
        "concentration, any self-consistent concentration unit may be supplied and Cc shares it.",
        sep = " "
      ),
      source_name = "AIF"
    ),
    TUMTP_CERVICAL = list(
      description = paste(
        "1 = uterine cervical carcinoma lesion region of interest (ROI); 0 = normal cervical",
        "tissue ROI"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal cervical tissue ROI)",
      notes = paste(
        "ROI-level indicator selecting the 'AATH-cervix cancer' (1) vs 'AATH-normal cervix' (0)",
        "rows of Wang 2019 Table 3. Twenty-four of the 36 cancer patients with smaller masses",
        "contributed both lesion ROIs and normal-tissue ROIs.",
        sep = " "
      ),
      source_name = "AATH-cervix cancer / AATH-normal cervix"
    )
  )

  compartmentData <- list(
    qcum_aif = list(
      analyte = "gadopentetate",
      units = "mmol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    isf = list(
      analyte = "gadopentetate",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53,
    n_studies = 1,
    n_rois = 210,
    age_range = paste(
      "41-75 years (mean 50.4 years in 68 screened female patients, Section 2.1;",
      "Table 1 prints 42 (42-75) years for the 36 cervical cancer patients)"
    ),
    sex_female_pct = 100,
    disease_state = paste(
      "Uterine cervical carcinoma (n = 36 patients, 107 lesion ROIs: 34 squamous cell carcinoma,",
      "2 adenocarcinoma; FIGO 2009 stage Ib n = 17, IIa n = 14, IIb n = 5; 6 well-differentiated,",
      "30 moderately differentiated) and healthy female controls (n = 17; plus 24 cancer patients",
      "with smaller masses contributing 103 normal cervical tissue ROIs)"
    ),
    dose_range = paste(
      "Single IV bolus of gadopentetate dimeglumine (Magnevist) 0.1 mmol/kg at 2 mL/s prior to",
      "3.0 T 3D spoiled gradient echo DCE-MRI (180 scans at 2 s resolution, 6 min)"
    ),
    regions = "China (The Second Affiliated Hospital and Yuying Children's Hospital of Wenzhou Medical University, Wenzhou)",
    notes = paste(
      "Wang 2019 Section 2.1 and Table 1. Voxel-level tissue curves inside manually drawn ROIs",
      "(>= 10 voxels on the central four slices) were fitted individually in MItalytics using an",
      "iliac-artery AIF; each ROI was represented by the median of its voxel fits (averaged across",
      "two observers, lesion ICC 0.922-0.975 for AATH). Table 3 summarises the ROI values as mean +/- SD."
    )
  )

  ini({
    # Wang 2019 Table 3 'Comparison of model parameters between cervix carcinoma and normal cervix
    # tissue', AATH rows. Values are across-ROI means of per-ROI median voxel fits, held fixed here;
    # across-ROI SDs are quoted in comments without random effects.

    # Normal cervical tissue ROIs (n = 103) -- reference (TUMTP_CERVICAL = 0)
    fp_cervix_norm <- fixed(44.57)
    label("Tissue plasma blood flow Fp, normal cervix (mL/min/100 mL)") # Table 3 'AATH-normal cervix' Fp = 44.57 +/- 23.23 mL/min/100 mL
    vp_cervix_norm <- fixed(1.27)
    label("Tissue intravascular plasma volume Vp, normal cervix (mL/100 mL)") # Table 3 'AATH-normal cervix' Vp = 1.27 +/- 1.25 mL/100 mL
    ve_cervix_norm <- fixed(32.15)
    label("Extravascular extracellular (interstitial) volume Ve, normal cervix (mL/100 mL)") # Table 3 'AATH-normal cervix' Ve = 32.15 +/- 14.32 mL/100 mL
    ps_cervix_norm <- fixed(10.40)
    label("Vascular permeability-surface area product PS, normal cervix (mL/min/100 mL)") # Table 3 'AATH-normal cervix' PS = 10.40 +/- 6.43 mL/min/100 mL

    # Cervical carcinoma lesion ROIs (n = 107; TUMTP_CERVICAL = 1)
    fp_cervix_tumor <- fixed(34.13)
    label("Tissue plasma blood flow Fp, cervical carcinoma (mL/min/100 mL)") # Table 3 'AATH- cervix cancer' Fp = 34.13 +/- 15.15 mL/min/100 mL
    vp_cervix_tumor <- fixed(2.55)
    label("Tissue intravascular plasma volume Vp, cervical carcinoma (mL/100 mL)") # Table 3 'AATH- cervix cancer' Vp = 2.55 +/- 2.30 mL/100 mL
    ve_cervix_tumor <- fixed(17.03)
    label("Extravascular extracellular (interstitial) volume Ve, cervical carcinoma (mL/100 mL)") # Table 3 'AATH- cervix cancer' Ve = 17.03 +/- 10.80 mL/100 mL
    ps_cervix_tumor <- fixed(8.88)
    label("Vascular permeability-surface area product PS, cervical carcinoma (mL/min/100 mL)") # Table 3 'AATH- cervix cancer' PS = 8.88 +/- 4.28 mL/min/100 mL

    # No residual-error model was reported (constrained nonlinear least-squares fit in MItalytics);
    # zero additive SD keeps the model a typical-value predictor of tissue concentration.
    addSd <- fixed(0)
    label("Additive residual SD of tissue gadopentetate concentration; not reported (mmol/L)") # not reported (Section 2.4 nonlinear optimization)
  })

  model({
    # Measured arterial plasma input function, interpolated linearly between scans.
    linear(CP_GADOPENTETATE_MM)

    # ROI-level parameter selection; convert per-100 mL tissue units to per-mL tissue fractions.
    fp <- ((1 - TUMTP_CERVICAL) * fp_cervix_norm + TUMTP_CERVICAL * fp_cervix_tumor) / 100
    vp <- ((1 - TUMTP_CERVICAL) * vp_cervix_norm + TUMTP_CERVICAL * vp_cervix_tumor) / 100
    ve <- ((1 - TUMTP_CERVICAL) * ve_cervix_norm + TUMTP_CERVICAL * ve_cervix_tumor) / 100
    ps <- ((1 - TUMTP_CERVICAL) * ps_cervix_norm + TUMTP_CERVICAL * ps_cervix_tumor) / 100

    # Capillary mean transit time Tc = Vp/Fp (min), first-pass extraction fraction E, and
    # interstitial efflux rate constant kep (1/min). Note: Wang 2019 Eq. 3 prints 't - Fp/Vp'
    # (dimensionally inverted) and omits the vascular phase [u(t) - u(t - Tc)]; the full
    # St Lawrence & Lee 1998 / Koh 2011 AATH form (refs 21-22, implemented in MItalytics) is
    # encoded here.
    tc <- vp / fp
    efrac <- 1 - exp(-ps / fp)
    kep <- efrac * fp / ve

    # Cumulative arterial plasma delivery (mmol/L tissue); boxcar convolution
    # AIF * Fp * [u(t) - u(t - Tc)] equals qcum_aif(t) - qcum_aif(t - Tc).
    d/dt(qcum_aif) <- fp * CP_GADOPENTETATE_MM
    qcum_aif(0) <- 0
    vp_tiss <- qcum_aif - delay(qcum_aif, tc)

    # Undelayed interstitial pool driven by Fp * E * AIF(t) and decaying at kep; because the
    # equation is linear time-invariant with zero initial state, delay(isf, Tc) equals the exact
    # convolution AIF * Fp * E * exp(-kep * (t - Tc)) * u(t - Tc).
    d/dt(isf) <- fp * efrac * CP_GADOPENTETATE_MM - kep * isf
    isf(0) <- 0
    ve_tiss <- delay(isf, tc)

    # Total tissue tracer concentration Ctiss(t) (AATH).
    Cc <- vp_tiss + ve_tiss
    Cc ~ add(addSd)
  })
}
