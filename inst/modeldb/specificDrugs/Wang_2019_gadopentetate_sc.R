Wang_2019_gadopentetate_sc <- function() {
  description <- paste(
    "Standard two-compartment exchange (SC / 2CXM) DCE-MRI tracer-kinetic model of gadopentetate",
    "dimeglumine (Magnevist) in human uterine cervical tissue (normal cervix and uterine cervical",
    "carcinoma). Driven by a measured or assumed arterial plasma input function",
    "(CP_GADOPENTETATE_MM, no dosing events), the tracer enters the cervical intravascular plasma",
    "space (cervix_plasma) at tissue plasma flow Fp, leaves via venous outflow at Fp/Vp, and",
    "exchanges bidirectionally with the extravascular extracellular space (isf) at permeability-",
    "surface area product PS. Observed tissue concentration Cc is the sum of intravascular and",
    "interstitial pools per unit tissue volume, exactly reproducing the bi-exponential impulse",
    "response of Wang 2019 Eqs. 1a-1c. Parameters are the Table 3 group means of per-ROI median",
    "voxel fits for normal cervix (103 ROIs) and cervical carcinoma lesions (107 ROIs), selected by",
    "TUMTP_CERVICAL; no between-ROI random effects or residual-error model were reported.",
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
        "0 before contrast arrival. Because the 2CXM ODEs are linear and homogeneous in",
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
        "ROI-level indicator selecting the 'SC-cervix cancer' (1) vs 'SC-normal cervix' (0) rows",
        "of Wang 2019 Table 3. Twenty-four of the 36 cancer patients with smaller masses",
        "contributed both lesion ROIs and normal-tissue ROIs.",
        sep = " "
      ),
      source_name = "SC-cervix cancer / SC-normal cervix"
    )
  )

  compartmentData <- list(
    cervix_plasma = list(
      analyte = "gadopentetate",
      units = "mmol/L",
      specimen = "plasma",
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
      "two observers, lesion ICC 0.857-0.980 for SC). Table 3 summarises the ROI values as mean +/- SD."
    )
  )

  ini({
    # Wang 2019 Table 3 'Comparison of model parameters between cervix carcinoma and normal cervix
    # tissue', Standard two-Compartment (SC) model rows. Values are across-ROI means of per-ROI
    # median voxel fits, held fixed here; across-ROI SDs are quoted in comments without random effects.

    # Normal cervical tissue ROIs (n = 103) -- reference (TUMTP_CERVICAL = 0)
    fp_cervix_norm <- fixed(19.51)
    label("Tissue plasma blood flow Fp, normal cervix (mL/min/100 mL)") # Table 3 'SC-normal cervix' Fp = 19.51 +/- 15.96 mL/min/100 mL
    vp_cervix_norm <- fixed(6.00)
    label("Tissue intravascular plasma volume Vp, normal cervix (mL/100 mL)") # Table 3 'SC-normal cervix' Vp = 6.00 +/- 7.65 mL/100 mL
    ve_cervix_norm <- fixed(29.95)
    label("Extravascular extracellular (interstitial) volume Ve, normal cervix (mL/100 mL)") # Table 3 'SC-normal cervix' Ve = 29.95 +/- 17.33 mL/100 mL
    ps_cervix_norm <- fixed(11.14)
    label("Vascular permeability-surface area product PS, normal cervix (mL/min/100 mL)") # Table 3 'SC-normal cervix' PS = 11.14 +/- 7.18 mL/min/100 mL

    # Cervical carcinoma lesion ROIs (n = 107; TUMTP_CERVICAL = 1)
    fp_cervix_tumor <- fixed(18.48)
    label("Tissue plasma blood flow Fp, cervical carcinoma (mL/min/100 mL)") # Table 3 'SC-cervix cancer' Fp = 18.48 +/- 7.31 mL/min/100 mL
    vp_cervix_tumor <- fixed(6.80)
    label("Tissue intravascular plasma volume Vp, cervical carcinoma (mL/100 mL)") # Table 3 'SC-cervix cancer' Vp = 6.80 +/- 4.24 mL/100 mL
    ve_cervix_tumor <- fixed(19.21)
    label("Extravascular extracellular (interstitial) volume Ve, cervical carcinoma (mL/100 mL)") # Table 3 'SC-cervix cancer' Ve = 19.21 +/- 20.05 mL/100 mL
    ps_cervix_tumor <- fixed(6.21)
    label("Vascular permeability-surface area product PS, cervical carcinoma (mL/min/100 mL)") # Table 3 'SC-cervix cancer' PS = 6.21 +/- 4.40 mL/min/100 mL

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

    # Standard two-compartment exchange ODEs (exact state-space form of Wang 2019 Eqs. 1a-1c).
    # Each state holds tracer amount per unit total tissue volume (mmol/L tissue).
    d/dt(cervix_plasma) <- fp * CP_GADOPENTETATE_MM - ((fp + ps) / vp) * cervix_plasma +
      (ps / ve) * isf
    cervix_plasma(0) <- 0
    d/dt(isf) <- (ps / vp) * cervix_plasma - (ps / ve) * isf
    isf(0) <- 0

    # Total tissue tracer concentration Ctiss(t) (Eq. 1a).
    Cc <- cervix_plasma + isf
    Cc ~ add(addSd)
  })
}
