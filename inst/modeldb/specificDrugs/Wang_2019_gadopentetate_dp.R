Wang_2019_gadopentetate_dp <- function() {
  description <- paste(
    "Distributed Parameter (DP) DCE-MRI two-compartment exchange tracer-kinetic model of",
    "gadopentetate dimeglumine (Magnevist) in human uterine cervical tissue (normal cervix and",
    "uterine cervical carcinoma). Driven by a measured or assumed arterial plasma input function",
    "(CP_GADOPENTETATE_MM, no dosing events), the tracer traverses the plug-flow capillary space",
    "over mean vascular transit time Tc = Vp/Fp while exchanging axially with the extravascular",
    "extracellular space according to the Sangren-Sheppard / Koh modified-Bessel impulse residue",
    "function (Wang 2019 Eq. 2). In rxode2, the exact vascular boxcar is computed via delay() on",
    "cumulative arterial delivery (qcum_aif), and the Bessel-integral parenchymal kernel is",
    "represented by a 12-stage transposed Poisson-weighted Erlang ODE cascade (dp_ees1..dp_ees12)",
    "shifted by delay(dp_ees1, Tc), matching Eq. 2 to better than 1e-13 at the published",
    "parameters. Parameters are the Table 3 group means of per-ROI median voxel fits for normal",
    "cervix (103 ROIs) and cervical carcinoma lesions (107 ROIs), selected by TUMTP_CERVICAL; no",
    "between-ROI random effects or residual-error model were reported.",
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

  # qcum_aif holds cumulative arterial delivery for the plug-flow vascular transit boxcar;
  # dp_ees1..dp_ees12 hold the 12-stage transposed Erlang/Poisson ODE expansion of the
  # Bessel-integral parenchymal kernel of Wang 2019 Eq. 2. None has a separate anatomical role.
  paper_specific_compartments <- c("qcum_aif", paste0("dp_ees", 1:12))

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
        "0 before contrast arrival. Because the DP operator is linear and homogeneous in",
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
        "ROI-level indicator selecting the 'DP-cervix cancer' (1) vs 'DP-normal cervix' (0) rows",
        "of Wang 2019 Table 3. Twenty-four of the 36 cancer patients with smaller masses",
        "contributed both lesion ROIs and normal-tissue ROIs.",
        sep = " "
      ),
      source_name = "DP-cervix cancer / DP-normal cervix"
    )
  )

  compartmentData <- list(
    qcum_aif = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees1 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees2 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees3 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees4 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees5 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees6 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees7 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees8 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees9 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees10 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees11 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE),
    dp_ees12 = list(analyte = "gadopentetate", units = "mmol/L", specimen = "not applicable", verified = TRUE)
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
      "two observers, lesion ICC 0.958-0.989 for DP). Table 3 summarises the ROI values as mean +/- SD."
    )
  )

  ini({
    # Wang 2019 Table 3 'Comparison of model parameters between cervix carcinoma and normal cervix
    # tissue', Distributed Parameter (DP) model rows. Values are across-ROI means of per-ROI
    # median voxel fits, held fixed here; across-ROI SDs are quoted in comments without random effects.

    # Normal cervical tissue ROIs (n = 103) -- reference (TUMTP_CERVICAL = 0)
    fp_cervix_norm <- fixed(16.06)
    label("Tissue plasma blood flow Fp, normal cervix (mL/min/100 mL)") # Table 3 'DP-normal cervix' Fp = 16.06 +/- 21.22 mL/min/100 mL
    vp_cervix_norm <- fixed(4.90)
    label("Tissue intravascular plasma volume Vp, normal cervix (mL/100 mL)") # Table 3 'DP-normal cervix' Vp = 4.90 +/- 3.24 mL/100 mL
    ve_cervix_norm <- fixed(31.88)
    label("Extravascular extracellular (interstitial) volume Ve, normal cervix (mL/100 mL)") # Table 3 'DP-normal cervix' Ve = 31.88 +/- 18.41 mL/100 mL
    ps_cervix_norm <- fixed(9.67)
    label("Vascular permeability-surface area product PS, normal cervix (mL/min/100 mL)") # Table 3 'DP-normal cervix' PS = 9.67 +/- 5.62 mL/min/100 mL

    # Cervical carcinoma lesion ROIs (n = 107; TUMTP_CERVICAL = 1)
    fp_cervix_tumor <- fixed(14.83)
    label("Tissue plasma blood flow Fp, cervical carcinoma (mL/min/100 mL)") # Table 3 'DP-cervix cancer' Fp = 14.83 +/- 5.23 mL/min/100 mL
    vp_cervix_tumor <- fixed(4.38)
    label("Tissue intravascular plasma volume Vp, cervical carcinoma (mL/100 mL)") # Table 3 'DP-cervix cancer' Vp = 4.38 +/- 3.06 mL/100 mL
    ve_cervix_tumor <- fixed(16.05)
    label("Extravascular extracellular (interstitial) volume Ve, cervical carcinoma (mL/100 mL)") # Table 3 'DP-cervix cancer' Ve = 16.05 +/- 13.34 mL/100 mL
    ps_cervix_tumor <- fixed(8.13)
    label("Vascular permeability-surface area product PS, cervical carcinoma (mL/min/100 mL)") # Table 3 'DP-cervix cancer' PS = 8.13 +/- 3.96 mL/min/100 mL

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

    # Capillary transit time Tc = Vp/Fp (min), dimensionless permeability-to-flow ratio
    # a = PS/Fp, and interstitial exchange rate k2 = PS/Ve (1/min).
    tc <- vp / fp
    a_dp <- ps / fp
    k2_dp <- ps / ve

    # Exact Poisson-tail weights c_m(a) = 1 - exp(-a) * sum_{n=0}^m a^n / n! for the Erlang
    # expansion of the DP parenchymal kernel (Wang 2019 Eq. 2):
    # K(tau) = 1 - exp(-a) * [1 + integral_0^tau exp(-k2*u) * sqrt(a*k2/u) * I_1(2*sqrt(a*k2*u)) du]
    #        = exp(-k2*tau) * sum_{m=0}^inf c_m(a) * (k2*tau)^m / m!.
    # Truncating at m = 11 (12 stages) reproduces Eq. 2 to < 1e-13 for Wang 2019's a = 0.55-0.60
    # and < 1e-6 for a <= 2.
    pt0 <- exp(-a_dp)
    pt1 <- pt0 * a_dp / 1
    pt2 <- pt1 * a_dp / 2
    pt3 <- pt2 * a_dp / 3
    pt4 <- pt3 * a_dp / 4
    pt5 <- pt4 * a_dp / 5
    pt6 <- pt5 * a_dp / 6
    pt7 <- pt6 * a_dp / 7
    pt8 <- pt7 * a_dp / 8
    pt9 <- pt8 * a_dp / 9
    pt10 <- pt9 * a_dp / 10
    pt11 <- pt10 * a_dp / 11

    cw0 <- 1 - pt0
    cw1 <- cw0 - pt1
    cw2 <- cw1 - pt2
    cw3 <- cw2 - pt3
    cw4 <- cw3 - pt4
    cw5 <- cw4 - pt5
    cw6 <- cw5 - pt6
    cw7 <- cw6 - pt7
    cw8 <- cw7 - pt8
    cw9 <- cw8 - pt9
    cw10 <- cw9 - pt10
    cw11 <- cw10 - pt11

    # Vascular plug-flow transit phase: AIF * Fp * [u(t) - u(t - Tc)].
    d/dt(qcum_aif) <- fp * CP_GADOPENTETATE_MM
    qcum_aif(0) <- 0
    vp_tiss <- qcum_aif - delay(qcum_aif, tc)

    # Transposed 12-stage Erlang cascade: dp_ees1(t) is the undelayed convolution of
    # Fp * K(tau) with AIF(t); delay(dp_ees1, Tc) applies the exact capillary transit shift.
    d/dt(dp_ees12) <- cw11 * fp * CP_GADOPENTETATE_MM - k2_dp * dp_ees12
    d/dt(dp_ees11) <- cw10 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees12 - k2_dp * dp_ees11
    d/dt(dp_ees10) <- cw9 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees11 - k2_dp * dp_ees10
    d/dt(dp_ees9) <- cw8 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees10 - k2_dp * dp_ees9
    d/dt(dp_ees8) <- cw7 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees9 - k2_dp * dp_ees8
    d/dt(dp_ees7) <- cw6 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees8 - k2_dp * dp_ees7
    d/dt(dp_ees6) <- cw5 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees7 - k2_dp * dp_ees6
    d/dt(dp_ees5) <- cw4 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees6 - k2_dp * dp_ees5
    d/dt(dp_ees4) <- cw3 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees5 - k2_dp * dp_ees4
    d/dt(dp_ees3) <- cw2 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees4 - k2_dp * dp_ees3
    d/dt(dp_ees2) <- cw1 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees3 - k2_dp * dp_ees2
    d/dt(dp_ees1) <- cw0 * fp * CP_GADOPENTETATE_MM + k2_dp * dp_ees2 - k2_dp * dp_ees1

    dp_ees1(0) <- 0
    dp_ees2(0) <- 0
    dp_ees3(0) <- 0
    dp_ees4(0) <- 0
    dp_ees5(0) <- 0
    dp_ees6(0) <- 0
    dp_ees7(0) <- 0
    dp_ees8(0) <- 0
    dp_ees9(0) <- 0
    dp_ees10(0) <- 0
    dp_ees11(0) <- 0
    dp_ees12(0) <- 0

    ve_tiss <- delay(dp_ees1, tc)

    # Total tissue tracer concentration Ctiss(t) (Eq. 2).
    Cc <- vp_tiss + ve_tiss
    Cc ~ add(addSd)
  })
}
