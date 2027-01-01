Dickinson_2021_pdx_tumor_growth_mouse <- function() {
  description <- paste(
    "Preclinical (mouse patient-derived xenografts, PDX). Untreated tumour",
    "growth model in which the spherical-equivalent tumour radius grows",
    "linearly in time (Mayneord linear growth law), R = a + b * t, with",
    "log-normal between-xenograft variability on the initial radius a and the",
    "radial growth rate b and a proportional residual error on the radius.",
    "Fitted in saemix to the untreated control arms of the Gao 2015 PDX",
    "encyclopedia truncated at day 14; these are the parameters Dickinson",
    "2021 used to simulate PDX control arms in their power analysis. Drug",
    "exposure is not an input.",
    sep = " "
  )
  reference <- paste(
    "Dickinson J, de Matas M, Dickinson PA, Mistry HB.",
    "Exploring a model-based analysis of patient derived xenograft studies in",
    "oncology drug development. PeerJ. 2021;9:e10681.",
    "doi:10.7717/peerj.10681. PMID: 33569251. PMCID: PMC7847196.",
    "Parameter values from Supplemental Information Table S1 (final control",
    "PDX model); model structure from Eq. 1 and the authors' saemix code",
    "(Supplemental Information, raw data and code).",
    "Xenograft data from Gao H et al. High-throughput screening using",
    "patient-derived tumor xenografts to predict clinical trial drug response.",
    "Nat Med. 2015;21(11):1318-1325. doi:10.1038/nm.3954.",
    sep = " "
  )
  vignette <- "Dickinson_2021_xenograft_tumor_growth"
  units <- list(
    time = "day",
    dosing = "n/a (no drug input; untreated control growth model)",
    concentration = "mm (the observable `tumor_size` is the spherical-equivalent tumour radius)"
  )

  covariateData <- list()

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumour radius (spherical equivalent of the measured tumour volume)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (patient-derived xenografts)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Untreated subcutaneous patient-derived tumour xenografts from the",
      "Novartis PDX encyclopedia (Gao 2015; about 1000 PDX models screened",
      "across 59 treatments and untreated controls)"
    ),
    dose_range = "Untreated controls (no drug)",
    regions = "Preclinical (public data set)",
    notes = paste(
      "Dickinson 2021 fitted the model to all untreated control xenografts of",
      "the Gao 2015 data set with measurements up to day 14 after",
      "randomisation (Supplemental Information, 'Analysis of PDX controls').",
      "The number of control xenografts in that fit is not reported.",
      "Gao 2015 uses one animal per PDX model per treatment, so each",
      "'subject' is one xenograft. Tumour volume was converted to radius with",
      "R = (3 V / (4 pi))^(1/3) before fitting (Methods, Eq. before Eq. 1).",
      "A proportional residual error fitted better than an additive one",
      "(-2LL 668 vs 750)."
    )
  )

  ini({
    # Supplemental Information Table S1 ('Parameter estimates of the final
    # control PDX model'). saemix with transform.par = c(1, 1), i.e. log-normal
    # a and b (paper Eq. 1: log(a_i) ~ N(mu1, s1^2), log(b_i) ~ N(mu2, s2^2)),
    # so the tabled 'Mean' is the typical value and 'Variance' the omega^2 on
    # the log scale.
    lrbase <- log(3.82); label("Typical initial tumour radius at randomisation a (mm)") # Table S1: a Mean 3.82 mm (RSE 0.51%)
    lkgrow <- log(0.08); label("Typical linear tumour-radius growth rate b (mm/day)") # Table S1: b Mean 0.08 mm/day (RSE 5.46%)

    etalrbase ~ 0.005 # Table S1: a Variance 0.005 (RSE 12%)
    etalkgrow ~ 0.5633 # Table S1: b Variance 0.5633 (RSE 11%)

    # Table S1 labels the residual 'E Variance 0.05'. The value is the saemix
    # proportional-error parameter, which is a standard deviation: refitting
    # the authors' saemix code to the on-disk CDX data reproduces the sibling
    # Table S2 value 0.13 as the SD (0.128), and the authors' simulation
    # scripts use sd_resid = 0.044 for these PDX controls. See vignette.
    propSd <- 0.05; label("Proportional residual error on tumour radius (fraction)") # Table S1: E 0.05 (RSE 2.90%), read as an SD
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    kgrow <- exp(lkgrow + etalkgrow)

    # Eq. 1: R_ij = (a_i + b_i * t_ij) * (1 + e_ij), written as the
    # equivalent linear ODE dR/dt = b with R(0) = a (Supplemental Information,
    # 'Derivation of linear growth law': dr/dt = a * d, a constant).
    tumor_size(0) <- rbase
    d/dt(tumor_size) <- kgrow

    # Spherical tumour volume (inverse of the Methods radius conversion)
    tumor_vol <- 4 / 3 * pi * tumor_size^3

    tumor_size ~ prop(propSd)
  })
}
