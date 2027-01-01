Dickinson_2021_bxpc3_tumor_growth_mouse <- function() {
  description <- paste(
    "Preclinical (mouse BxPC-3 pancreatic cancer cell-line xenograft, CDX).",
    "Untreated tumour growth model in which the spherical-equivalent tumour",
    "radius grows linearly in time (Mayneord linear growth law),",
    "R = a + b * t, with log-normal between-animal variability on the",
    "initial radius a and the radial growth rate b and a proportional",
    "residual error on the radius. Fitted in saemix to the control arm of the",
    "Knutson 2016 BxPC-3 study (days 0-45); these are the parameters",
    "Dickinson 2021 used to simulate CDX control arms in their power",
    "analysis. Drug exposure is not an input.",
    sep = " "
  )
  reference <- paste(
    "Dickinson J, de Matas M, Dickinson PA, Mistry HB.",
    "Exploring a model-based analysis of patient derived xenograft studies in",
    "oncology drug development. PeerJ. 2021;9:e10681.",
    "doi:10.7717/peerj.10681. PMID: 33569251. PMCID: PMC7847196.",
    "Parameter values from Supplemental Information Table S2 (final control",
    "CDX model); model structure from Eq. 1 and the authors' saemix code",
    "(Supplemental Information, raw data and code).",
    "Xenograft data from Knutson S, Raja E, Bomgarden R, et al. Development",
    "and evaluation of a fluorescent antibody-drug conjugate for molecular",
    "imaging and targeted therapy of pancreatic cancer. PLOS ONE.",
    "2016;11(6):e0157762. doi:10.1371/journal.pone.0157762; data deposited",
    "at Dryad, doi:10.5061/dryad.6j018.",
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
    species = "mouse (BxPC-3 cell-line xenograft)",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = paste(
      "Untreated subcutaneous BxPC-3 human pancreatic adenocarcinoma",
      "cell-line xenografts (control arm of Knutson 2016)"
    ),
    dose_range = "Untreated controls (no drug)",
    regions = "Preclinical (public data set)",
    notes = paste(
      "Six animals measured every 3 days from day 0 to day 45 (16",
      "measurements each; file knutson_et_al_2016.csv in the Dickinson 2021",
      "supplementary code archive). One animal has a recorded volume of 0 at",
      "day 0. Tumour volume was converted to radius with",
      "R = (3 V / (4 pi))^(1/3) before fitting. Knutson 2016 studied",
      "paclitaxel and an anti-CEA-680-paclitaxel antibody-drug conjugate;",
      "only the control growth is modelled here."
    )
  )

  ini({
    # Supplemental Information Table S2 ('Parameter estimates of the final
    # control CDX model'). Log-normal a and b (paper Eq. 1), so 'Mean' is the
    # typical value and 'Variance' the omega^2 on the log scale. A saemix
    # refit with log-normal parameters to the on-disk Knutson data gives
    # a = 4.15, omega^2 = 0.0175, b = 0.106, omega^2 = 0.148 and residual
    # 0.128, matching this table (see vignette).
    lrbase <- log(4.15); label("Typical initial tumour radius at randomisation a (mm)") # Table S2: a Mean 4.15 mm (RSE 6.20%)
    lkgrow <- log(0.11); label("Typical linear tumour-radius growth rate b (mm/day)") # Table S2: b Mean 0.11 mm/day (RSE 16.70%)

    etalrbase ~ 0.017 # Table S2: a Variance 0.017 (RSE 74%)
    etalkgrow ~ 0.148 # Table S2: b Variance 0.148 (RSE 65%)

    # Table S2 labels the residual 'E Variance 0.13'; the value is the saemix
    # proportional-error standard deviation (refit gives 0.128). See vignette.
    propSd <- 0.13; label("Proportional residual error on tumour radius (fraction)") # Table S2: E 0.13 (RSE 7.70%), read as an SD
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    kgrow <- exp(lkgrow + etalkgrow)

    # Eq. 1: R_ij = (a_i + b_i * t_ij) * (1 + e_ij), written as the
    # equivalent linear ODE dR/dt = b with R(0) = a.
    tumor_size(0) <- rbase
    d/dt(tumor_size) <- kgrow

    # Spherical tumour volume (inverse of the Methods radius conversion)
    tumor_vol <- 4 / 3 * pi * tumor_size^3

    tumor_size ~ prop(propSd)
  })
}
