Machacek_2024_huntington_nfl <- function() {
  description <- paste(
    "Semi-mechanistic disease-progression model linking whole-brain volume",
    "and neurofilament light chain (NfL) concentration in cerebrospinal",
    "fluid (CSF) in aging healthy adults and in premanifest and manifest",
    "Huntington's disease (HD), fit jointly by non-linear mixed effects",
    "(Monolix SAEM) to the HD-CSF study (Machacek 2024). Whole-brain volume",
    "is an empirical quadratic in age, VBrain = k0 + k1*age - k2*age^2;",
    "the neurodegeneration rate is its negative derivative, -dVBrain/dt =",
    "-k1 + 2*k2*age. NfL released from the lost brain tissue enters the CSF",
    "and is cleared by bulk CSF flow, so under a quasi-steady state the CSF",
    "NfL concentration is cNfLBrain * (-dVBrain/dt) / CLNfL. The quadratic",
    "coefficient k2 is estimated separately for healthy controls and HD",
    "subjects, and in HD it scales with the HTT CAG repeat length as",
    "(CAG/42.5)^2.74. CLNfL equals the median net CSF flow measured by MRI",
    "in each group (303, 136 and 108 uL/min for healthy, premanifest and",
    "manifest HD; fixed). Model time is age in years. No drug input."
  )
  reference <- paste(
    "Machacek M, Garcia Montoya E, McColgan P, Sanwald-Ducray P, Mazer NA.",
    "NfL concentration in CSF is a quantitative marker of the rate of",
    "neurodegeneration in aging and Huntington's disease: a semi-mechanistic",
    "model-based analysis. Front Neurosci. 2024;18:1420198.",
    "doi:10.3389/fnins.2024.1420198"
  )
  vignette <- "Machacek_2024_huntington_nfl"
  units <- list(
    time = "year (subject age)",
    dosing = "n/a (disease-progression model with no drug input)",
    concentration = "pg/mL (NfL in CSF, output nfl_csf); mL (whole-brain volume, output brain_vol)"
  )

  # Two novel observation states with no canonical compartment name yet;
  # a second model of either quantity is the trigger to register it.
  paper_specific_compartments <- c("brain_vol", "nfl_csf")
  paper_specific_parameters <- c("lcnfl_brain", "lcoef_quadratic_brain_vol_hv", "lcoef_quadratic_brain_vol_patient")

  covariateData <- list(
    DIS_HUNTINGTON_PREMANIFEST = list(
      description = "Premanifest Huntington's disease indicator: 1 = expanded HTT CAG repeat without a motor diagnosis, 0 = otherwise. Mutually exclusive with DIS_HUNTINGTON_MANIFEST; both 0 = healthy control.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 with DIS_HUNTINGTON_MANIFEST = 0 (healthy control)",
      notes = "Enters exp(cov_huntington_premanifest_cl * DIS_HUNTINGTON_PREMANIFEST) on CLNfL, and (summed with DIS_HUNTINGTON_MANIFEST) selects the HD value of the brain-volume quadratic coefficient k2.",
      source_name = "group (premanifest); GROUP_premanifest"
    ),
    DIS_HUNTINGTON_MANIFEST = list(
      description = "Manifest Huntington's disease indicator: 1 = clinically manifest HD, 0 = otherwise. Mutually exclusive with DIS_HUNTINGTON_PREMANIFEST; both 0 = healthy control.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 with DIS_HUNTINGTON_PREMANIFEST = 0 (healthy control)",
      notes = "Enters exp(cov_huntington_manifest_cl * DIS_HUNTINGTON_MANIFEST) on CLNfL, and (summed with DIS_HUNTINGTON_PREMANIFEST) selects the HD value of k2.",
      source_name = "group (manifest); GROUP_manifest"
    ),
    HTT_CAG_REPEATS = list(
      description = "HTT gene CAG trinucleotide repeat length (longer allele).",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Power effect (HTT_CAG_REPEATS / 42.5)^cov_htt_cag_repeats_k2 on k2 in HD subjects only (Eq. 6). Not used for healthy controls, but must be a finite positive number for them (42.5 is a neutral placeholder); an NA propagates through the gated sum.",
        "Reference as the source reports it: 42.5 (mean of the HD subjects in HD-CSF)."
      ),
      source_name = "CAG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "approximately 26-77 years (HD-CSF study; model valid over this range)",
    age_median = "means: healthy controls 50.7, premanifest HD 42.4, manifest HD 56.0 years",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "20 healthy controls, 20 premanifest HD (mean CAG 42.0) and 40 manifest HD (mean CAG 42.75) subjects; HD-CSF 24-month prospective study (Rodrigues 2020).",
    dose_range = "Not applicable (no drug).",
    regions = "United Kingdom (HD-CSF study, University College London).",
    notes = "Individual data downloaded from the UCL HD-CSF repository: adjusted whole-brain volume (MRI, MIDAS segmentation, volume/TIV times mean TIV) and CSF NfL (assay 2, Quanterix 4-Plex B, pg/mL) at baseline and 24 months. CSF flow rates (CLNfL) were not measured in HD-CSF; they are the median MRI net aqueductal CSF flows of a separate cohort (Hett 2023: 51 controls, 17 premanifest, 12 manifest HD) fixed in the model."
  )

  ini({
    # Machacek 2024 Supplementary Table S1 (final estimates, Monolix 2023R1 SAEM).
    # Individual parameters are log-normal, phi_i = phi_pop * exp(eta_i) (Eq. S1).
    lrbase_brain_vol <- log(1190); label("Intercept of the whole-brain-volume polynomial, k0 (mL)") # Table S1 k0 = 1190 mL (RSE 1.3%)
    lslope_brain_vol <- log(4.84); label("Linear coefficient of the brain-volume polynomial, k1 (mL/year)") # Table S1 k1 = 4.84 mL/yr (RSE 6%); Section 3.2
    lcoef_quadratic_brain_vol_hv <- log(0.0902); label("Quadratic coefficient of the brain-volume polynomial in healthy controls, k2_HC (mL/year^2)") # Table S1 k2_HC = 0.0902 mL/yr/yr (RSE 6.8%); Section 3.2
    lcoef_quadratic_brain_vol_patient <- log(0.125); label("Quadratic coefficient of the brain-volume polynomial in HD at CAG 42.5, k2_HD,Pop (mL/year^2)") # Table S1 k2_HD = 0.125 mL/yr/yr (RSE 2%); Eq. 6
    cov_htt_cag_repeats_k2 <- 2.74; label("Power exponent of CAG repeat length on k2 in HD, betaCAG (unitless)") # Table S1 coeffCAG = 2.74 (RSE 23%); Eq. 6
    lcnfl_brain <- log(15.5); label("NfL concentration in brain tissue, cNfLBrain (ug/g)") # Table S1 cNfL_Brain = 15.5 ug/g (RSE 8.1%); Section 3.5
    lcl <- fixed(log(303)); label("NfL clearance from CSF (net CSF flow) in healthy controls, CLNfL (uL/min)") # Table S1 Cl_NfL = 303 uL/min fixed; Section 3.3 (Hett 2023 median)
    cov_huntington_premanifest_cl <- fixed(-0.801); label("Log-scale effect of premanifest HD on CLNfL (unitless)") # Table S1 beta_Cl_NfL_GROUP_premanifest = -0.801 fixed (303*exp(-0.801) = 136 uL/min)
    cov_huntington_manifest_cl <- fixed(-1.03); label("Log-scale effect of manifest HD on CLNfL (unitless)") # Table S1 beta_Cl_NfL_GROUP_manifest = -1.03 fixed (303*exp(-1.03) = 108 uL/min)

    # Table S1 reports omega as standard deviations; variances = omega^2.
    etalrbase_brain_vol ~ 0.00163216 # Table S1 omega_k0 = 0.0404 (SD); 0.0404^2
    etalslope_brain_vol ~ 0.00804609 # Table S1 omega_k1 = 0.0897 (SD); 0.0897^2
    etalcoef_quadratic_brain_vol_hv ~ 0.00625681 # Table S1 omega_k2_HC = 0.0791 (SD); 0.0791^2
    etalcoef_quadratic_brain_vol_patient ~ 0.00373321 # Table S1 omega_k2_HD = 0.0611 (SD); 0.0611^2
    etalcl ~ 0.088209 # Table S1 omega_Cl_NfL = 0.297 (SD); 0.297^2

    # Residual error (Eq. S2): additive for brain volume, proportional for CSF NfL.
    addSd_brain_vol <- 11; label("Additive residual SD of whole-brain volume (mL)") # Table S1 a_V_Brain = 11 mL (RSE 11%)
    propSd_nfl_csf <- 0.216; label("Proportional residual SD of CSF NfL (fraction)") # Table S1 b_cNfL_CSF = 0.216 (RSE 8.2%)
  })
  model({
    # Pooled HD indicator: k2_HD applies to premanifest and manifest HD alike.
    hd <- DIS_HUNTINGTON_PREMANIFEST + DIS_HUNTINGTON_MANIFEST

    rbase_brain_vol <- exp(lrbase_brain_vol + etalrbase_brain_vol)
    slope_brain_vol <- exp(lslope_brain_vol + etalslope_brain_vol)
    coef_quadratic_brain_vol_hv <- exp(lcoef_quadratic_brain_vol_hv + etalcoef_quadratic_brain_vol_hv)
    # Eq. 6: k2_HD,i = k2_HD,Pop * (CAG_i / 42.5)^betaCAG
    coef_quadratic_brain_vol_patient <- exp(lcoef_quadratic_brain_vol_patient + etalcoef_quadratic_brain_vol_patient) *
      (HTT_CAG_REPEATS / 42.5)^cov_htt_cag_repeats_k2
    k2 <- (1 - hd) * coef_quadratic_brain_vol_hv + hd * coef_quadratic_brain_vol_patient

    cnfl_brain <- exp(lcnfl_brain)
    # CLNfL in uL/min; categorical group effects per Eq. S4.
    cl <- exp(
      lcl +
        cov_huntington_premanifest_cl * DIS_HUNTINGTON_PREMANIFEST +
        cov_huntington_manifest_cl * DIS_HUNTINGTON_MANIFEST +
        etalcl
    )

    # Model time is age (years). Eq. 4 and Eq. 5.
    brain_vol <- rbase_brain_vol + slope_brain_vol * t - k2 * t^2
    ndr <- -slope_brain_vol + 2 * k2 * t # neurodegeneration rate -dVBrain/dt (mL/yr)

    # Eq. 3, quasi-steady-state CSF NfL. cNfLBrain is reported in ug/g at a
    # brain tissue density of 1.03 g/mL (Section 3.5; Berger 2017), so the
    # concentration per mL of tissue is cnfl_brain * 1.03 ug/mL. CLNfL is
    # converted from uL/min to mL/yr (1e-3 mL/uL * 525960 min/yr, 365.25-day
    # year) and ug/mL to pg/mL (1e6), giving pg/mL overall.
    rho_brain <- 1.03
    cl_mlyr <- cl * 1e-3 * 525960
    nfl_csf <- cnfl_brain * rho_brain * ndr / cl_mlyr * 1e6

    brain_vol ~ add(addSd_brain_vol)
    nfl_csf ~ prop(propSd_nfl_csf)
  })
}
