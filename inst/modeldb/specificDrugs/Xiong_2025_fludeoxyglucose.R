Xiong_2025_fludeoxyglucose <- function() {
  description <- paste(
    "Hepatic dynamic PET/CT tracer-kinetic model of [18F]fluorodeoxyglucose",
    "(fludeoxyglucose F 18, 18F-FDG) in patients with hepatocellular carcinoma (HCC)",
    "and paired background normal liver tissue. Reversible double-input",
    "three-compartment model (r-DI-3CM) driven by two measured time-varying blood",
    "forcing functions: the hepatic artery (aorta ROI) and portal vein blood tracer",
    "concentrations weighted by the hepatic arterial blood-flow fraction fa.",
    "Two tissue states track free intracellular 18F-FDG (liver) and phosphorylated",
    "18F-FDG-6-phosphate (liver_fdg6p) with blood-to-tissue transport K1,",
    "tissue-to-blood efflux k2, hexokinase phosphorylation k3, and",
    "glucose-6-phosphatase dephosphorylation k4. Observed tissue ROI concentration",
    "Cc combines extravascular tissue activity weighted by (1 - vb) with the",
    "intravascular blood fraction vb. Deterministic mean-parameter model: parameters",
    "are the arithmetic means of per-ROI dual-phase multiobjective Bayesian",
    "optimization (DPMO-BO) fits for HCC lesions (TUMTP_HCC = 1) and background",
    "normal liver tissues (TUMTP_HCC = 0); no between-lesion random effects or",
    "statistical residual-error model were reported.",
    sep = " "
  )
  reference <- paste(
    "Xiong X, Huang J, Li S, He J, Wang S. Dual-phase multiobjective Bayesian",
    "optimization method for estimating hepatocellular carcinoma dynamics parameters",
    "from PET/CT scans. Quant Imaging Med Surg. 2025;15(8):6654-6666.",
    "doi:10.21037/qims-2024-2767.",
    sep = " "
  )
  vignette <- "Xiong_2025_fludeoxyglucose"

  # `liver` holds free intracellular 18F-FDG (Cf); `liver_fdg6p` is the
  # paper-mechanistic phosphorylated 18F-FDG-6-phosphate compartment (Cp) in liver
  # or HCC tissue.
  paper_specific_compartments <- c("liver_fdg6p")
  paper_specific_parameters <- c("kdephos_liver_hcc", "kdephos_liver_norm", "kphos_liver_hcc", "kphos_liver_norm")

  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no dosing event; hepatic tissue uptake is driven by the measured",
      "arterial CP_FLUDEOXYGLUCOSE_KBQML and portal-vein CPORTAL_FLUDEOXYGLUCOSE_KBQML",
      "forcing functions)",
      sep = " "
    ),
    concentration = "kBq/mL"
  )

  compartmentData <- list(
    liver = list(
      analyte = "fludeoxyglucose",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_fdg6p = list(
      analyte = "fludeoxyglucose-6-phosphate",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_FLUDEOXYGLUCOSE_KBQML = list(
      description = paste(
        "Hepatic-artery (abdominal-aorta ROI) whole-blood [18F]fluorodeoxyglucose",
        "radioactivity concentration (arterial input forcing function)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between PET frames. Xiong 2025 Methods: Ca(t) was extracted from an",
        "aorta ROI on 17 PET/CT frames (12 x 5 s, 4 x 60 s, plus a 1-min static frame",
        "at 60 min). Per-patient arterial curves are not tabulated; supply an observed",
        "or assumed curve starting at 0 at tracer injection. Because Eqs. 1-4 are",
        "linear and homogeneous in concentration, any self-consistent unit (e.g.",
        "kBq/mL per Fig 5 or SUV per Methods text) yields identical rate constants.",
        sep = " "
      ),
      source_name = "Ca(t)"
    ),
    CPORTAL_FLUDEOXYGLUCOSE_KBQML = list(
      description = paste(
        "Portal-vein whole-blood [18F]fluorodeoxyglucose radioactivity concentration",
        "(portal input forcing function)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between PET frames. Xiong 2025 Methods: Cv(t) was extracted from a",
        "portal-vein ROI on the same 17 PET/CT frames as Ca(t). Per-patient portal",
        "curves are not tabulated; supply an observed or assumed curve starting at 0",
        "at tracer injection in the same concentration unit as CP_FLUDEOXYGLUCOSE_KBQML.",
        sep = " "
      ),
      source_name = "Cv(t)"
    ),
    TUMTP_HCC = list(
      description = paste(
        "Hepatocellular carcinoma (HCC) tissue ROI indicator: 1 = HCC lesion,",
        "0 = paired background normal liver tissue",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "ROI-level tissue selector in Xiong 2025 Table 1 (DPMO-BO rows): 0 selects",
        "the background normal liver tissue mean parameter set, 1 selects the HCC",
        "lesion mean parameter set.",
        sep = " "
      ),
      source_name = "HCC vs Liver tissues"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    n_lesions = 27L,
    tumor_size_range = "1.6-17.0 cm (mean 6.75 cm)",
    disease_state = paste(
      "Pathologically diagnosed hepatocellular carcinoma (HCC); 27 HCC lesions and",
      "paired background normal liver tissue ROIs across 23 patients",
      sep = " "
    ),
    dose_range = paste(
      "Single intravenous administration of [18F]FDG (radiochemical purity > 95%)",
      "with 5-min dynamic PET/CT (12 x 5 s + 4 x 60 s frames) plus a 1-min static",
      "PET/CT frame at 60 min post-injection (17 frames total); injected activity",
      "not reported",
      sep = " "
    ),
    regions = "China (PET/CT Center, First People's Hospital of Yunnan Province, Kunming)",
    notes = paste(
      "Twenty-three HCC patients with 27 pathologically confirmed HCC lesions",
      "(21 patients with 1 lesion including 1 follow-up patient, 1 patient with",
      "2 lesions, 1 patient with 3 lesions; Xiong 2025 Methods, Patient",
      "characteristics). Patient age, body weight, sex, and administered 18F-FDG",
      "activity were not reported. Each HCC lesion and paired normal liver ROI was",
      "fitted individually by dual-phase multiobjective Bayesian optimization",
      "(DPMO-BO); packaged values are the Table 1 DPMO-BO group means.",
      sep = " "
    )
  )

  ini({
    # Xiong 2025 Table 1, 'DPMO-BO' section (the authors' proposed final estimation
    # method). Each HCC lesion and paired background liver ROI (n = 27) was fitted
    # individually; Table 1 reports the group summary across ROIs (labelled 'mean +/-
    # variance' in the footnote). Group means are held constant here with no random
    # effects; the printed spread is quoted in each comment.

    # Background normal liver tissue (TUMTP_HCC = 0)
    kup_liver_norm <- fixed(1.062)
    label("Blood-to-liver-tissue transport rate constant K1, normal liver tissue (mL/min/mL)") # Table 1 DPMO-BO 'Liver tissues' K1 = 1.062 +/- 0.418 mL/min/mL
    keff_liver_norm <- fixed(1.103)
    label("Liver-tissue-to-blood efflux rate constant k2, normal liver tissue (1/min)") # Table 1 DPMO-BO 'Liver tissues' k2 = 1.103 +/- 0.447 1/min
    kphos_liver_norm <- fixed(0.005)
    label("Hexokinase phosphorylation rate constant k3, normal liver tissue (1/min)") # Table 1 DPMO-BO 'Liver tissues' k3 = 0.005 +/- 0.016 1/min
    kdephos_liver_norm <- fixed(0.168)
    label("Glucose-6-phosphatase dephosphorylation rate constant k4, normal liver tissue (1/min)") # Table 1 DPMO-BO 'Liver tissues' k4 = 0.168 +/- 0.065 1/min
    f_hepatic_artery_norm <- fixed(0.293)
    label("Hepatic arterial blood-flow fraction fa, normal liver tissue (fraction)") # Table 1 DPMO-BO 'Liver tissues' fa = 29.3 +/- 18.1 % (0.293)
    fvasc_liver_norm <- fixed(0.024)
    label("Fractional blood volume vb, normal liver tissue (fraction)") # Table 1 DPMO-BO 'Liver tissues' vb = 0.024 +/- 0.012

    # Hepatocellular carcinoma lesion (TUMTP_HCC = 1)
    kup_liver_hcc <- fixed(1.307)
    label("Blood-to-liver-tissue transport rate constant K1, HCC lesion (mL/min/mL)") # Table 1 DPMO-BO 'HCC' K1 = 1.307 +/- 0.293 mL/min/mL
    keff_liver_hcc <- fixed(1.535)
    label("Liver-tissue-to-blood efflux rate constant k2, HCC lesion (1/min)") # Table 1 DPMO-BO 'HCC' k2 = 1.535 +/- 0.232 1/min
    kphos_liver_hcc <- fixed(0.04)
    label("Hexokinase phosphorylation rate constant k3, HCC lesion (1/min)") # Table 1 DPMO-BO 'HCC' k3 = 0.04 +/- 0.069 1/min
    kdephos_liver_hcc <- fixed(0.11)
    label("Glucose-6-phosphatase dephosphorylation rate constant k4, HCC lesion (1/min)") # Table 1 DPMO-BO 'HCC' k4 = 0.11 +/- 0.088 1/min
    f_hepatic_artery_hcc <- fixed(0.824)
    label("Hepatic arterial blood-flow fraction fa, HCC lesion (fraction)") # Table 1 DPMO-BO 'HCC' fa = 82.4 +/- 20.6 % (0.824)
    fvasc_liver_hcc <- fixed(0.062)
    label("Fractional blood volume vb, HCC lesion (fraction)") # Table 1 DPMO-BO 'HCC' vb = 0.062 +/- 0.059

    # No statistical residual-error model was estimated (unweighted RMSE objective,
    # Eq. 7; Table 2 reports fit RMSE 1.226 +/- 0.581 for HCC and 1.051 +/- 1.026
    # for liver tissues). Zero additive SD keeps the model a typical-value predictor.
    addSd <- fixed(0)
    label("Additive residual SD of liver ROI concentration; not reported (kBq/mL)") # not reported (Eq. 7 RMSE fit)
  })

  model({
    # Measured hepatic-artery (aorta ROI) and portal-vein blood 18F-FDG curves,
    # linearly interpolated between PET image frames.
    linear(CP_FLUDEOXYGLUCOSE_KBQML)
    linear(CPORTAL_FLUDEOXYGLUCOSE_KBQML)

    # Tissue-type selection: TUMTP_HCC = 0 (normal background liver), 1 (HCC lesion).
    sel_norm <- 1 - TUMTP_HCC
    kup_liver <- sel_norm * kup_liver_norm + TUMTP_HCC * kup_liver_hcc
    keff_liver <- sel_norm * keff_liver_norm + TUMTP_HCC * keff_liver_hcc
    kphos_liver <- sel_norm * kphos_liver_norm + TUMTP_HCC * kphos_liver_hcc
    kdephos_liver <- sel_norm * kdephos_liver_norm + TUMTP_HCC * kdephos_liver_hcc
    fha <- sel_norm * f_hepatic_artery_norm + TUMTP_HCC * f_hepatic_artery_hcc
    fvasc_liver <- sel_norm * fvasc_liver_norm + TUMTP_HCC * fvasc_liver_hcc

    # Eq. 1: dual-input total blood 18F-FDG concentration Ci(t).
    c_blood_in <- fha * CP_FLUDEOXYGLUCOSE_KBQML +
      (1 - fha) * CPORTAL_FLUDEOXYGLUCOSE_KBQML

    # Eqs. 2-3: reversible two-tissue compartment ODEs for free 18F-FDG (liver, Cf)
    # and phosphorylated 18F-FDG-6-phosphate (liver_fdg6p, Cp).
    d/dt(liver) <- kup_liver * c_blood_in - (keff_liver + kphos_liver) * liver +
      kdephos_liver * liver_fdg6p
    d/dt(liver_fdg6p) <- kphos_liver * liver - kdephos_liver * liver_fdg6p
    liver(0) <- 0
    liver_fdg6p(0) <- 0

    # Net influx rate constant Ki (Eq. 12): Ki = K1 * k3 / (k2 + k3).
    ki_fdg <- kup_liver * kphos_liver / (keff_liver + kphos_liver)

    # Eq. 4: observed tissue ROI concentration CT(t) = (1 - vb) * (Cf + Cp) + vb * Ci(t).
    Cc <- (1 - fvasc_liver) * (liver + liver_fdg6p) + fvasc_liver * c_blood_in
    Cc ~ add(addSd)
  })
}
