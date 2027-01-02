Sostelly_2019_bevacizumab_tgi <- function() {
  description <- paste(
    "Simplified Claret-type tumor-kinetics (TK) model of the sum of longest",
    "diameters of target lesions (SLD, mm) in platinum-resistant ovarian",
    "cancer treated with chemotherapy (paclitaxel, pegylated liposomal",
    "doxorubicin or topotecan) with or without bevacizumab in the phase III",
    "AURELIA trial (Sostelly 2019, n = 275). Closed-form SLD(t) = Y0 *",
    "exp(krg * t - ks / lambda * (1 - exp(-lambda * t))), t in days from",
    "treatment onset: exponential growth at rate krg, a shrinkage rate ks",
    "that decays with the resistance rate lambda. krg, ks and Y0 are shared;",
    "lambda is estimated for each of the six treatments (three chemotherapies,",
    "each with and without bevacizumab), selected by TRT_BEVACIZUMAB,",
    "TRT_PACLITAXEL, TRT_PLD and TRT_TOPOTECAN. Log-normal IIV on all four",
    "parameters (one shared eta on lambda), additive residual error. Also",
    "returns the individual TK metrics of the paper: rcfb8_sld (ETS8, the",
    "fractional change from baseline at week 8), rcfb_min_sld (MaxSh, the",
    "fractional change at the nadir) and ttg (time to regrowth, days), which",
    "drive modellib('Sostelly_2019_bevacizumab_os')."
  )
  reference <- paste(
    "Sostelly A, Mercier F.",
    "Tumor Size and Overall Survival in Patients With Platinum-Resistant",
    "Ovarian Cancer Treated With Chemotherapy and Bevacizumab.",
    "Clin Med Insights Oncol. 2019;13:1179554919852071.",
    "doi:10.1177/1179554919852071.",
    "Structural form from Equation (1); estimates from Appendix 1 Table A1.",
    sep = " "
  )
  vignette <- "Sostelly_2019_bevacizumab_tgi_os"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters through the TRT_* indicators)",
    concentration = "mm (tumor size, the sum of the longest diameters of target lesions)"
  )

  covariateData <- list(
    TRT_BEVACIZUMAB = list(
      description = "Randomized arm: 1 = bevacizumab plus chemotherapy (B + CT), 0 = chemotherapy alone (CT).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (chemotherapy alone)",
      notes = "Time-fixed per patient. With the chemotherapy indicator it selects one of the six treatment-specific resistance rates of Table A1. Bevacizumab 10 mg/kg every 2 weeks or 15 mg/kg every 3 weeks depending on the chemotherapy schedule.",
      source_name = "TRT (B + CT vs CT)"
    ),
    TRT_PACLITAXEL = list(
      description = "Investigator-selected chemotherapy is weekly paclitaxel (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PLD or topotecan)",
      notes = "Exactly one of TRT_PACLITAXEL, TRT_PLD and TRT_TOPOTECAN must be 1 for every patient: the three chemotherapy indicators are mutually exclusive and exhaustive, and the model has no reference chemotherapy. 115 of 361 randomized patients (32%) received paclitaxel.",
      source_name = "TRT (paclitaxel)"
    ),
    TRT_PLD = list(
      description = "Investigator-selected chemotherapy is pegylated liposomal doxorubicin (PLD) (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paclitaxel or topotecan)",
      notes = "Mutually exclusive with TRT_PACLITAXEL and TRT_TOPOTECAN; see TRT_PACLITAXEL. 126 of 361 randomized patients (35%) received PLD.",
      source_name = "TRT (PLD)"
    ),
    TRT_TOPOTECAN = list(
      description = "Investigator-selected chemotherapy is topotecan (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paclitaxel or PLD)",
      notes = "Mutually exclusive with TRT_PACLITAXEL and TRT_PLD; see TRT_PACLITAXEL. 120 of 361 randomized patients (33%) received topotecan.",
      source_name = "TRT (topotecan)"
    )
  )

  paper_specific_parameters <- c(
    "lres_paclitaxel_bev",
    "lres_pld_bev",
    "lres_topotecan_bev",
    "lres_paclitaxel",
    "lres_pld",
    "lres_topotecan"
  )

  population <- list(
    species = "human",
    n_subjects = 275L,
    n_studies = 1L,
    age_range = "median 61 years (range 25-84) in the CT arm and 62 years (range 25-80) in the B + CT arm (all 361 randomized patients, Table 1)",
    weight_range = "not reported",
    sex_female_pct = 100,
    disease_state = "Platinum-resistant epithelial ovarian, fallopian-tube or primary peritoneal cancer (AURELIA); origin ovary 86% (CT) and 93% (B + CT), serous histology 84% and 87%, ECOG 0 54% and 60% (Table 1).",
    dose_range = "Investigator's choice of chemotherapy: PLD (n = 126), weekly paclitaxel (n = 115) or topotecan (n = 120), with (n = 179) or without (n = 182) bevacizumab 10 mg/kg every 2 weeks or 15 mg/kg every 3 weeks.",
    regions = "Multinational (AURELIA, phase III, open label).",
    sampling_window = "Tumor assessment (RECIST 1.0) at baseline (up to 8 weeks before treatment) and every 8 to 9 weeks until progression; median 4 assessments per patient (maximum 16).",
    assay = "Sum of the longest diameters of target lesions per RECIST 1.0 (mm); 9.5% of values below the 5 mm limit of detection were set to 2.5 mm.",
    notes = "275 of 361 randomized patients (140 CT, 135 B + CT) had a pre-treatment and at least one on-treatment tumor assessment and were analysed. Pre-treatment SLD median 56.5 mm (range 10-370) in CT and 54 mm (range 10-314) in B + CT (Table 1). NONMEM 7.2, FOCE with interaction."
  )

  ini({
    # Sostelly 2019 Appendix 1 Table A1. Rates per day, t in days.
    lkgrow <- log(4.98e-4); label("Typical SLD growth rate krg (1/day)") # Table A1: SLD increase rate krg = 4.98 x 10^-4 /day (RSE 25%)
    lkkill <- log(6.98e-3); label("Typical SLD shrinkage rate ks at treatment onset (1/day)") # Table A1: SLD decrease rate ks = 6.98 x 10^-3 /day (RSE 18%)
    lrbase <- log(55.5); label("Typical baseline SLD Y0 at treatment onset (mm)") # Table A1: Baseline Y0 = 55.5 mm (RSE 5%)

    # Treatment-specific resistance rates lambda (Table A1 'Group' column).
    lres_paclitaxel_bev <- log(3.87e-2); label("Resistance rate lambda, paclitaxel + bevacizumab (1/day)") # Table A1: lambda Paclitaxel + B = 3.87 x 10^-2 /day (RSE 45%)
    lres_pld_bev <- log(7.25e-3); label("Resistance rate lambda, PLD + bevacizumab (1/day)") # Table A1: lambda PLD + B = 7.25 x 10^-3 /day (RSE 32%)
    lres_topotecan_bev <- log(3.28e-2); label("Resistance rate lambda, topotecan + bevacizumab (1/day)") # Table A1: lambda Topotecan + B = 3.28 x 10^-2 /day (RSE 38%)
    lres_paclitaxel <- log(7.99e-2); label("Resistance rate lambda, paclitaxel alone (1/day)") # Table A1: lambda Paclitaxel = 7.99 x 10^-2 /day (RSE 40%)
    lres_pld <- log(2.48e-2); label("Resistance rate lambda, PLD alone (1/day)") # Table A1: lambda PLD = 2.48 x 10^-2 /day (RSE 32%)
    lres_topotecan <- log(1.30e-1); label("Resistance rate lambda, topotecan alone (1/day)") # Table A1: lambda Topotecan = 1.30 x 10^-1 /day (RSE 59%)

    # IIV: exponential random effects (Equation 3). Table A1 gives '%IIV'
    # as a percent coefficient of variation; the variances are
    # omega^2 = log(1 + CV^2). One IIV is printed for lambda, shared by the
    # six treatment-specific typical values. No covariance is reported.
    etalkgrow ~ 1.0710 # Table A1: %IIV krg = 138.5% (RSE 10%), shrinkage 38.4%; log(1 + 1.385^2)
    etalkkill ~ 0.5497 # Table A1: %IIV ks = 85.6% (RSE 11%), shrinkage 41.8%; log(1 + 0.856^2)
    etalrbase ~ 0.5221 # Table A1: %IIV Y0 = 82.8% (RSE 4%), shrinkage 6.0%; log(1 + 0.828^2)
    etalres ~ 1.1750 # Table A1: %IIV lambda = 149.6% (RSE 13%), shrinkage 42.9%; log(1 + 1.496^2)

    addSd <- 8.41; label("Additive residual SD of SLD (mm)") # Table A1: Residual error = 8.41 mm (RSE 8%), shrinkage 26.3%
  })
  model({
    # Treatment-specific typical resistance rate: one of the three
    # chemotherapy indicators is 1, and TRT_BEVACIZUMAB picks the column.
    lres <- TRT_BEVACIZUMAB *
      (TRT_PACLITAXEL * lres_paclitaxel_bev + TRT_PLD * lres_pld_bev + TRT_TOPOTECAN * lres_topotecan_bev) +
      (1 - TRT_BEVACIZUMAB) *
        (TRT_PACLITAXEL * lres_paclitaxel + TRT_PLD * lres_pld + TRT_TOPOTECAN * lres_topotecan)

    # Individual parameters, Equation 3: P_i = P * exp(eta_i).
    kgrow <- exp(lkgrow + etalkgrow)
    kkill <- exp(lkkill + etalkkill)
    rbase <- exp(lrbase + etalrbase)
    res <- exp(lres + etalres)

    # Equation 1, t in days from treatment onset.
    tumor_size <- rbase * exp(kgrow * t - kkill / res * (1 - exp(-res * t)))

    # TK metrics (Methods, 'Following previous works'). ETS8: fractional
    # change from baseline of the predicted SLD at week 8 (day 56); Table 2
    # and Table 3 report it in percent, 100 * rcfb8_sld.
    rcfb8_sld <- exp(kgrow * 56 - kkill / res * (1 - exp(-res * 56))) - 1
    # TTG: time of the predicted nadir, where dSLD/dt = 0, i.e.
    # krg = ks * exp(-lambda * t). When ks <= krg the tumor grows from t = 0
    # and the nadir is at t = 0.
    ttg_eq <- (log(kkill) - log(kgrow)) / res
    ttg <- ifelse(ttg_eq > 0, ttg_eq, 0)
    # MaxSh: fractional change from baseline at the predicted nadir.
    rcfb_min_sld <- exp(kgrow * ttg - kkill / res * (1 - exp(-res * ttg))) - 1

    tumor_size ~ add(addSd)
  })
}
