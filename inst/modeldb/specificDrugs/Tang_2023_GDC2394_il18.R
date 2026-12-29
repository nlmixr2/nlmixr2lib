Tang_2023_GDC2394_il18 <- function() {
  description <- paste(
    "Exploratory sigmoid Emax concentration-response model for ex vivo",
    "inhibition of IL-18 release by GDC-2394, an investigational oral",
    "small-molecule NLRP3 inflammasome inhibitor, in healthy adult",
    "volunteers of the first-in-human phase 1 study (single- and",
    "multiple-ascending dose stages; n = 36",
    "GDC-2394-treated participants). The endpoint is the percent",
    "inhibition of mature IL-18 released after ex vivo LPS/ATP",
    "stimulation of whole blood, relative to the participant's predose",
    "sample and adjusted for endogenous circulating IL-18 (unstimulated",
    "sample subtracted), fitted against the time-matched GDC-2394 plasma",
    "concentration as a naive-pooled direct-effect curve:",
    "il18_inhibition = emax * C^hill / (ec50^hill + C^hill).",
    "PD-only model: GDC-2394 plasma concentration is supplied as the",
    "time-varying covariate CP_GDC2394_NGML (ng/mL); the source reports",
    "the PK by noncompartmental analysis only, so no PK model is",
    "packaged. The paper prints no parameter values for the fit; emax,",
    "ec50 and hill were recovered by the maintainers by digitising the",
    "fitted curve of Figure 3b and refitting the sigmoid Emax form to",
    "it, and the recovered curve reproduces the paper's reported",
    "concentration for 90% inhibition (~1100 ng/mL). No inter-individual",
    "variability or residual error was reported. Companion file",
    "Tang_2023_GDC2394_il1b.R carries the IL-1beta curve of Figure 3a.",
    sep = " "
  )

  reference <- paste(
    "Tang F, Kunder R, Chu T, Hains A, Nguyen A, McBride JM, Zhong Y,",
    "Santagostino S, Wilson M, Trenchak A, Chen L, Ly J, Moein A,",
    "Lewin-Koh N, Raghavan V, Osaghae U, Wynne C, Owen R, Place D.",
    "First-in-human phase 1 trial evaluating safety,",
    "pharmacokinetics, and pharmacodynamics of NLRP3 inflammasome",
    "inhibitor, GDC-2394, in healthy volunteers.",
    "Clinical and Translational Science 2023;16(9):1653-1666.",
    "doi:10.1111/cts.13576.",
    sep = " "
  )

  vignette <- "Tang_2023_GDC2394"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external GDC-2394 plasma-concentration covariate)",
    concentration = "(observation il18_inhibition is percent inhibition of ex vivo stimulated IL-18 release relative to predose, %; driving covariate CP_GDC2394_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_GDC2394_NGML = list(
      description = "Instantaneous total GDC-2394 plasma concentration at the time of each ex vivo whole-blood stimulation sample, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the sigmoid Emax term emax * C^hill / (ec50^hill + C^hill).",
        "In Tang 2023 this was the GDC-2394 plasma concentration time-matched to each PD blood sample (Methods, Pharmacodynamic end points and assessments), measured by validated HPLC-MS/MS with a lower limit of quantification of 5 ng/mL.",
        "Observed range in the Figure 3b dataset: about 5 to 100,000 ng/mL; mean single-dose Cmax 8110 to 101,000 ng/mL over 150-1800 mg, mean steady-state Cmin 1820 and 9080 ng/mL at 300 and 900 mg b.i.d. (Tang 2023 Table 3).",
        "Molecular weight 431.51 g/mol (Tang 2023 Methods), so 1 umol/L = 431.5 ng/mL.",
        "Set to 0 for placebo or outside the drug-exposure window (the predicted inhibition is then exactly 0)."
      ),
      source_name = "GDC-2394 plasma concentration (Figure 3 x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36,
    n_studies = 1,
    age_range = "18-65 years (eligibility); stage means 31.1 (SAD) and 29.9 (MAD) years",
    weight_range = "stage means 75.9 (SAD) and 74.0 (MAD) kg",
    sex_female_pct = "75% (SAD), 56% (MAD) of all randomized participants",
    race_ethnicity = "Predominantly White (91% SAD, 81% MAD); not Hispanic or Latino",
    disease_state = "Healthy adult volunteers",
    dose_range = "GDC-2394 150-1800 mg single oral dose (SAD), 300 or 900 mg b.i.d. for 7 days (MAD); powder-in-capsule, fasted",
    regions = "New Zealand (single clinical research unit)",
    notes = paste(
      "First-in-human study ISRCTN15492429. The IL-18 curve pools all",
      "GDC-2394-treated participants of the SAD and MAD stages",
      "(n = 36; Figure 3 caption); the FE stage did not contribute",
      "IL-18 data. Demographics are from Tang 2023 Table 1 and include",
      "placebo recipients."
    )
  )

  # The observation is a paper-specific endpoint (one sighting); it is
  # declared here rather than minted as a register canonical.
  paper_specific_compartments <- c("il18_inhibition")

  ini({
    # ==================================================================
    # Naive-pooled sigmoid Emax fit of percent IL-18 inhibition
    # against time-matched GDC-2394 plasma concentration (Tang 2023
    # Methods, 'fitted to a sigmoid maximum effect (Emax) model using R
    # Statistical Software (version 4.0.1)'; Results, Figure 3b).
    #
    # The paper prints NO parameter values for this fit. The three
    # values below were digitised by the maintainers from the fitted
    # (blue) line of Figure 3b (the journal's 664 x 1128 px raster):
    # the line was traced column by column on the log10 concentration
    # axis (decade ticks 10^1-10^5) and the 0 / 90 / 100 % reference
    # lines, and the sigmoid Emax form with no baseline term was refit
    # to the 518 traced points above 5.6 ng/mL (RMS deviation 0.29
    # percentage points). The axis-edge strip below 5.6 ng/mL, i.e.
    # below the 5 ng/mL LLOQ, was excluded.
    # Check against a printed value: the curve reaches 90% inhibition
    # at 1128 ng/mL, against the paper's 'plasma GDC-2394 concentration
    # of ~1100 ng/mL (~2.5 uM)' (Results, Pharmacodynamic biomarkers;
    # Discussion 'IC90 value of ~1100 ng/mL').
    # ==================================================================

    lemax <- log(97.2)
    label("Log maximal percent inhibition of ex vivo IL-18 release (%)")
    # Figure 3b digitisation (no printed value): upper plateau 97.2%.
    # Below 100, consistent with the IL-18 fit having had post-dose
    # values above 100% removed (Methods).

    lec50 <- log(64.6)
    label("Log GDC-2394 plasma concentration giving half-maximal IL-18 inhibition (ng/mL)")
    # Figure 3b digitisation (no printed value): EC50 = 64.6 ng/mL.

    hill <- 0.883
    label("Hill coefficient of the IL-18 concentration-response curve (unitless)")
    # Figure 3b digitisation (no printed value): 0.883. Bare scale:
    # the source does not state the scale it was estimated on.

    # ==================================================================
    # No inter-individual variability and no residual error: the fit is
    # a single naive-pooled curve and the paper reports no variance
    # component. addSd is fixed at 0 so the model returns the
    # deterministic curve.
    # ==================================================================
    addSd <- fixed(0)
    label("Additive residual error on percent IL-18 inhibition; ZERO - not reported in source (%)")
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Percent inhibition of ex vivo stimulated IL-18 release relative
    # to predose, 100 * (1 - post/pre), with each stimulated value first
    # reduced by the matching unstimulated (endogenous) IL-18 level
    # (Tang 2023 Methods). Zero at zero
    # concentration by construction, so the sigmoid carries no baseline.
    il18_inhibition <- emax * CP_GDC2394_NGML^hill /
      (ec50^hill + CP_GDC2394_NGML^hill)

    il18_inhibition ~ add(addSd)
  })
}
