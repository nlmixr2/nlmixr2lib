Yu_2026_eplontersen_ddQTcF <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "GalNAc3-conjugated antisense oligonucleotide eplontersen in 47 healthy",
    "adults from the first-in-human phase 1 study (45, 60 or 90 mg SC Q4W or",
    "120 mg single dose, or placebo). The endpoint is the placebo-adjusted",
    "change from baseline in the Fridericia-corrected QT interval",
    "(DeltaDeltaQTcF, ms): DeltaDeltaQTcF = 0.66 ms + 0.0019 ms per ng/mL",
    "times the eplontersen plasma concentration. Neither the intercept nor the",
    "slope is statistically significant at the 10% level. Random effects and",
    "residual error are not reported, so the model is typical-value only.",
    "PD-only model: the plasma concentration is supplied as a time-varying",
    "covariate. Companion file Yu_2026_eplontersen.R (population PK/PD).",
    sep = " "
  )
  reference <- "Yu RZ, Diep JK, Gao X, Arfvidsson C, Quartino A. Clinical Pharmacology of Eplontersen, the First Approved GalNAc-Conjugated Antisense Oligonucleotide. J Clin Pharmacol. 2026. doi:10.1002/jcph.70276"
  vignette <- "Yu_2026_eplontersen"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external eplontersen plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-adjusted change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_EPLONTERSEN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_EPLONTERSEN_NGML = list(
      description = "Instantaneous eplontersen-equivalent plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_EPLONTERSEN_NGML. Yu 2026",
        "regressed on the observed plasma concentration time-matched to the",
        "triplicate ECGs (set to 0 for placebo). Eplontersen-equivalent",
        "concentration = total full-length antisense oligonucleotide",
        "(hybridization ECL assay, LLOQ 0.129 ng/mL; Supplemental Methods).",
        "Supratherapeutic 120 mg geometric-mean Cmax 0.503 ug/mL = 503 ng/mL",
        "(Results, 'QT/QTc Prolongation Potential')."
      ),
      source_name = "ION-682884 plasma concentration (ng/mL)"
    )
  )

  covariatesDataExcluded <- list(
    QTCF_BL_CENTERED = list(
      description = "Individual baseline QTcF minus the population mean baseline QTcF",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = "Included in the fitted linear mixed-effects model on DeltaQTcF (Methods, 'Concentration-QT Analysis'); its coefficient is not printed. It cancels from the placebo-adjusted contrast reported as the model equation, so it is not needed for DeltaDeltaQTcF.",
      source_name = "centered baseline QTcF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    disease_state = "Healthy adults.",
    dose_range = "Subcutaneous eplontersen 45, 60 or 90 mg Q4W (4 doses, 10 active per cohort) or 120 mg single dose (9 active); 8 placebo.",
    regions = "Canada",
    studies = "Study 1, NCT03728634 (randomized, double-blind, placebo-controlled first-in-human dose escalation).",
    notes = "Yu 2026 Methods 'Clinical Studies' and 'Concentration-QT Analysis'. Triplicate 12-lead ECGs pre-dose and 1, 2, 3, 4, 8 and 24 h after the single dose (single-dose cohorts) or the last dose on Day 85 (multiple-dose cohorts), read centrally (Supplemental Methods)."
  )

  ini({
    # Yu 2026 Figure 4 caption and Results 'QT/QTc Prolongation Potential':
    # 'DeltaDeltaQTcF (ms) = 0.66 (ms) + 0.0019 (ms per ng/mL) x ION-682884
    # plasma concentration (ng/mL)'.
    e0 <- 0.66
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)") # Figure 4 caption: 0.66 ms
    slope <- 0.0019
    label("Linear concentration-DeltaDeltaQTcF slope (ms/(ng/mL))") # Figure 4 caption and Results: 0.0019 (90% CI -0.0028 to 0.0065) ms per ng/mL

    # Random intercept and slope per subject and the residual error are not
    # reported, so no etas are declared and the residual SD is fixed(0).
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)") # not reported
  })

  model({
    QTcF <- e0 + slope * CP_EPLONTERSEN_NGML
    QTcF ~ add(addSd)
  })
}
