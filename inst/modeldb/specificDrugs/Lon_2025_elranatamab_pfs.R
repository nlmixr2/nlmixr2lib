Lon_2025_elranatamab_pfs <- function() {
  description <- paste0(
    "Relative-hazard layer of the Cox proportional-hazards exposure-",
    "efficacy model for progression-free survival (PFS, investigator per ",
    "IMWG) on the BCMA x CD3 bispecific antibody elranatamab in adults ",
    "with relapsed or refractory multiple myeloma, pooled from ",
    "MagnetisMM-1, -2, -3 and -9 (Lon 2025, Table 3, N = 312, 185 events). ",
    "The hazard is h0(t) * exp(-0.3422 * log10(CAV) + 1.065 * ",
    "log10(SBCMA) + 0.7482 * PRIOR_BCMA), where CAV is the ",
    "time-varying cumulative average FREE elranatamab concentration from ",
    "the first dose to time t (Cave,t), SBCMA the baseline free soluble ",
    "BCMA concentration in ng/mL, and PRIOR_BCMA flags prior ",
    "BCMA-directed therapy. Each tenfold higher exposure lowers the hazard ",
    "of progression or death by 29 percent; each tenfold higher baseline ",
    "sBCMA raises it 2.9-fold. The baseline hazard h0(t) of a Cox model is ",
    "nonparametric and not published, so this model returns the relative ",
    "hazard only and cannot simulate event times; only ratios of hr ",
    "between covariate settings are meaningful. No PK layer and no ODE: ",
    "CAV is a time-varying data column derived from the population PK ",
    "model (see Hibma_2026_elranatamab)."
  )
  reference <- paste(
    "Lon H-K, Hibma J, Jiang S, Sullivan S, Vandendries E, Skoura A,",
    "Wang D, Elmeliegy M. Population Exposure-Response Efficacy Analysis",
    "of Elranatamab (PF-06863135) in Patients with Multiple Myeloma.",
    "Target Oncol. 2025;20(5):803-819. doi:10.1007/s11523-025-01168-y.",
    "Exposures derive from the population PK model of elranatamab (Hibma",
    "et al.); see modellib('Hibma_2026_elranatamab').",
    sep = " "
  )
  vignette <- "Lon_2025_elranatamab"
  units <- list(
    time = "n/a (relative hazard only; the Cox baseline hazard is nonparametric and unpublished)",
    dosing = "n/a (no dose events; exposure enters as the time-varying CAV covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Time-varying cumulative average FREE (unbound) elranatamab serum concentration from the first dose to time t (Cave,t = AUC(0-t) / t).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: Lon 2025 computed it with mrgsolve from individual",
        "post-hoc parameters of the population PK model and the actual",
        "dosing history (interruptions and reductions included), at every",
        "event time in the risk set. Enters as log10(CAV); the base is",
        "inferred (one analysis pipeline, and the same 'Log free (...)",
        "(ng/mL)' row label as the Cave,day28 term whose base the paper's",
        "probabilities pin), not confirmed by the authors. Table 3 labels",
        "it in ng/mL and Figure 4 plots it in ug/mL; the unit does not",
        "change hr ratios, because a unit change adds a constant to the",
        "linear predictor that the baseline hazard absorbs. Must be",
        "strictly positive."
      ),
      source_name = "Cave,t ('Log free (Cave,t) (ng/mL)', Table 3)"
    ),
    SBCMA = list(
      description = "Baseline free soluble B-cell maturation antigen (sBCMA) concentration.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 44.4 ng/mL (range 0.08-606; n = 298 with a baseline value; Supplementary Table 2); the minimum equals the 0.08 ng/mL assay lower limit of quantification (Figure 5 caption); the handling of below-limit values in the analysis is not stated. Enters as log10(SBCMA) (see the vignette's log-base check against the Figure 7A median split).",
      source_name = "Baseline sBCMA ('Log baseline sBCMA', Table 3)"
    ),
    PRIOR_BCMA = list(
      description = "Prior BCMA-directed therapy indicator: 1 = received a BCMA-directed antibody-drug conjugate or BCMA-directed CAR T-cell therapy before elranatamab, 0 = BCMA-therapy-naive.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "31 percent of the analysis population (96 of 312).",
      source_name = "PBCMAF ('With prior BCMA therapy', Table 3)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 312L,
    n_studies = 4L,
    n_observations = "One progression-free-survival time per patient: 185 events (59.3 percent), 127 censored",
    age_range = "36-89 years (median 66; Supplementary Table 2)",
    weight_range = "36.5-159.6 kg (median 71.4)",
    sex_female_pct = 48.7,
    race_ethnicity = c(White = 60, Black = 9, Asian = 15, `Missing or unknown` = 16),
    disease_state = "Relapsed or refractory multiple myeloma; see Lon_2025_elranatamab_orr for the full baseline description.",
    dose_range = "IV 0.1-50 ug/kg QW and SC 80-1000 ug/kg QW (MagnetisMM-1 escalation); SC fixed 76 mg QW after 44 mg or 12/32 mg or 4/20 mg priming (MagnetisMM-1, -3, -9), with Q2W and Q4W switches in MagnetisMM-3 responders.",
    regions = "Multinational (MagnetisMM-1, -3, -9); Japan (MagnetisMM-2).",
    notes = "All 312 response-evaluable patients (MagnetisMM-1 n = 88, -2 n = 4, -3 n = 187, -9 n = 33)."
  )

  ini({
    # Lon 2025 Table 3 ('Model for PFS versus elranatamab exposure metric
    # Cave,t'), N = 312, final Cox model (R survival::coxph). The table
    # prints each coefficient on the log-hazard scale and its hazard ratio
    # exp(coefficient): exp(-0.3422) = 0.7102, exp(1.065) = 2.901,
    # exp(0.7482) = 2.113, all as printed. The Schoenfeld-residual test
    # showed no departure from proportional hazards for the exposure.
    #
    # No baseline hazard is encoded: a Cox fit leaves h0(t) nonparametric,
    # so it is not an unreported parameter but a quantity the method never
    # produces. No IIV and no residual error either.
    cov_cav_haz <- -0.3422; label("Log hazard ratio for progression or death per unit of log10(Cave,t) (unitless)") # Table 3 'Log free (Cave,t) (ng/mL)' coefficient -0.3422, HR 0.7102 (0.6554-0.7696), p < 0.001
    cov_sbcma_haz <- 1.065; label("Log hazard ratio for progression or death per unit of log10(baseline sBCMA) (unitless)") # Table 3 'Log baseline sBCMA' coefficient 1.065, HR 2.901 (2.177-3.866), p < 0.001
    cov_prior_bcma_haz <- 0.7482; label("Log hazard ratio for progression or death after prior BCMA-directed therapy versus none (unitless)") # Table 3 'With prior BCMA therapy' coefficient 0.7482, HR 2.113 (1.548-2.884), p < 0.001
  })

  model({
    # Linear predictor against a hypothetical patient with CAV = 1 ng/mL,
    # SBCMA = 1 ng/mL and no prior BCMA-directed therapy. The subject
    # hazard is h(t) = h0(t) * hr for any baseline h0(t) the user supplies.
    lhr <- cov_cav_haz * log10(CAV) +
      cov_sbcma_haz * log10(SBCMA) +
      cov_prior_bcma_haz * PRIOR_BCMA

    hr <- exp(lhr)
  })
}
