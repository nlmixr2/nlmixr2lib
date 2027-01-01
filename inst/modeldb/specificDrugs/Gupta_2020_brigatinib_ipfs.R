Gupta_2020_brigatinib_ipfs <- function() {
  description <- paste0(
    "Parametric time-to-event exposure-EFFICACY model for intracranial ",
    "progression-free survival (iPFS) as a function of the brigatinib ",
    "daily time-varying AUC, in adults with ALK-positive non-small cell ",
    "lung cancer pooled from the phase I/II brigatinib trial ",
    "(NCT01449461, 60-240 mg/day) and the randomized phase II ALTA trial ",
    "(NCT02094573, 90 mg once daily or 180 mg once daily after a 7-day ",
    "lead-in at 90 mg) (Gupta 2020, efficacy population n = 279). ",
    "Log-logistic baseline hazard (shape 1.47, scale 568 days) multiplied ",
    "by exp(log(0.782) * log2(AUC_BRIG_DAY / AUCREF)), so each doubling of ",
    "the daily AUC lowers the hazard by 21.8 percent; no other covariate ",
    "was retained. The shape, scale and log hazard ratio are the values ",
    "of the authors' published simulation code (Supplementary Section ",
    "S2); the reference exposure AUCREF is the typical-patient daily AUC ",
    "under 180 mg once daily used in that code (16.88 ug*h/mL/day), not ",
    "the 90 mg reference the Methods text names. The model reproduces the ",
    "originally published simulated median iPFS by dose (Figure 2c) but ",
    "not the lower medians of the 2021 corrigendum (see the vignette). ",
    "There is no PK layer: the daily AUC is supplied as a time-varying ",
    "data column, derived in the source analysis from the individual ",
    "post hoc parameters of the population PK model packaged as ",
    "Gupta_2021_brigatinib. No frailty (its variance was fixed to 0)."
  )
  reference <- paste(
    "Gupta N, Wang X, Offman E, Rich B, Kerstein D, Hanley M,",
    "Diderichsen PM, Zhang P, Venkatakrishnan K. (2020).",
    "Brigatinib Dose Rationale in Anaplastic Lymphoma Kinase-Positive",
    "Non-Small Cell Lung Cancer: Exposure-Response Analyses of Pivotal ALTA",
    "Study. CPT Pharmacometrics Syst Pharmacol 9:718-730.",
    "doi:10.1002/psp4.12569.",
    "Corrigendum: CPT Pharmacometrics Syst Pharmacol 10:1119 (2021),",
    "doi:10.1002/psp4.12698 (revised simulated PFS, iPFS and OS; model",
    "estimates unchanged).",
    "Individual brigatinib exposures derive from the population PK model",
    "of Gupta 2021; see modellib('Gupta_2021_brigatinib')."
  )
  vignette <- "Gupta_2020_brigatinib_exposure_response"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRIG_DAY covariate column)",
    concentration = "sur (probability of remaining free of intracranial progression or death, 0-1); also cumhaz and haz (per day)"
  )

  covariateData <- list(
    AUC_BRIG_DAY = list(
      description = "Individual brigatinib AUC over each treatment day, a time-varying covariate. Supplied as data: this model has no PK layer. Gupta 2020 integrated the individual predicted concentration-time profile (actual dosing history and individual post hoc parameters of the Gupta 2021 population PK model) over each day, AUC(t) = integral of C(u) from t - 1 to t days.",
      units = "ug*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as log2(AUC_BRIG_DAY / 16.877562): each doubling multiplies",
        "the hazard by 0.782. Must be strictly positive on every record",
        "(log of zero). The source works in ng*h/mL; 1 ug*h/mL = 1000",
        "ng*h/mL. At steady state on an uninterrupted regimen the daily AUC",
        "equals dose / (CL/F); for the typical Gupta 2021 patient (albumin",
        "38 g/L, CL/F 10.6 L/h) that is 8.5 ug*h/mL/day at 90 mg and 17.0 at",
        "180 mg."
      ),
      source_name = "AUC (daily time-varying AUC)"
    )
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of intracranial progression or death",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 279L,
    n_studies = 2L,
    n_observations = "One intracranial-progression-free-survival time (event or right-censored) per patient; event count not reported",
    age_range = "18-83 years (median 54; Gupta 2020 Table 1, efficacy population)",
    weight_range = "not reported for the exposure-response populations",
    sex_female_pct = 55.2,
    race_ethnicity = c(White = 70.6, Asian = 26.5, Black = 1.4),
    disease_state = "Locally advanced or metastatic ALK-positive non-small cell lung cancer; ALTA patients had progressed on crizotinib. ECOG 0 / 1 / 2 in 36.9 / 58.4 / 4.7 percent; prior chemotherapy 73.8 percent; brain metastases at baseline 19.7 percent; current or prior smoker 33.5 percent.",
    dose_range = "Phase I/II: brigatinib 60-240 mg/day in the ALK-positive NSCLC efficacy subset (30-300 mg/day overall, once or twice daily). ALTA: 90 mg once daily (arm A) or 180 mg once daily after a 7-day lead-in at 90 mg (arm B).",
    regions = "Multinational (phase I/II and ALTA); per-region counts not reported.",
    notes = paste(
      "Efficacy exposure-response population: patients with ALK-positive",
      "NSCLC who received at least one brigatinib dose, were in the",
      "population PK analysis and had at least one post-baseline efficacy",
      "assessment (phase I/II n = 78, ALTA n = 201). Observed ALTA median",
      "iPFS 12.8 months (90 mg) and 18.4 months (180 mg)."
    )
  )

  paper_specific_parameters <- c("shape_loglogistic", "scale_loglogistic")

  ini({
    # Supplementary Section S2 (simulation code), mrgsolve iPFS model $PARAM
    # block: SHAPE = 1.47, SCALE = 568, LHR_AUC = -0.246. Supplementary
    # Section S1 is the NONMEM control stream of the same model with initial
    # estimates 1.6, 280 and -0.1, and $OMEGA 0 FIX on the frailty. The
    # hazard ratio exp(-0.246) = 0.782 matches the Results ('0.782 (95% CI,
    # 0.737-0.829)') and Table 2 (0.78).
    shape_loglogistic <- 1.47; label("Shape of the log-logistic baseline hazard (unitless)") # Supplementary Section S2, iPFS model $PARAM: SHAPE = 1.47
    scale_loglogistic <- 568; label("Scale of the log-logistic baseline hazard (day)") # Supplementary Section S2, iPFS model $PARAM: SCALE = 568
    cov_auc_haz <- -0.246; label("Log hazard ratio per doubling of the daily AUC relative to AUCREF (unitless)") # Supplementary Section S2, LHR_AUC = -0.246; Results hazard ratio 0.782

    # The source likelihood is the survival / event density of a
    # time-to-event model; this residual exists only so rxode2 has an error
    # model to attach to the survival probability.
    addSd <- fixed(0.001); label("Placeholder additive residual SD on the survival probability (unitless)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Reference daily AUC: the typical-patient (all random effects zero,
    # albumin 38 g/L) daily AUC at steady state under 180 mg once daily,
    # 16877.562 ng*h/mL in Supplementary Section S2 ($PARAM AUCREF), here in
    # ug*h/mL/day. The source code uses the full time-varying typical
    # profile (90 mg lead-in on days 1-7); the constant steady-state value is
    # used here.
    aucref <- 16.877562

    lhr <- cov_auc_haz * log(AUC_BRIG_DAY / aucref) / log(2)

    # Log-logistic baseline hazard as coded in Supplementary Sections S1 and
    # S2, including the 0.001-day offset that keeps the hazard finite at
    # t = 0 when shape < 1.
    haz0 <- (shape_loglogistic / scale_loglogistic) * ((time + 0.001) / scale_loglogistic)^(shape_loglogistic - 1) / (1 + ((time + 0.001) / scale_loglogistic)^shape_loglogistic)
    haz <- haz0 * exp(lhr)

    d/dt(cumhaz) <- haz
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
