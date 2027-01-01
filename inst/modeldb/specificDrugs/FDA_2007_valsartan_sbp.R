FDA_2007_valsartan_sbp <- function() {
  description <- paste(
    "Static (landmark) two-parameter Emax dose-response model for change from",
    "baseline to end of Phase 1 (2 weeks) in trough sitting systolic blood",
    "pressure (SSBP) versus weight-adjusted once-daily valsartan tablet dose",
    "(mg/kg) in hypertensive pediatric patients aged 6 to 16 years",
    "(Study CVAL489A2302, ITT1 population, N = 259; NDA 021283 SUPPL-24).",
    "Fitted by the sponsor (Novartis) at the FDA medical reviewer's request.",
    "Because Phase 1 used a Written Request Type C design without a concurrent",
    "placebo arm, zero-dose change from baseline is structurally zero (E0 = 0).",
    "There are no ODE states and no rxode2 dose events; weight-adjusted dose",
    "enters via DOSE / WT using canonical DOSE (mg) and WT (kg) covariates.",
    "No inter-individual variability or residual error standard deviation was",
    "reported in Table 3; addSd is held at 0 so simulations return deterministic",
    "typical-value predictions. Diastolic sibling from the same review:",
    "modellib('FDA_2007_valsartan_dbp')."
  )

  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Approval Package for Application Number 21-283/S-024",
    "(NDA 021283 SUPPL-24), Diovan (valsartan) 40, 80, 160, and 320 mg",
    "Tablets, Novartis Pharmaceuticals Corporation; decision date 2007-11-29.",
    "Joint Medical-Statistical Review of Study CVAL489A2302 (Shari L. Targum,",
    "M.D. and Valeria Freidlin, Ph.D.), Section 9.1, Table 3 (PDF p. 77;",
    "repeated in Statistical Review, PDF p. 153) and Figure 3 (PDF p. 78 /",
    "p. 154). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2007/021283Orig1s024.pdf",
    "The same review is also posted with the pediatric reviews of NDA 021283:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021283_Valsartan_Clinical_PREA.pdf",
    "and",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021283_Valsartan_Statistical_PREA.pdf",
    sep = " "
  )

  vignette <- "FDA_2007_valsartan"

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mmHg"
  )

  covariateData <- list(
    DOSE = list(
      description = "Assigned once-daily oral valsartan tablet dose during Phase 1 (2 weeks).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In Study CVAL489A2302 Phase 1, patients weighing < 35 kg received",
        "10, 40, or 80 mg once daily (low, medium, high dose groups), and",
        "patients weighing >= 35 kg received 20 (2 x 10 mg), 80, or 160 mg",
        "once daily (Pharmacometrics Review Table 2, PDF p. 196). Enters the",
        "Emax equation as weight-adjusted dose DOSE / WT (mg/kg). Set DOSE = 0",
        "to evaluate the zero-dose boundary (dsbp = 0). No rxode2 dosing",
        "events are consumed."
      ),
      source_name = "Valsartan dose (mg), combined with body weight as weight-adjusted dose (mg/kg)"
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline body weight used to compute the weight-adjusted",
        "valsartan dose DOSE / WT (mg/kg) in Table 3 and Figure 3. Study A2302",
        "eligibility required weight > 20 kg; Phase 1 mean (SD) weight was",
        "65-66 (34-36) kg across dose groups, with 17-18% < 35 kg (Medical-",
        "Statistical Review, PDF p. 74). Mean (SD) weight-adjusted doses were",
        "0.4 (0.32), 1.3 (0.48), and 2.7 (0.96) mg/kg in the low, medium, and",
        "high dose groups, respectively."
      ),
      source_name = "Weight (kg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 259L,
    n_studies = 1L,
    n_observations = 259L,
    age_range = "6-16 years (mean 11.4, SD 3 years; 49-51% aged 6-11 years)",
    weight_range = "> 20 kg (mean 65-66, SD 34-36 kg across Phase 1 arms; 17-18% < 35 kg)",
    sex_female_pct = 40,
    race_ethnicity = c(Black = 49, White = 46, Other = 5),
    disease_state = paste(
      "Pediatric hypertension (baseline mean trough SSBP > 95th percentile for",
      "age, sex, and height; 63% previously treated for hypertension; 37.9%",
      "renal/urinary disorder history; 54% baseline BMI > 95th percentile).",
      "Baseline mean (SD) SSBP 131.4 (10.54), 133.3 (9.91), and 133.2 (9.70)",
      "mmHg across low, medium, and high dose groups (Table 9-1, PDF p. 76)."
    ),
    dose_range = paste(
      "Valsartan pediatric/adult tablets 10, 40, or 80 mg QD (weight < 35 kg)",
      "and 20, 80, or 160 mg QD (weight >= 35 kg) for 2 weeks; mean (SD)",
      "weight-adjusted doses 0.4 (0.32), 1.3 (0.48), and 2.7 (0.96) mg/kg"
    ),
    regions = "Multicenter international (~50% United States)",
    notes = paste(
      "Study CVAL489A2302 randomized 261 hypertensive children aged 6-16 years",
      "in a 2:1:2 ratio (low N = 103, medium N = 53, high N = 105); the Phase 1",
      "ITT1 efficacy population comprised N = 259 subjects (low N = 102,",
      "medium N = 52, high N = 105). Baseline demographics from Integrated",
      "Review of Efficacy Table 1 (PDF p. 46) and Medical-Statistical Review",
      "(PDF p. 74); 32-37% Hispanic ethnicity reported separately from race.",
      "Trough SSBP was the mean of 3 consecutive sitting readings measured",
      "22-26 h post-dose at Baseline (Visit 2) and End of Phase 1 (Visit 4,",
      "Day 14; mean Phase 1 exposure 14.1 +/- 2.93 days). The sponsor fitted",
      "this Emax model at the FDA medical reviewer's request and noted that",
      "high individual variability (arm SD 9.12-11.16 mmHg) prevented any",
      "single curve from achieving a clear 'best fit' over linear or log-linear",
      "alternatives (PDF pp. 77-78 and Pharmacometrics Review Q2, PDF p. 194)."
    )
  )

  ini({
    # ==================================================================
    # Sponsor Emax model on change from baseline in trough SSBP in
    # Study CVAL489A2302 Phase 1 (ITT1 population, N = 259).
    # Source: Medical-Statistical Review Section 9.1, Table 3 (PDF p. 77;
    # repeated in Statistical Review, PDF p. 153). Verified visually
    # against Figure 3 (PDF p. 78 / p. 154) and arm means in Table 9-1.
    # ==================================================================
    emax <- -11.85; label("Maximum change from baseline in sitting systolic blood pressure (mmHg)")  # Medical-Statistical Review Section 9.1, Table 3 (PDF p. 77 / p. 153), 'Emax Model on SSBP': Emax = -11.85 (SE 1.2051, p < 0.0001)
    led50 <- log(0.152); label("Weight-adjusted valsartan dose producing half the maximum dSBP effect (mg/kg)")  # Medical-Statistical Review Section 9.1, Table 3 (PDF p. 77 / p. 153), 'Emax Model on SSBP': ED50 = 0.152 mg/kg (SE 0.0861, p = 0.0796)

    # ==================================================================
    # No residual error SD or inter-individual variability is printed in
    # Table 3 (observed Phase 1 arm SDs of change from baseline in SSBP
    # were 9.12-11.16 mmHg in Table 9-1). addSd is set to 0 as a
    # syntactic placeholder so rxSolve returns deterministic typical-value
    # Emax predictions without inventing an unprinted residual model.
    # ==================================================================
    addSd <- fixed(0); label("Additive residual SD on dSBP; not reported by the source (mmHg)")  # Not reported in Table 3; placeholder so rxSolve returns deterministic Emax predictions
  })

  model({
    ed50 <- exp(led50)
    dose_mgkg <- DOSE / WT

    # Two-parameter Emax model (E0 = 0; no placebo arm in Phase 1).
    # Negative dsbp indicates systolic blood pressure reduction (mmHg).
    dsbp <- emax * dose_mgkg / (ed50 + dose_mgkg)
    dsbp ~ add(addSd)
  })
}
