FDA_2007_valsartan_sbp <- function() {
  description <- paste(
    "Hyperbolic Emax dose-response model for the change from baseline in",
    "trough mean sitting systolic blood pressure (SSBP, mmHg) after 2 weeks",
    "of once-daily oral valsartan (Diovan) tablets in hypertensive children",
    "and adolescents aged 6 to 16 years (Study VAL489A2302 Phase 1, ITT1",
    "population, N = 259). Fitted by the sponsor (Novartis) at the FDA",
    "medical reviewer's request and reported in the FDA Pediatric",
    "Medical-Statistical Review of NDA 21-283 efficacy supplement SE5-024",
    "(letter date 2007-05-29; review signed 2007-10-04; posted under",
    "Drugs@FDA NDA 021283 original approval date 2001-07-18). Change from",
    "baseline follows sbpcfb = Emax * DOSE / (ED50 + DOSE) with zero",
    "intercept, where DOSE is the individual weight-adjusted daily dose in",
    "mg/kg. Study VAL489A2302 collected no pharmacokinetic samples and had",
    "no concurrent placebo arm in Phase 1; neither between-subject",
    "variability nor residual error SD was reported in the review, so the",
    "additive residual SD is held at zero (deterministic typical-value",
    "prediction). Companion diastolic blood pressure model:",
    "FDA_2007_valsartan_dbp."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 021283 (Diovan, valsartan tablets; Novartis),",
    "pediatric efficacy supplement SE5-024 (letter date 2007-05-29; listed",
    "on Drugs@FDA under NDA 021283 ORIG-1 original approval 2001-07-18).",
    "Medical-Statistical Review (Medical Reviewer Shari Targum, M.D.;",
    "Statistical Reviewer Valeria Freidlin, Ph.D.; signed 2007-10-04).",
    "Study VAL489A2302 Phase 1 (ITT1 population), Section c 'Emax model',",
    "Table 3 (PDF p. 10) and Figure 3 (PDF p. 11). URLs:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021283_Valsartan_Clinical_PREA.pdf",
    "and",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021283_Valsartan_Statistical_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2007_valsartan"
  units <- list(
    time = "day",
    dosing = "mg/kg (once-daily weight-adjusted valsartan dose supplied as the DOSE covariate)",
    concentration = "mmHg (change from baseline in trough mean sitting systolic blood pressure, sbpcfb)",
    sbpcfb = "mmHg"
  )

  covariateData <- list(
    DOSE = list(
      description = "Weight-adjusted once-daily oral valsartan dose administered during Phase 1 (2-week double-blind dose-ranging phase)",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the canonical DOSE register entry (per-subject",
        "assigned dose, here normalized by baseline body weight in kg). In",
        "Study VAL489A2302 Phase 1, patients < 35 kg received 10, 40, or",
        "80 mg QD and patients >= 35 kg received 20, 80, or 160 mg QD;",
        "mean (SD) weight-adjusted doses were 0.4 (0.32), 1.3 (0.48), and",
        "2.7 (0.96) mg/kg in the low, medium, and high dose groups",
        "(review PDF p. 8), spanning approximately 0.08 to 4.66 mg/kg in",
        "Figure 3 (PDF p. 11). Phase 1 had no concurrent placebo arm;",
        "DOSE = 0 yields sbpcfb = 0. When constructing rxode2 event tables,",
        "place event columns (id, time, amt, evid, cmt) before DOSE."
      ),
      source_name = "Weight-Adjusted Dose (mg/kg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 259L,
    n_studies = 1L,
    studies = "Novartis Study VAL489A2302 (Phase 1: 2-week double-blind, randomized, multicenter dose-ranging phase; ITT1 population, N = 259: 102 low, 52 medium, 105 high dose).",
    age_range = "6-16 years (49-51% aged 6-11 years across dose groups)",
    age_mean = "11.4 years (SD 3 years across all three dose groups)",
    weight_range = ">= 20 kg (17-18% < 35 kg in each dose group)",
    weight_mean = "65-66 kg (SD 34-36 kg across dose groups)",
    sex_female_pct = NA_real_,
    race_ethnicity = "47-51% Black, 32-37% Hispanic across dose groups (review PDF p. 7)",
    disease_state = "Pediatric hypertension (baseline mean sitting SBP > 95th percentile for age, gender, and height; 37.9% renal/urinary disorder, 7.7% chronic renal failure, 8% renal transplant, 54% baseline BMI > 95th percentile)",
    dose_range = "10, 40, or 80 mg QD (< 35 kg) and 20, 80, or 160 mg QD (>= 35 kg) oral valsartan tablets for 2 weeks; mean (SD) weight-adjusted dose 0.4 (0.32), 1.3 (0.48), and 2.7 (0.96) mg/kg for low, medium, and high dose groups",
    regions = "Multicenter international (about 49-51% enrolled in the USA)",
    notes = paste(
      "Demographics from Study VAL489A2302 Baseline characteristics (review",
      "PDF p. 7-8): 261 randomized in Phase 1 (103 low, 53 medium, 105 high),",
      "245 completed Phase 1, 259 in the ITT1 efficacy analysis (102 low,",
      "52 medium, 105 high). Approximately 55-63% were male in the low and",
      "high dose groups and 45% in the medium dose group; mean BMI was",
      "26-27 kg/m^2 and 47-54% were < Tanner stage 3. Baseline mean (SD)",
      "SSBP was 131.4 (10.54), 133.3 (9.91), and 133.2 (9.70) mmHg for low,",
      "medium, and high dose groups (Table 9-1, PDF p. 9). Mean exposure in",
      "Phase 1 was 14.1 (SD 2.93) days. No PK assessments were performed."
    )
  )

  ini({
    # Sponsor Emax dose-response fit on SSBP change from baseline at end of
    # Phase 1 (Study VAL489A2302, ITT1 population, N = 259); Review PDF p. 10,
    # Table 3 ('Emax Model on SSBP'). Bare emax is used because the maximal
    # effect is negative (blood pressure reduction).
    emax <- -11.85; label("Maximal change from baseline in mean sitting systolic blood pressure Emax (mmHg)") # Review PDF p. 10, Table 3 'Emax Model on SSBP', row 'Emax' = -11.85 (SE 1.2051, p < 0.0001)
    led50 <- log(0.152); label("Weight-adjusted valsartan dose producing half-maximal SSBP reduction ED50 (mg/kg)") # Review PDF p. 10, Table 3 'Emax Model on SSBP', row 'ED50 (mg/kg)' = 0.152 (SE 0.0861, p = 0.0796)

    # Neither between-subject variability nor residual error magnitude was
    # reported in Table 3; additive residual SD is held at 0 so simulations
    # return the deterministic Emax curve plotted in Figure 3 (PDF p. 11).
    addSd <- fixed(0); label("Additive residual SD on sitting SBP change from baseline; not reported (mmHg)") # Not reported in review Table 3; held at 0
  })

  model({
    ed50 <- exp(led50)
    # Hyperbolic Emax model with zero intercept verified against Figure 3 (PDF p. 11)
    sbpcfb <- emax * DOSE / (ed50 + DOSE)
    sbpcfb ~ add(addSd)
  })
}
