FDA_2002_estradiol <- function() {
  description <- paste(
    "Sponsor-fitted exposure-response (Emax) model relating average,",
    "baseline-adjusted, steady-state serum estradiol concentration (C, pg/mL)",
    "to the 2-year absolute change in lumbar spine bone mineral density",
    "(BMD, g/cm^2) in hysterectomized postmenopausal women receiving",
    "Alora transdermal estradiol systems (0.025, 0.050, or 0.075 mg/day)",
    "or placebo in Phase III Protocol 1996023 (FDA NDA 021310 OCPB Review,",
    "Table 6). R = Emax * C / (CE50 + C) + PR, with placebo response PR",
    "fixed to the placebo-group mean BMD change (-0.0053 g/cm^2),",
    "Emax = 0.0610 g/cm^2, and CE50 = 11.9063 pg/mL (model R^2 = 0.49).",
    "Fitted by nonlinear least-squares regression to individual 2-year data;",
    "no between-subject or residual variance was reported in the review, so",
    "the model returns the typical prediction only. Exposure enters as the",
    "covariate CAV (average baseline-adjusted steady-state serum estradiol",
    "concentration across Cycles 13, 20, and 26, in pg/mL)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation",
    "and Research (CDER). Alora (estradiol transdermal system), NDA 021310",
    "(ORIG-1), Office of Clinical Pharmacology and Biopharmaceutics (OCPB)",
    "Review (Reviewer: Wei Qiu, Ph.D.; signed 2002-01-16), NDA approval",
    "date 2002-04-05.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2002/21310.pdf.",
    "Model fitted by the sponsor (Watson Laboratories, Inc.) and reviewed",
    "by FDA OCPB (OCPB Review pp. 5-6, 8-9; Table 6; PDF pp. 108-109,",
    "111-112)."
  )
  vignette <- "FDA_2002_estradiol"
  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "pg/mL"
  )

  covariateData <- list(
    CAV = list(
      description = "Average, baseline-adjusted, steady-state serum estradiol concentration across Cycles 13, 20, and 26 (Months 12, 18, and 24).",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual mean baseline-adjusted steady-state serum estradiol",
        "concentration measured at the end of Cycles 13, 20, and 26 in",
        "Protocol 1996023 (OCPB Review Table 1, p. 5, and Section IV.A, p. 8).",
        "Arm mean (SD) baseline-adjusted values: 3.2 (8.62) pg/mL for placebo,",
        "18.6 (12.17) pg/mL for Alora 0.025 mg/day, 35.9 (23.78) pg/mL for",
        "Alora 0.050 mg/day, and 50.1 (36.07) pg/mL for Alora 0.075 mg/day.",
        "Set CAV = 0 pg/mL for zero net estradiol exposure (returns PR =",
        "-0.0053 g/cm^2). This static exposure-response model has no PK layer."
      ),
      source_name = "C"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 355L,
    n_studies = 1L,
    age_range = "26-69 years (mean 53.2, SD 7, median 54)",
    weight_range = "42.9-139.3 kg (94.5-307.0 lbs; mean 75.8 kg / 167.2 lbs, median 73.7 kg / 162.5 lbs)",
    sex_female_pct = 100,
    race_ethnicity = c(Caucasian = 86.5, Black = 7.0, Hispanic = 3.7, Other = 2.8),
    disease_state = "Hysterectomized, non-osteoporotic postmenopausal women (lumbar spine T-score > -2.5; mean baseline lumbar spine BMD 1.05 g/cm^2, mean T-score -0.64) enrolled for prevention of postmenopausal osteoporosis",
    dose_range = "Alora transdermal estradiol system 0.025 mg/day (9 cm^2, n = 89), 0.050 mg/day (18 cm^2, n = 90), 0.075 mg/day (18 + 9 cm^2, n = 89), or placebo (n = 87), applied twice weekly (~3.5 days) to the lower abdomen for 24 months (26 cycles); all received 1000 mg/day oral elemental calcium",
    regions = "United States (22 multicenter sites)",
    notes = paste(
      "Demographics from FDA Statistical Review Table 2 (N = 355 randomized,",
      "Protocol 1996023; 52% bilateral oophorectomy; mean 16.1 years since",
      "hysterectomy). PK evaluable population: 321 subjects with baseline",
      "serum estradiol after 34 exclusions (OCPB Review p. 7; Cycle 13",
      "n = 197, Cycle 20 n = 175, Cycle 26 n = 186; Table 4). Efficacy",
      "population: 196 2-year completers and 258 ITT-LOCF subjects (Final",
      "Printed Labeling; Medical and Statistical Reviews). The exact sample",
      "size of the evaluable subset entering Table 6 is not printed in the",
      "review (redacted in sponsor letter dated 2001-10-16, PDF p. 128)."
    )
  )

  ini({
    # Sponsor-fitted Emax exposure-response model for 2-year absolute change
    # in lumbar spine BMD (g/cm^2) vs average baseline-adjusted steady-state
    # serum estradiol concentration C (pg/mL):
    #   R = Emax * C / (CE50 + C) + PR
    # Fitted by nonlinear least squares to individual 2-year data; no IIV or
    # residual SD printed in the review (model R^2 = 0.49; r^2 = 0.486).
    e0 <- fixed(-0.0053)
    label("Placebo response PR, mean 2-year change in lumbar spine BMD in placebo group (g/cm^2)") # OCPB Review p. 8 (PDF p. 111): PR set as a fixed variable equal to placebo-group average change in BMD = -0.0053 g/cm^2
    lemax <- log(0.0610)
    label("Maximal estradiol-attributable 2-year increase in lumbar spine BMD (g/cm^2)") # OCPB Review Table 6, p. 9 (PDF p. 112): Emax = 0.0610 (SE 0.0122, 95% CI 0.0368 to 0.0852, p < .001)
    lec50 <- log(11.9063)
    label("Average baseline-adjusted steady-state serum estradiol concentration producing 50% of Emax (pg/mL)") # OCPB Review Table 6, p. 9 (PDF p. 112): CE50 = 11.9063 (SE 8.5573, 95% CI -5.0235 to 28.8361)
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # OCPB Review Section IV.A, p. 8 (PDF p. 111): R = Emax * C / (CE50 + C) + PR
    bmdcfb <- e0 + emax * CAV / (ec50 + CAV)
  })
}
