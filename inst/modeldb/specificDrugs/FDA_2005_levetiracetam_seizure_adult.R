FDA_2005_levetiracetam_seizure_adult <- function() {
  description <- paste(
    "Linear mixed-effects concentration-response model for levetiracetam",
    "(Keppra) adjunctive therapy in adults aged 16-72 years with refractory",
    "partial-onset seizures (phase III studies N051, N132, N138 and N052;",
    "1022 patients, 671 on levetiracetam and 351 on placebo), fitted by",
    "the FDA pharmacometric reviewer to compare the concentration-response",
    "relationship with the pediatric one. The percent change from baseline",
    "in the number of partial seizures is proportional to the observed",
    "levetiracetam trough plasma concentration with a slope of -1.7 % per",
    "ug/mL and no intercept (the same slope-only model as the pediatric",
    "fit). The review prints only the typical slope: the between-subject",
    "variance of the slope and the residual variance are not reported and",
    "are fixed to 0 here, so the model gives the population-predicted",
    "response. PD-only: the trough concentration is supplied as the",
    "covariate CTROUGH. Companion pediatric fit:",
    "FDA_2005_levetiracetam_seizure_pediatric."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation",
    "and Research (CDER), Office of Clinical Pharmacology and",
    "Biopharmaceutics. NDA 21-035 SE5-040 / NDA 21-505 SE5-007",
    "(levetiracetam, Keppra tablets and oral solution; UCB Pharma),",
    "Clinical Pharmacology and Biopharmaceutics Review (pediatric",
    "written-request response; pharmacometric reviewer Leslie Kenna,",
    "signed 2005-06-01; supplement approved 2005-06-21), Reviewer's",
    "Analysis 'Response to Keppra: Adult vs. Pediatric Patients' (PDF",
    "pp. 10-15, slope on PDF p. 11) and Methods (PDF pp. 16-19). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021035s040,",
    "021505s007_levetiracetam_Keppra-ClinPharmRev.pdf."
  )
  vignette <- "FDA_2005_levetiracetam"
  units <- list(
    time = "day",
    dosing = "(none; PD-only model driven by the CTROUGH covariate)",
    concentration = "(output seizurefreqcfb is a percent change from baseline; CTROUGH is in ug/mL)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed levetiracetam trough (pre-dose) plasma concentration at the study visit",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL levetiracetam plasma concentration measured pre-dose at each study visit of the adult phase III studies (500-2000 mg b.i.d.); the response is the percent change in partial-seizure count over the preceding dosing period. Enters linearly through the origin, seizurefreqcfb = slope * CTROUGH, so CTROUGH = 0 (placebo) gives 0. Units are taken as ug/mL, the unit of every levetiracetam concentration in the review.",
      source_name = "LEV Concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1022L,
    n_studies = 4L,
    studies = "UCB phase III placebo-controlled add-on studies N132 (parallel, 500 and 1500 mg b.i.d., 294 subjects, 38 weeks), N051 (crossover, 500 and 1000 mg b.i.d., 324 subjects, 32 weeks), N138 (parallel, 1500 mg b.i.d. add-on then monotherapy, 286 subjects, 16 weeks) and N052 (parallel, 1000 and 2000 mg b.i.d., 119 subjects, 24 weeks).",
    age_range = "16-72 years",
    disease_state = "Adults with refractory partial-onset seizures on up to two (N052: three) concomitant antiepileptic drugs.",
    dose_range = "Placebo or levetiracetam 500-2000 mg b.i.d.",
    n_arms = c(levetiracetam = 671L, placebo = 351L),
    notes = "Analysis data set fda04q.xpt submitted by the sponsor on 2005-04-15. Fitted in S-PLUS 6.2 by the FDA reviewer; concentration was preferred to treatment as the response covariate (AIC 82251.78 vs 83042.4, review Table 1)."
  )

  ini({
    slope <- -1.7; label("Percent change in partial-seizure count per unit trough concentration (%/(ug/mL))") # Reviewer's Analysis PDF p. 11: 'slope = -1.7 in adult patients'
    etaslope ~ fixed(0) # between-subject variance of the slope not reported in the review
    addSd <- fixed(0); label("Additive residual SD (%)") # residual variance not reported in the review
  })

  model({
    seizurefreqcfb <- (slope + etaslope) * CTROUGH
    seizurefreqcfb ~ add(addSd)
  })
}
