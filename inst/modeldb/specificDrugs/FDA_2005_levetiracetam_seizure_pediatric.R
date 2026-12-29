FDA_2005_levetiracetam_seizure_pediatric <- function() {
  description <- paste(
    "Linear mixed-effects concentration-response model for levetiracetam",
    "(Keppra) adjunctive therapy in pediatric patients aged 4-16 years with",
    "refractory partial-onset seizures (pivotal study N159; 198 patients,",
    "101 on levetiracetam and 97 on placebo), fitted by the FDA",
    "pharmacometric reviewer. The percent change from baseline in the",
    "number of partial seizures is proportional to the observed",
    "levetiracetam trough plasma concentration with a slope of -2.0 % per",
    "ug/mL and no intercept (a slope-only model was preferred to a",
    "slope-plus-intercept model). The review prints only the typical",
    "slope: the between-subject variance of the slope and the residual",
    "variance are not reported and are fixed to 0 here, so the model gives",
    "the population-predicted response. PD-only: the trough concentration",
    "is supplied as the covariate CTROUGH. Companion adult fit:",
    "FDA_2005_levetiracetam_seizure_adult; companion pediatric popPK:",
    "FDA_2005_levetiracetam."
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
      notes = "TOTAL levetiracetam plasma concentration measured pre-dose at each biweekly visit of study N159 during titration (20, 40, 60 mg/kg/day) and evaluation; the response is the percent change in partial-seizure count over the preceding dosing period. Enters linearly through the origin, seizurefreqcfb = slope * CTROUGH, so CTROUGH = 0 (placebo) gives 0. Units are taken as ug/mL, the unit of every levetiracetam concentration in the review; the figure axis ('LEV Concentration', 0-80) is unlabelled.",
      source_name = "LEV Concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 198L,
    n_studies = 1L,
    studies = "UCB study N159 (randomized, double-blind, placebo-controlled, multicentre; 8-week baseline, then levetiracetam titrated every 2 weeks from 20 to 40 to 60 mg/kg/day, then evaluation period).",
    age_range = "4-16 years",
    disease_state = "Pediatric patients with refractory partial-onset seizures on adjunctive therapy.",
    dose_range = "Placebo or levetiracetam 20-60 mg/kg/day in two divided doses.",
    n_arms = c(levetiracetam = 101L, placebo = 97L),
    notes = "Analysis data set fda02q.xpt submitted by the sponsor on 2005-04-15. Fitted in S-PLUS 6.2 by the FDA reviewer; concentration was preferred to treatment as the response covariate (AIC 16776.7 vs 16907.9, review Table 1)."
  )

  ini({
    slope <- -2.0; label("Percent change in partial-seizure count per unit trough concentration (%/(ug/mL))") # Reviewer's Analysis PDF p. 11: 'slope = -2.0 in pediatric patients'
    etaslope ~ fixed(0) # between-subject variance of the slope not reported in the review
    addSd <- fixed(0); label("Additive residual SD (%)") # residual variance not reported in the review
  })

  model({
    seizurefreqcfb <- (slope + etaslope) * CTROUGH
    seizurefreqcfb ~ add(addSd)
  })
}
