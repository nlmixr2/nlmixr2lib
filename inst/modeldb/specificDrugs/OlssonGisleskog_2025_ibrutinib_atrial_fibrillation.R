OlssonGisleskog_2025_ibrutinib_atrial_fibrillation <- function() {
  description <- paste(
    "Static binomial logistic-regression exposure-safety model for the",
    "incidence of treatment-emergent atrial fibrillation (any grade) in",
    "patients aged 65 years and older with previously untreated mantle cell",
    "lymphoma receiving oral ibrutinib 560 mg once daily (dose reductions to",
    "420 or 280 mg permitted) combined with bendamustine and rituximab in",
    "the phase 3 SHINE study (Olsson Gisleskog 2025; N = 259 patients in the",
    "ibrutinib arm excluding placebo; p = 0.0281 for AUCtau,ss; no tested",
    "prognostic covariate was retained). The event probability is",
    "expit(logit_ref + cov_auc_ibru_logit * AUC_IBRU), where AUC_IBRU is the",
    "individual steady-state 24 h ibrutinib AUC (AUCtau,ss, h*ng/mL; range",
    "57.7-1864 h*ng/mL) derived from the companion population PK model",
    "OlssonGisleskog_2025_ibrutinib using the patient's average daily dose",
    "and CYP3A-inhibitor comedication history up to the first event or end",
    "of the safety period. Back-solved parameters: Supporting Information",
    "Table S2 (which tabulates the fitted logistic coefficients) is not",
    "included in the open-access package; logit_ref (-2.411606) and",
    "cov_auc_ibru_logit (0.001181289) were back-solved by logit-scale ordinary",
    "least squares from main-text Table 4 (10.6%, 11.9%, and 15.1% at the",
    "25th, 50th, and 75th AUCtau,ss percentiles of 235, 349, and 579",
    "h*ng/mL), reproducing all three printed percentages identically to 0.1",
    "percentage points (maximum discrepancy 0.027 percentage points). No PK",
    "layer, no ODE state, and no between-subject random effect; the source",
    "likelihood is Bernoulli, so a fixed placeholder additive residual SD",
    "(0.001) is attached solely so rxode2 accepts the observation.",
    sep = " "
  )
  reference <- paste(
    "Olsson Gisleskog P, Valenzuela B, Treijtel N, Deshpande S, Henninger T,",
    "Perez-Ruixo JJ. Population Pharmacokinetic and Exposure-Response Analyses",
    "of Ibrutinib Combined With Bendamustine and Rituximab in Patients With",
    "Mantle Cell Lymphoma. CPT Pharmacometrics Syst Pharmacol.",
    "2025;14(10):1562-1574. doi:10.1002/psp4.70061.",
    "Exposure-safety analysis: Results 3.3, Figure 3A, and Table 4",
    "(coefficients back-solved from Table 4; Table S2 not in OA package).",
    sep = " "
  )
  vignette <- "OlssonGisleskog_2025_ibrutinib"
  units <- list(
    time = "n/a (static landmark exposure-safety logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IBRU covariate column)",
    concentration = "prob_atrial_fibrillation (probability of treatment-emergent atrial fibrillation of any grade, 0-1; also logit_atrial_fibrillation)"
  )

  covariateData <- list(
    AUC_IBRU = list(
      description = "Individual steady-state 24 h area under the plasma ibrutinib concentration-time curve (AUCtau,ss) up to the first atrial fibrillation event or end of the safety period",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data: this model has no PK layer. Computed in Olsson",
        "Gisleskog 2025 Methods 2.3 as average daily dose divided by",
        "individual apparent clearance CL/F from the companion population PK",
        "model OlssonGisleskog_2025_ibrutinib, weighting both dose and",
        "apparent CL for dose modifications (560/420/280 mg) and concomitant",
        "CYP3A inhibitor history up to the first atrial fibrillation event or",
        "end of the safety period (treatment duration plus 30 days). Enters",
        "the logit linearly and uncentred. Observed ibrutinib-arm exposure",
        "distribution (Results 3.1, Table 3, Table 4): mean (SD) 425 (267)",
        "h*ng/mL, range 57.7-1864 h*ng/mL, 25th / 50th / 75th percentiles",
        "235 / 349 / 579 h*ng/mL (Table 4; Table 3 prints quartile cutoffs",
        "234 / 349 / 581 h*ng/mL). Evaluated within the ibrutinib arm only",
        "(placebo excluded, Table S2 / Figure 3A)."
      ),
      source_name = "AUCtau,ss"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 ibrutinib arm median 71 years (range 65-86; <70 y: 38%,",
        ">=70 y: 62%). Screened as a safety prognostic factor for atrial",
        "fibrillation (Table 1 'S' annotation; subgroups in Table S3) and not",
        "retained (Table S4, p >= 0.05)."
      ),
      source_name = "Age"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 ibrutinib arm median 71.9 kg (range 35-126). Screened as a",
        "safety prognostic factor for atrial fibrillation and not retained",
        "(Table S4)."
      ),
      source_name = "Weight"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Table 1 ibrutinib arm 82/259 female (32%). Screened as a safety",
        "prognostic factor for atrial fibrillation and not retained (Table S4)."
      ),
      source_name = "Sex"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 dichotomises the ibrutinib arm as CRCL >= 60 mL/min 177",
        "(68%) and CRCL < 60 mL/min 82 (32%). Screened as a safety prognostic",
        "factor for atrial fibrillation and not retained (Table S4)."
      ),
      source_name = "Renal function"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A inhibitor coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A inhibitor)",
      notes = paste(
        "Table 1 ibrutinib arm: none 79 (31%), weak or moderate 128 (49%),",
        "strong 52 (20%). Screened as a safety prognostic factor for atrial",
        "fibrillation and not retained (Table S4; unlike any hemorrhage, where",
        "it was significant in Table S5/S6). Its PK effect (1.59-fold higher",
        "ibrutinib bioavailability) enters indirectly through AUC_IBRU."
      ),
      source_name = "Coadministered CYP3A Inhibitor"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 259L,
    n_studies = 1L,
    n_observations = "259 binary atrial fibrillation (any grade) records in the SHINE ibrutinib arm, one per patient (observed overall incidence 13.9% vs 6.5% in the 260 placebo patients; Introduction para 4)",
    age_range = "65-86 years",
    age_median = "71 years",
    weight_range = "35-126 kg",
    weight_median = "71.9 kg",
    bmi_median = "25.7 kg/m^2 (range 16.7-49.2)",
    sex_female_pct = 31.7,
    race_ethnicity = c(
      `White, not Hispanic or Latino` = 71.0,
      `White, Hispanic or Latino` = 4.6,
      Asian = 17.8,
      `Black, of African heritage or African American` = 0.8,
      Other = 5.8
    ),
    disease_state = paste(
      "Previously untreated mantle cell lymphoma in patients 65 years of",
      "age or older (Olsson Gisleskog 2025 Table 1, ibrutinib arm)."
    ),
    dose_range = paste(
      "Ibrutinib 560 mg orally once daily combined with bendamustine and",
      "rituximab; dose reductions to 420 or 280 mg permitted to manage",
      "toxicity (average daily dose up to event or end of safety period used",
      "to compute AUCtau,ss)."
    ),
    regions = "Global (phase 3 SHINE, NCT01776840)",
    notes = paste(
      "Fitted in R (version 3.4.1 or higher) to the 259 patients of the",
      "SHINE ibrutinib arm excluding placebo (Results 3.3, Table S2,",
      "p = 0.0281 for AUCtau,ss) after an initial 519-patient regression",
      "including placebo confirmed higher incidence versus placebo. No",
      "tested prognostic covariate from Table 1 (age, sex, race/ethnicity,",
      "ECOG, renal function, hepatic function, concomitant CYP3A inhibitor)",
      "was statistically significant at p < 0.05 (Table S4)."
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Univariate logistic regression for treatment-emergent atrial
    # fibrillation (any grade) on ibrutinib AUCtau,ss within the ibrutinib
    # arm (Olsson Gisleskog 2025 Results 3.3, Figure 3A, Table 4):
    #   logit(P) = logit_ref + cov_auc_ibru_logit * AUC_IBRU
    #
    # BACK-SOLVED PARAMETERS: Supporting Information Table S2 (which prints
    # the logistic regression coefficients directly) is not included in the
    # open-access package. The intercept and slope below are back-solved by
    # ordinary least squares on logit(p) across the three AUCtau,ss
    # percentiles tabulated in main-text Table 4:
    #   AUC = 235 h*ng/mL -> 10.6%
    #   AUC = 349 h*ng/mL -> 11.9%
    #   AUC = 579 h*ng/mL -> 15.1%
    # Three points on a two-parameter line leave one degree of freedom; the
    # recovery reproduces all three printed incidences identically to 0.1
    # percentage points (predicted 10.58%, 11.93%, 15.09%; max abs diff
    # 0.027 pp). Not wrapped in fixed() because both coefficients were
    # estimated in the source regression. Replace with the printed values if
    # Table S2 becomes available (author query recorded).
    # -----------------------------------------------------------------------
    logit_ref        <- -2.411606    ; label("Logit of atrial fibrillation probability at AUC_IBRU = 0 h*ng/mL (unitless)")                                  # back-solved from Olsson Gisleskog 2025 Table 4 (10.6%, 11.9%, 15.1% at 235, 349, 579 h*ng/mL; Table S2 not in OA package)
    cov_auc_ibru_logit <-  0.001181289 ; label("Change in log-odds of atrial fibrillation per 1 h*ng/mL increase in ibrutinib AUCtau,ss (1/(h*ng/mL))")       # back-solved from Olsson Gisleskog 2025 Table 4 (Results 3.3 p = 0.0281; Table S2 not in OA package)

    # The source likelihood is Bernoulli with no residual error and no
    # random effects. This tiny fixed additive SD only gives rxode2 an error
    # model to attach to the deterministic event probability.
    addSd_prob_atrial_fibrillation <- fixed(0.001) ; label("Placeholder additive residual SD on the typical-value atrial fibrillation probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor on uncentred ibrutinib steady-state 24 h AUC (h*ng/mL).
    logit_atrial_fibrillation <- logit_ref + cov_auc_ibru_logit * AUC_IBRU
    prob_atrial_fibrillation  <- expit(logit_atrial_fibrillation)

    # Deterministic probability of treatment-emergent atrial fibrillation
    # (any grade). Downstream callers can sample binary outcomes via
    # rbinom(n, 1, prob_atrial_fibrillation) on the rxSolve output.
    prob_atrial_fibrillation ~ add(addSd_prob_atrial_fibrillation)
  })
}
