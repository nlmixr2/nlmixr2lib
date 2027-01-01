OlssonGisleskog_2025_ibrutinib_hemorrhage <- function() {
  description <- paste(
    "Static binomial logistic-regression exposure-safety model for the",
    "incidence of treatment-emergent any hemorrhage (all grades) in",
    "patients aged 65 years and older with previously untreated mantle cell",
    "lymphoma receiving oral ibrutinib 560 mg once daily (dose reductions to",
    "420 or 280 mg permitted) combined with bendamustine and rituximab in",
    "the phase 3 SHINE study (Olsson Gisleskog 2025; N = 259 patients in the",
    "ibrutinib arm excluding placebo; p = 0.00548 for AUCtau,ss; concomitant",
    "CYP3A inhibitor retained as an additive prognostic covariate with no",
    "significant exposure-comedication interaction). The event probability",
    "is expit(logit_ref + cov_auc_ibru_logit * AUC_IBRU +",
    "cov_conmed_cyp3a4_inh_logit * CONMED_CYP3A4_INH), where AUC_IBRU is the",
    "individual steady-state 24 h ibrutinib AUC (AUCtau,ss, h*ng/mL) derived",
    "from the companion population PK model OlssonGisleskog_2025_ibrutinib",
    "and CONMED_CYP3A4_INH indicates any concomitant CYP3A inhibitor (weak,",
    "moderate, or strong = 1; none = 0). Back-solved parameters: Supporting",
    "Information Table S6 (which tabulates the final multivariable logistic",
    "coefficients) is not included in the open-access package; logit_ref",
    "(-1.279295), cov_auc_ibru_logit (0.001161804), and",
    "cov_conmed_cyp3a4_inh_logit (0.6229168) were back-solved by logit",
    "inversion from the six predicted incidences tabulated in main-text",
    "Table 4 (26.8%, 29.4%, and 35.3% without CYP3A inhibitor; 40.5%, 43.8%,",
    "and 50.4% with any CYP3A inhibitor, at 235, 349, and 579 h*ng/mL),",
    "reproducing all six printed percentages identically to 0.1 percentage",
    "points (maximum discrepancy 0.046 percentage points; independent CYP3A",
    "logit offsets across the three AUC percentiles agree within 1% at",
    "0.6201, 0.6268, and 0.6219). Concomitant CYP3A inhibitor use increases",
    "hemorrhage risk independently of its 1.59-fold PK bioavailability",
    "effect (observed 47.8% vs 31.6%, RR 1.51 in the ibrutinib arm; 28.0%",
    "vs 9.8%, RR 2.86 in placebo). No PK layer, no ODE state, and no IIV;",
    "fixed placeholder additive residual SD (0.001) for rxode2.",
    sep = " "
  )
  reference <- paste(
    "Olsson Gisleskog P, Valenzuela B, Treijtel N, Deshpande S, Henninger T,",
    "Perez-Ruixo JJ. Population Pharmacokinetic and Exposure-Response Analyses",
    "of Ibrutinib Combined With Bendamustine and Rituximab in Patients With",
    "Mantle Cell Lymphoma. CPT Pharmacometrics Syst Pharmacol.",
    "2025;14(10):1562-1574. doi:10.1002/psp4.70061.",
    "Exposure-safety analysis: Results 3.3, Figure 3C, and Table 4",
    "(coefficients back-solved from Table 4; Table S6 not in OA package).",
    sep = " "
  )
  vignette <- "OlssonGisleskog_2025_ibrutinib"
  units <- list(
    time = "n/a (static landmark exposure-safety logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IBRU covariate column)",
    concentration = "prob_hemorrhage (probability of treatment-emergent any hemorrhage of all grades, 0-1; also logit_hemorrhage)"
  )

  covariateData <- list(
    AUC_IBRU = list(
      description = "Individual steady-state 24 h area under the plasma ibrutinib concentration-time curve (AUCtau,ss) up to the first hemorrhage event or end of the safety period",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data: this model has no PK layer. Computed in Olsson",
        "Gisleskog 2025 Methods 2.3 as average daily dose divided by",
        "individual apparent clearance CL/F from the companion population PK",
        "model OlssonGisleskog_2025_ibrutinib, weighting both dose and",
        "apparent CL for dose modifications (560/420/280 mg) and concomitant",
        "CYP3A inhibitor history up to the first hemorrhage event or end of",
        "the safety period (treatment duration plus 30 days). Enters the",
        "logit linearly and uncentred. Observed ibrutinib-arm exposure",
        "distribution (Results 3.1, Table 3, Table 4): mean (SD) 425 (267)",
        "h*ng/mL, range 57.7-1864 h*ng/mL, 25th / 50th / 75th percentiles",
        "235 / 349 / 579 h*ng/mL (Table 4; Table 3 prints quartile cutoffs",
        "234 / 349 / 581 h*ng/mL). Because the CYP3A-inhibitor PK effect",
        "(1.59-fold bioavailability increase) is already folded into AUC_IBRU,",
        "the CONMED_CYP3A4_INH term in this model represents the independent",
        "non-PK risk increment (Discussion para 8)."
      ),
      source_name = "AUCtau,ss"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A inhibitor coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A inhibitor)",
      notes = paste(
        "1 = patient coadministered any concomitant CYP3A inhibitor (weak,",
        "moderate, or strong pooled; Table 1 ibrutinib arm: 128 weak or",
        "moderate [49%] plus 52 strong [20%] = 180 [69%]); 0 = no",
        "concomitant CYP3A inhibitor (79 [31%]). Enters additively on the",
        "logit scale with no interaction with AUC_IBRU (Results 3.3:",
        "'There was no significant interaction between the effects of",
        "ibrutinib AUCtau,ss and of CYP3A inhibitor comedication').",
        "Discussion para 8 notes that this effect is beyond the 1.59-fold PK",
        "bioavailability increase already captured in AUC_IBRU, and is",
        "corroborated by the placebo arm (28.0% vs 9.8%, RR 2.86)."
      ),
      source_name = "CYP3A inhibitor comedication (Table 4: None vs Any)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 ibrutinib arm median 71 years (range 65-86). Screened as a",
        "safety prognostic factor for any hemorrhage (Table S3) and not",
        "retained (Table S5, p >= 0.05)."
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
        "safety prognostic factor for any hemorrhage and not retained",
        "(Table S5)."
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
        "prognostic factor for any hemorrhage and not retained (Table S5)."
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
        "factor for any hemorrhage and not retained (Table S5)."
      ),
      source_name = "Renal function"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 259L,
    n_studies = 1L,
    n_observations = "259 binary any-hemorrhage (all grades) records in the SHINE ibrutinib arm, one per patient (observed overall incidence 42.9% vs 21.5% on placebo; by CYP3A inhibitor in ibrutinib arm: 47.8% with any vs 31.6% with none, RR 1.51; Introduction para 4 and Results 3.3)",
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
    co_medication = paste(
      "Concomitant CYP3A inhibitor at any point in the ibrutinib arm:",
      "none 79 (31%), weak or moderate 128 (49%), strong 52 (20%) (Table 1)."
    ),
    notes = paste(
      "Fitted in R (version 3.4.1 or higher) to the 259 patients of the",
      "SHINE ibrutinib arm excluding placebo (Results 3.3, Table S2",
      "univariate p = 0.00548; Table S5/S6 multivariable covariate selection",
      "retaining concomitant CYP3A inhibitor use at p < 0.05; Figure 3C and",
      "Table 4). Major hemorrhage did not meet the screening threshold vs",
      "placebo and was not modelled."
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Multivariable logistic regression for treatment-emergent any hemorrhage
    # (all grades) on ibrutinib AUCtau,ss and concomitant CYP3A inhibitor use
    # within the ibrutinib arm (Olsson Gisleskog 2025 Results 3.3, Figure 3C,
    # Table 4):
    #   logit(P) = logit_ref + cov_auc_ibru_logit * AUC_IBRU +
    #              cov_conmed_cyp3a4_inh_logit * CONMED_CYP3A4_INH
    #
    # BACK-SOLVED PARAMETERS: Supporting Information Table S6 (which prints
    # the final logistic coefficients directly) is not included in the
    # open-access package. The three coefficients below are back-solved by
    # logit inversion across the six predicted incidences tabulated in
    # main-text Table 4:
    #   No CYP3A inhibitor:  AUC 235 -> 26.8%, 349 -> 29.4%, 579 -> 35.3%
    #   Any CYP3A inhibitor: AUC 235 -> 40.5%, 349 -> 43.8%, 579 -> 50.4%
    # The baseline intercept and AUC slope are fitted on logit(p) of the
    # no-inhibitor row, and the CYP3A inhibitor log-odds shift is the mean of
    # the three per-percentile logit differences (0.6201, 0.6268, 0.6219 --
    # agreeing to better than 1%, independently confirming no interaction).
    # All six Table 4 cells reproduce identically to 0.1 percentage points
    # (max abs diff 0.046 pp). Not wrapped in fixed() because all three
    # coefficients were estimated in the source regression. Replace with the
    # printed values if Table S6 becomes available (author query recorded).
    # -----------------------------------------------------------------------
    logit_ref                 <- -1.279295    ; label("Logit of any-hemorrhage probability at AUC_IBRU = 0 h*ng/mL with no CYP3A inhibitor (unitless)")                   # back-solved from Olsson Gisleskog 2025 Table 4 (26.8%, 29.4%, 35.3% at 235, 349, 579 h*ng/mL; Table S6 not in OA package)
    cov_auc_ibru_logit          <-  0.001161804 ; label("Change in log-odds of any hemorrhage per 1 h*ng/mL increase in ibrutinib AUCtau,ss (1/(h*ng/mL))")                # back-solved from Olsson Gisleskog 2025 Table 4 (Results 3.3 p = 0.00548; Table S6 not in OA package)
    cov_conmed_cyp3a4_inh_logit <-  0.6229168   ; label("Log-odds shift for any hemorrhage with any concomitant CYP3A inhibitor vs none (unitless)")                       # back-solved from Olsson Gisleskog 2025 Table 4 (mean logit shift across 235, 349, 579 h*ng/mL: 0.6201, 0.6268, 0.6219; Table S6 not in OA package)

    # The source likelihood is Bernoulli with no residual error and no
    # random effects. This tiny fixed additive SD only gives rxode2 an error
    # model to attach to the deterministic event probability.
    addSd_prob_hemorrhage <- fixed(0.001) ; label("Placeholder additive residual SD on the typical-value any-hemorrhage probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor on uncentred ibrutinib steady-state 24 h AUC (h*ng/mL)
    # and binary concomitant CYP3A inhibitor indicator (any vs none).
    logit_hemorrhage <- logit_ref +
      cov_auc_ibru_logit * AUC_IBRU +
      cov_conmed_cyp3a4_inh_logit * CONMED_CYP3A4_INH
    prob_hemorrhage <- expit(logit_hemorrhage)

    # Deterministic probability of treatment-emergent any hemorrhage (all
    # grades). Downstream callers can sample binary outcomes via
    # rbinom(n, 1, prob_hemorrhage) on the rxSolve output.
    prob_hemorrhage ~ add(addSd_prob_hemorrhage)
  })
}
