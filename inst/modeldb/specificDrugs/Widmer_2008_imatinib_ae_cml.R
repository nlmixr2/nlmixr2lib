Widmer_2008_imatinib_ae_cml <- function() {
  description <- paste(
    "Ordered-logistic (proportional-odds) exposure-toxicity model for the",
    "number of side effects reported at a routine visit (score 0, 1, 2 or",
    "3 or more) in adults with chronic myeloid leukaemia (CML) on",
    "long-term imatinib (Widmer 2008, 20 patients, 44 samples with an",
    "unbound exposure estimate). The cumulative logits are linear in log2",
    "of the steady-state unbound imatinib AUC over the dosing interval",
    "(AUCu = dose / CLu from the companion population PK model with",
    "alpha1-acid glycoprotein binding); odds ratio 6.1 for a higher score",
    "per doubling of AUCu. No PK layer and no ODE: AUCu is a data column.",
    "No random effect and no residual error were estimated (per-sample",
    "ordered logistic regression). The three cutpoints are not printed in",
    "the paper; they were read from the fitted curves of Widmer 2008",
    "Figure 1 (upper right panel) with the slope held at the printed odds",
    "ratio. One of five concentration-effect models in the",
    "Widmer_2008_imatinib_* family."
  )
  reference <- paste(
    "Widmer N, Decosterd LA, Leyvraz S, Duchosal MA, Rosselet A,",
    "Debiec-Rychter M, Csajka C, Biollaz J, Buclin T. Relationship of",
    "imatinib-free plasma levels and target genotype with efficacy and",
    "tolerability. Br J Cancer. 2008;98(10):1633-1640.",
    "doi:10.1038/sj.bjc.6604355. Individual unbound clearances come from the",
    "alpha1-acid glycoprotein version of the companion population PK model:",
    "Widmer N, et al. Br J Clin Pharmacol. 2006;62(1):97-112."
  )
  vignette <- "Widmer_2008_imatinib_exposure_response"
  units <- list(
    time = "n/a (static per-sample concentration-effect regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IMATINIB_UNBOUND covariate column)",
    concentration = "ae_count (ordinal side-effect score; rxode2 category k is score k - 1, category 4 is 3 or more side effects); p0-p3 are the per-score probabilities"
  )

  covariateData <- list(
    AUC_IMATINIB_UNBOUND = list(
      description = "Steady-state unbound imatinib AUC over the dosing interval at the time of the sample, dose / CLu from individual post hoc Bayesian estimates",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Widmer 2008 Methods ('Assessment of imatinib exposure'): AUC defined as Dose/CL over the dosing interval, CL being the individual post hoc estimate; free parameters estimated with the AGP-binding PK model of Widmer 2006. Enters as log2(AUC_IMATINIB_UNBOUND / 500): the odds ratio is per doubling (Table 2 footnote, 'PK parameters expressed as log2 values') and 500 ug*h/L is the centring value chosen by the maintainers. Figure 1 upper panels span roughly 75-600 ug*h/L for the CML samples.",
      source_name = "AUCu"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 44L,
    age_range = "27-71 years (per-sample range; median 48 years)",
    sex_female_pct = 55,
    disease_state = "Chronic myeloid leukaemia on long-term imatinib, followed at routine visits; no BCR-ABL kinase-domain mutation was detected in this cohort.",
    dose_range = "Imatinib 150-800 mg daily (per-sample median 400 mg).",
    regions = "Switzerland (Lausanne University Hospital, observational cohort).",
    agp_range = "Plasma alpha1-acid glycoprotein 0.4-3.0 g/L (per-sample median 0.7 g/L).",
    notes = "Widmer 2008 Table 1: 20 CML patients (9 men, 11 women) contributing 53 samples, of which 44 had an unbound-exposure estimate (Table 2 'Free exposure' n). Side-effect score at the sampling visit counted the number of distinct side effects (0, 1, 2, 3 or more), since NCI-CTC grading was not systematically available; Table 1 per-sample counts 19 / 15 / 10 / 9 over the 53 samples."
  )

  paper_specific_compartments <- c("ae_count")

  ini({
    # Widmer 2008 fitted P(score >= k) = expit(alpha_k + beta * log2(AUCu)),
    # k = 1..3 (four-level ordered logistic regression, Stata ologit).
    # Library convention: logit P(score <= m) = logite0 + logitstep1 + ...
    # - beta * log2(AUCu / 500), so logite0 = -logit P(score >= 1) at
    # AUCu = 500 ug*h/L and logitstep<m> = alpha_m - alpha_(m+1).
    #
    # The cutpoints are NOT printed. They were read from the vector paths
    # of the three fitted curves in Figure 1 (upper right panel, CML; the
    # page is vector art, so the curve vertices are exact). Read with a
    # free slope, every curve gives 1.822 logit per doubling (OR 6.19),
    # the same for all three, as a proportional-odds model requires; the
    # printed OR 6.1 corresponds to 1.808. With the slope held at the
    # printed value the curves give logit P(score >= 1, 2, 3) at
    # AUCu = 500 of 1.738, 0.352 and -0.995 (spread of each curve about
    # its fitted line 0.01 logit).
    logit_ref <- -1.738
    label("Cumulative logit of P(side-effect score = 0) at AUCu = 500 ug*h/L (unitless)") # Figure 1 upper right (CML), curve P(score >= 1): logit 1.738 at AUCu 500, sign-flipped; digitised, not printed
    logitstep1 <- 1.386
    label("Increment from the cumulative logit of P(score <= 0) to that of P(score <= 1) (unitless)") # Figure 1 upper right (CML), curves P(score >= 1) and P(score >= 2): 1.738 - 0.352; digitised, not printed
    logitstep2 <- 1.346
    label("Increment from the cumulative logit of P(score <= 1) to that of P(score <= 2) (unitless)") # Figure 1 upper right (CML), curves P(score >= 2) and P(score >= 3): 0.352 - (-0.995); digitised, not printed
    cov_auc_imatinib_unbound_ae_count <- log(6.1)
    label("Log odds ratio for a higher side-effect score per doubling of the unbound AUC (unitless)") # Table 2, Free exposure, All CML, 'Toxicity vs AUCu' OR 6.1 (+-4.5), P = 0.013
  })

  model({
    # Log2 exposure centred at 500 ug*h/L; the odds ratio is per doubling.
    lauc <- log2(AUC_IMATINIB_UNBOUND / 500)
    drug <- cov_auc_imatinib_unbound_ae_count * lauc

    # Cumulative probabilities P(score <= m).
    cum0 <- expit(logit_ref - drug)
    cum1 <- expit(logit_ref + logitstep1 - drug)
    cum2 <- expit(logit_ref + logitstep1 + logitstep2 - drug)

    # Per-score probabilities: no, one, two, three or more side effects.
    p0 <- cum0
    p1 <- cum1 - cum0
    p2 <- cum2 - cum1
    p3 <- 1 - cum2

    # rxode2 ordinal endpoint: simulated category k is score k - 1; the
    # unlisted fourth category (probability p3) is 3 or more side effects.
    ae_count ~ c(p0, p1, p2)
  })
}
