Yin_2021_pexidartinib_orr <- function() {
  description <- paste(
    "Bayesian proportional-odds exposure-efficacy model for the Week 25",
    "RECIST 1.1 response (nonresponse, partial response or complete",
    "response, by blinded independent central review) of adults with",
    "tenosynovial giant cell tumor (TGCT) in the ENLIVEN study given",
    "pexidartinib or placebo (Yin 2021, n = 120). The linear predictor is a",
    "sigmoid Emax function of the daily average pexidartinib AUC",
    "(AUC_PEXIDARTINIB, ng*h/mL; Emax 5.85, EC50 66,900 ng*h/mL, Hill",
    "coefficient 0.65) plus a small-joint effect of 0.85 on the log odds; a",
    "higher predictor raises the probability of a better response. Two",
    "cutpoints give the probability of a partial or complete response",
    "(prob_orr_central) and of a complete response (prob_cr_central).",
    "Posterior medians of Supplementary Table S3. There is no PK layer:",
    "exposure is supplied as data and was derived in the source from the",
    "companion population PK model packaged as Yin_2020_pexidartinib.",
    "Companion of the longitudinal tumor-size model Yin_2021_pexidartinib and",
    "the time-to-ALT-elevation model Yin_2021_pexidartinib_alt."
  )
  reference <- paste(
    "Yin O, Zahir H, French J, Polhamus D, Wang X, van de Sande M, Tap WD,",
    "Gelderblom H, Wagner AJ, Healey JH, Greenberg J, Shuster D, Stacchiotti",
    "S. Exposure-response analysis of efficacy and safety for pexidartinib",
    "in patients with tenosynovial giant cell tumor. CPT Pharmacometrics",
    "Syst Pharmacol. 2021;10(11):1422-1432. doi:10.1002/psp4.12712.",
    "Final model from Supplementary Table S3.",
    sep = " "
  )
  vignette <- "Yin_2021_pexidartinib"
  units <- list(
    time = "n/a (static landmark exposure-response model; response assessed at Week 25)",
    dosing = "n/a (no dose events; exposure enters as the AUC_PEXIDARTINIB covariate column)",
    concentration = "prob_orr_central, prob_cr_central (probability of a partial-or-complete response and of a complete response by independent central review, 0-1)"
  )

  covariateData <- list(
    AUC_PEXIDARTINIB = list(
      description = "Daily average pexidartinib plasma AUC from the start of treatment to the Week 25 response assessment",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "24 h times the running average plasma concentration Cavg; the",
        "Figure 3 x-axis is Cavg in ng/mL, which the Table S3 EC50 of 66,900",
        "reproduces only on this 24 h scale. Enters the sigmoid Emax term",
        "uncentred; 0 for placebo. Yin 2021 Results report Cavg percentiles",
        "of 3.8, 4.7 and 6 mg/L (25th, 50th, 75th) for pexidartinib-treated",
        "patients, i.e. AUC_PEXIDARTINIB of about 91,000, 113,000 and 144,000",
        "ng*h/mL. Derived in the source from empirical Bayes estimates of the",
        "population PK model packaged as Yin_2020_pexidartinib, accounting for",
        "dose interruptions and reductions."
      ),
      source_name = "AUCavg (AUCdavg)"
    ),
    JOINT_SMALL = list(
      description = "Small-joint TGCT involvement indicator, 1 = tumor located in a small joint, 0 = large joint (reference category)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (large joint)",
      notes = paste(
        "Table S3 labels the effect 'Joint size (large vs small)' = 0.85 and",
        "the Results call it the log OR of large vs small, but state that",
        "small-joint disease has the higher probability of response; Figure",
        "3a puts the small-joint curve above the large-joint curve and is",
        "reproduced only with +0.85 on the small-joint linear predictor and",
        "the large joint as reference. ENLIVEN pexidartinib arm: 36% small",
        "joints (Table S1)."
      ),
      source_name = "Joint size"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 1L,
    age_range = "adults; ENLIVEN pexidartinib arm mean 44.5 (SD 13.7) years, placebo arm 40.9 (SD 13.7) years (Table S1)",
    weight_range = "ENLIVEN pexidartinib arm mean 82.2 (SD 23.2) kg (Table S1)",
    sex_female_pct = NA_real_,
    disease_state = "Symptomatic tenosynovial giant cell tumor for which surgical resection would be associated with potentially worsening functional limitation or severe morbidity (ENLIVEN, PLX108-10).",
    dose_range = "Pexidartinib 1000 mg/day for 2 weeks then 800 mg/day (randomized phase, 24 weeks), or placebo; patients who received pexidartinib in the randomized or long-term extension phase, and placebo patients who did not cross over, were included.",
    regions = "International (ENLIVEN, multiregional Phase 3).",
    notes = "120 intent-to-treat ENLIVEN patients with response data (91 pexidartinib, 29 placebo); 7 pexidartinib patients were excluded from PK modelling because of an incorrect dosing history (Yin 2021 Results). Observed ORR by Cavg tertile was 21%, 50% and 29%, against 0% on placebo. Response at Week 25 by RECIST 1.1 per blinded independent central review; nonevaluable patients were classed as nonresponders. A parallel analysis of tumor-volume-score (TVS) response was reported only qualitatively."
  )

  ini({
    # Yin 2021 Equation (1) and Supplementary Table S3 (posterior medians).
    # Response is ordered Y = 0 (nonresponse), 1 (PR), 2 (CR). The cutpoints
    # alpha_1 = 4.54 and alpha_2 = 5.65 are the cumulative logits of
    # P(Y <= 0) and P(Y <= 1) at zero linear predictor; the library stores
    # the first and the increment between them. The linear predictor enters
    # with a minus sign (Stan's ordered-logistic convention): the printed
    # '+ Emax' form would make exposure lower the response probability,
    # against the Results text, Figure 3 and Table 2.
    logite0 <- 4.54; label("Cumulative logit of nonresponse, P(Y <= 0), at zero linear predictor, alpha_1 (unitless)") # Table S3 alpha_1 = 4.54 (90% CrI 2.57, 8.92)
    logitstep1 <- 1.11; label("Increment from the cumulative logit of P(Y <= 0) to that of P(Y <= 1), alpha_2 - alpha_1 (unitless)") # Table S3 alpha_2 = 5.65 (90% CrI 3.63, 9.99), differenced: 5.65 - 4.54
    emax <- 5.85; label("Maximal pexidartinib effect on the log odds of a better response, Emax (unitless)") # Table S3 Emax = 5.85 (90% CrI 2.57, 11.11)
    lec50 <- log(66900); label("Daily average pexidartinib AUC giving half of Emax, EC50 (ng*h/mL)") # Table S3 EC50 = 66,900.00 (90% CrI 4760, 911000)
    hill <- 0.65; label("Hill coefficient of the pexidartinib Emax term, gamma (unitless)") # Table S3 gamma = 0.65 (90% CrI 0.04, 4.95)
    cov_joint_small_orr <- 0.85; label("Log odds ratio of a better response for small-joint versus large-joint disease (unitless)") # Table S3 'Joint size (large vs small)' = 0.85 (90% CrI 0.04, 1.65); applied to the small joint, see covariateData

    # The source likelihood is ordered categorical with no residual error;
    # these placeholders only let the nlmixr2 observation machinery accept
    # the probability outputs. Not from the source.
    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on the partial-or-complete response probability; the source likelihood is ordered categorical, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_cr_central <- fixed(0.001); label("Placeholder additive residual SD on the complete response probability; the source likelihood is ordered categorical, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    ec50 <- exp(lec50)
    drug_effect <- emax * AUC_PEXIDARTINIB^hill / (ec50^hill + AUC_PEXIDARTINIB^hill)
    lp_orr <- drug_effect + cov_joint_small_orr * JOINT_SMALL

    # Cumulative probabilities of nonresponse and of no better than PR.
    pcum0 <- expit(logite0 - lp_orr)
    pcum1 <- expit(logite0 + logitstep1 - lp_orr)

    prob_orr_central <- 1 - pcum0
    prob_cr_central <- 1 - pcum1

    prob_orr_central ~ add(addSd_prob_orr_central)
    prob_cr_central ~ add(addSd_prob_cr_central)
  })
}
