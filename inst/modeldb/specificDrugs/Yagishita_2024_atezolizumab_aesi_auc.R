Yagishita_2024_atezolizumab_aesi_auc <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for ANY-GRADE",
    "ADVERSE EVENTS OF SPECIAL INTEREST (AESI) versus Cycle-1 AUC",
    "(AUC_ATEZO, ug*day/mL) in Japanese patients with previously treated",
    "unresectable advanced or recurrent non-small cell lung cancer",
    "receiving atezolizumab 1200 mg IV every 3 weeks in routine practice",
    "(Yagishita 2024, J-TAIL pharmacokinetic substudy, n = 175, Figure",
    "3D). The probability is expit(-2.963 + 0.3009 * (AUC_ATEZO /",
    "1000)). THE EXPOSURE TERM IS NOT STATISTICALLY SIGNIFICANT (P =",
    "0.3284); the shallow relationship is the paper's result, not a",
    "transcription gap. Yagishita 2024 prints no coefficients: both were",
    "recovered from the plotted fitted curve. There is no PK layer and no",
    "ODE; the exposure metric is supplied as a data column, in the source",
    "an empirical-Bayes prediction from the Stroh 2017 atezolizumab popPK",
    "model (packaged as the fixed intravenous layer of",
    "Chan_2025_atezolizumab). One of three companion models in the",
    "Yagishita_2024_atezolizumab_* family."
  )
  reference <- paste(
    "Yagishita S, Goto Y, Nishio M, Akamatsu H, Hayashi H, Miura S,",
    "Tamada K, Kagamu H, Hamada A, Ohuchi M, Gemma A, Yoshino I, Misumi T,",
    "Hata A, Hara S, Kijima T, Masaki F, Iwasawa S, Nakagawa S, Tatsuno M,",
    "Mitsudomi T.",
    "Real-World Pharmacokinetics, Effectiveness, and Safety of",
    "Atezolizumab in Patients With Unresectable Advanced or Recurrent",
    "NSCLC: An Exploratory Study of J-TAIL. JTO Clin Res Rep.",
    "2024;5(7):100683. doi:10.1016/j.jtocrr.2024.100683.",
    "Coefficients recovered from Figure 3D."
  )
  vignette <- "Yagishita_2024_atezolizumab_jtail"
  units <- list(
    time = "n/a (static Cycle-1 landmark regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_ATEZO data column)",
    concentration = "prob_aesi (probability of an any-grade adverse event of special interest, 0-1)"
  )

  covariateData <- list(
    AUC_ATEZO = list(
      description = "Model-predicted Cycle-1 atezolizumab AUC from day 0 to day 21",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL atezolizumab, Cycle-1 AUC over the first 21-day dosing",
        "interval after a single 1200 mg IV infusion. Empirical-Bayes",
        "prediction from the Stroh 2017 phase I popPK model applied",
        "without re-estimation (NONMEM MAXEVAL = 0; packaged as the fixed",
        "intravenous layer of modellib('Chan_2025_atezolizumab')), with",
        "the individual profiles simulated in RxODE (Yagishita 2024",
        "Methods, 'PopPK Model Simulations'). The source measured plasma",
        "rather than serum, but the exposure is a model prediction from",
        "the serum-fitted Stroh model, the same quantity AUC_ATEZO",
        "carries elsewhere. Enters LINEARLY and UNCENTRED; the model()",
        "block divides by 1000 so the slope is per 1000 ug*day/mL.",
        "Distribution (Supplementary Table 5, N = 175): mean 3330 (SD",
        "722), median 3310 (range 1960-5540), geometric mean 3260",
        "(geometric CV 21.7 percent); quartile limits 1960, 2765, 3310,",
        "3820, 5540 ug*day/mL (Figure 3D)."
      ),
      source_name = "AUC Cycle 1"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 175,
    n_studies = 1,
    age_range = "41-90 years (median 71)",
    weight_range = "IQR 49.4-66.0 kg (median 58.6)",
    sex_female_pct = 33.7,
    race_ethnicity = "Japanese (100 percent)",
    disease_state = "Unresectable advanced or recurrent non-small cell lung cancer previously treated with systemic therapy (77.1 percent non-squamous)",
    dose_range = "Atezolizumab 1200 mg IV every 3 weeks (monotherapy)",
    regions = "Japan (73 institutions)",
    notes = paste(
      "Pharmacokinetic ancillary study of J-TAIL (UMIN000035567), a",
      "prospective observational study of atezolizumab monotherapy (1039",
      "patients, August 2018 - October 2019); 262 consented, 175 were",
      "evaluable (Supplementary Figure 1). Baseline (Yagishita 2024",
      "Table 1): ECOG PS >= 2 in 6.3 percent, treatment line >= 3 in 55.4",
      "percent, median albumin 3.9 g/dL. Any-grade AESI in 22 of 175",
      "patients (Figure 3C; Supplementary Table 6)."
    )
  )

  ini({
    # ==================================================================
    # Source: Figure 3D of Yagishita 2024, the black 'Logistic Fit' curve
    # of a logistic regression with Cycle-1 AUC as the only predictor. No
    # coefficient table exists in the paper or its supplement, so both
    # coefficients were recovered from the drawing.
    #
    # The publisher's high-resolution Figure 3 (3417 x 1972 px) was
    # traced column by column: 615 curve points over the plotted AUC
    # range 1979-5516 ug*day/mL, axes calibrated from the tick marks
    # (2000-7000 ug*day/mL; probability 0-1). A logistic fit in
    # probability space gave residual SD 0.0007. Curve end points:
    # AUC_ATEZO = 1979 -> probability 0.085; AUC_ATEZO = 5516 ->
    # probability 0.214.
    #
    # The logit is LINEAR in the untransformed AUC: a logit linear in
    # log(AUC) fits the same trace with a residual SD 7 times larger. The
    # intercept is the logit at AUC_ATEZO = 0, outside the observed
    # range; only differences in the linear predictor across 1960-5540
    # ug*day/mL are supported by the source.
    #
    # Checks against independent printed numbers (vignette): over a
    # cohort with the Supplementary Table 5 AUC distribution, the mean
    # predicted probability is 0.125 against 22/175 = 0.126 observed (the
    # maximum-likelihood score identity), and the Wald P implied by the
    # Fisher information is about 0.32 against the printed 0.3284.
    # ==================================================================
    logit_ref <- -2.963; label("Logit of the probability of an any-grade adverse event of special interest at AUC_ATEZO = 0 ug*day/mL (unitless)")  # digitised from Figure 3D (pixel trace of the fitted curve; see comment block above)
    cov_auc_atezo_logit <- 0.3009; label("Log-odds of an any-grade adverse event of special interest per 1000 ug*day/mL increase in Cycle-1 AUC (unitless)")  # digitised from Figure 3D; printed P = 0.3284 (not significant)

    # No between-subject variability and no residual error: the source is
    # a Bernoulli-likelihood logistic regression. The placeholder additive
    # term exists only because rxode2 requires an observation declaration;
    # see the vignette Assumptions and deviations.
    addSd_prob_aesi <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in AUC. The divisor 1000
    # converts the ug*day/mL data column into the per-1000 unit of the
    # slope.
    logit_aesi <- logit_ref + cov_auc_atezo_logit * (AUC_ATEZO / 1000)

    prob_aesi <- expit(logit_aesi)

    # Deterministic probability of the event. Downstream callers can
    # sample binary outcomes with rbinom(n, 1, prob_aesi) on the rxSolve
    # output.
    prob_aesi ~ add(addSd_prob_aesi)
  })
}
