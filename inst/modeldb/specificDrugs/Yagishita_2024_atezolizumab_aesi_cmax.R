Yagishita_2024_atezolizumab_aesi_cmax <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for ANY-GRADE",
    "ADVERSE EVENTS OF SPECIAL INTEREST (AESI) versus Cycle-1 Cmax",
    "(CMAX, ug/mL) in Japanese patients with previously treated",
    "unresectable advanced or recurrent non-small cell lung cancer",
    "receiving atezolizumab 1200 mg IV every 3 weeks in routine practice",
    "(Yagishita 2024, J-TAIL pharmacokinetic substudy, n = 175, Figure",
    "3B). The probability is expit(-5.216 + 0.7466 * (CMAX / 100)); the",
    "exposure term is statistically significant (P = 0.0260). Yagishita",
    "2024 prints no coefficients: both were recovered from the plotted",
    "fitted curve. There is no PK layer and no ODE; the exposure metric",
    "is supplied as a data column, in the source an empirical-Bayes",
    "prediction from the Stroh 2017 atezolizumab popPK model (packaged as",
    "the fixed intravenous layer of Chan_2025_atezolizumab). One of three",
    "companion models in the Yagishita_2024_atezolizumab_* family."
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
    "Coefficients recovered from Figure 3B."
  )
  vignette <- "Yagishita_2024_atezolizumab_jtail"
  units <- list(
    time = "n/a (static Cycle-1 landmark regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX data column)",
    concentration = "prob_aesi (probability of an any-grade adverse event of special interest, 0-1)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted Cycle-1 maximum plasma atezolizumab concentration",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL atezolizumab, SINGLE-DOSE (Cycle-1) Cmax after the first",
        "1200 mg IV infusion. Empirical-Bayes prediction from the Stroh",
        "2017 phase I popPK model applied without re-estimation (NONMEM",
        "MAXEVAL = 0; packaged as the fixed intravenous layer of",
        "modellib('Chan_2025_atezolizumab')), with the individual",
        "profiles simulated in RxODE (Yagishita 2024 Methods, 'PopPK",
        "Model Simulations'). Enters LINEARLY and UNCENTRED; the model()",
        "block divides by 100 so the slope is per 100 ug/mL.",
        "Distribution (Supplementary Table 5, N = 175): mean 427 (SD",
        "64.8) ug/mL, median 411 (range 313-641), geometric mean 422",
        "(geometric CV 14.8 percent); quartile limits 313.19, 377.15,",
        "410.52, 472.89, 641.46 ug/mL (Figure 3B)."
      ),
      source_name = "Cmax Cycle 1"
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
      "patients (Figure 3A; Supplementary Table 6); AESIs were the",
      "investigator-reported immune-related events in a prespecified",
      "list (Methods, 'End Points')."
    )
  )

  ini({
    # ==================================================================
    # Source: Figure 3B of Yagishita 2024, the black 'Logistic Fit' curve
    # of a logistic regression with Cycle-1 Cmax as the only predictor.
    # No coefficient table exists in the paper or its supplement, so both
    # coefficients were recovered from the drawing.
    #
    # The publisher's high-resolution Figure 3 (3417 x 1972 px) was
    # traced column by column: 561 curve points over the plotted Cmax
    # range 314-640 ug/mL, axes calibrated from the tick marks (300-800
    # ug/mL; probability 0-1). A logistic fit in probability space gave
    # residual SD 0.0007. Curve end points: CMAX = 314.4 ug/mL ->
    # probability 0.053; CMAX = 639.9 ug/mL -> probability 0.392.
    #
    # The logit is LINEAR in the untransformed Cmax: a logit linear in
    # log(Cmax) fits the same trace with a residual SD 11 times larger.
    # The intercept is the logit at CMAX = 0, outside the observed range;
    # only differences in the linear predictor across 313-641 ug/mL are
    # supported by the source.
    #
    # Checks against independent printed numbers (vignette): over a
    # cohort with the Supplementary Table 5 Cmax distribution, the mean
    # predicted probability is 0.125 against 22/175 = 0.126 observed (the
    # maximum-likelihood score identity), and the Wald P implied by the
    # Fisher information is about 0.036 against the printed 0.0260.
    # ==================================================================
    logit_ref <- -5.216; label("Logit of the probability of an any-grade adverse event of special interest at CMAX = 0 ug/mL (unitless)")  # digitised from Figure 3B (pixel trace of the fitted curve; see comment block above)
    cov_cmax_logit <- 0.7466; label("Log-odds of an any-grade adverse event of special interest per 100 ug/mL increase in Cycle-1 Cmax (unitless)")  # digitised from Figure 3B; printed P = 0.0260

    # No between-subject variability and no residual error: the source is
    # a Bernoulli-likelihood logistic regression. The placeholder additive
    # term exists only because rxode2 requires an observation declaration;
    # see the vignette Assumptions and deviations.
    addSd_prob_aesi <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in Cmax. The divisor 100
    # converts the ug/mL data column into the per-100 unit of the slope.
    logit_aesi <- logit_ref + cov_cmax_logit * (CMAX / 100)

    prob_aesi <- expit(logit_aesi)

    # Deterministic probability of the event. Downstream callers can
    # sample binary outcomes with rbinom(n, 1, prob_aesi) on the rxSolve
    # output.
    prob_aesi ~ add(addSd_prob_aesi)
  })
}
