Lyauk_2021_degarelix_qol_oc <- function() {
  description <- paste(
    "Ordered-categorical proportional-odds model of the quality-of-life score",
    "of the International Prostate Symptom Score questionnaire (IPSS question",
    "8, 0-6, 7 grades) in men with moderate-to-severe lower urinary tract",
    "symptoms secondary to benign prostatic hyperplasia in a",
    "placebo-controlled trial of single-dose subcutaneous degarelix (Lyauk",
    "2021, model QoL-A). The cumulative logits carry an exponential placebo",
    "effect (maximum pmax, half-life Tprog) and an additive random effect on",
    "the baseline logit; no degarelix effect was significant, so the model",
    "applies to every arm."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Results equation for model QoL-A.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "ipssqol (ordinal endpoint; simulated category k is QoL score k - 1)"
  )

  paper_specific_parameters <- c("lthalf_placebo")

  population <- list(
    species = "human",
    n_subjects = 403L,
    n_studies = 1L,
    n_observations = 3119L,
    age_range = "50-87 years (median 65-66 by arm)",
    weight_range = "54.1-183.8 kg (median 84-87 by arm)",
    sex_female_pct = 0,
    disease_state = "Moderate-to-severe lower urinary tract symptoms secondary to benign prostatic hyperplasia (IPSS >= 13 and IPSS quality-of-life score >= 3 at screening)",
    dose_range = "Single subcutaneous injection of placebo or degarelix 10, 20 or 30 mg (40 mg/mL); followed 182 days",
    regions = "Not reported in this paper",
    notes = "Ferring phase II trial CS36 (NCT00947882): placebo n = 98, 10 mg n = 101, 20 mg n = 99, 30 mg n = 105. The QoL score (IPSS question 8, 0-6) was recorded at baseline and days 14, 30, 61, 91, 121, 152 and 182. Demographics are from Lyauk 2020 (AAPS J 22:115, Table I), which analysed the same data set."
  )

  ini({
    # Lyauk 2021 models logit P(Y >= X) = B1 + ... + BX + Pmax * (1 -
    # exp(-ln2 / Tprog * Time)) + eta. The library convention is logit
    # P(Y <= m), so the thresholds are stored sign-flipped: logit P(Y <= 0) =
    # -B1 and each increment is -B(m+1).
    logite0 <- -10.4
    label("Cumulative logit of P(QoL <= 0) at baseline; B1 (unitless)") # Table II QoL-A 'B1' = 10.4 (RSE 4.1%)
    logitstep1 <- 3.42
    label("Increment from logit P(QoL <= 0) to logit P(QoL <= 1); B2 (unitless)") # Table II QoL-A 'B2' = -3.42 (RSE 8.9%)
    logitstep2 <- 2.73
    label("Increment from logit P(QoL <= 1) to logit P(QoL <= 2); B3 (unitless)") # Table II QoL-A 'B3' = -2.73 (RSE 5.7%)
    logitstep3 <- 2.93
    label("Increment from logit P(QoL <= 2) to logit P(QoL <= 3); B4 (unitless)") # Table II QoL-A 'B4' = -2.93 (RSE 5.0%)
    logitstep4 <- 2.49
    label("Increment from logit P(QoL <= 3) to logit P(QoL <= 4); B5 (unitless)") # Table II QoL-A 'B5' = -2.49 (RSE 5.9%)
    logitstep5 <- 3.03
    label("Increment from logit P(QoL <= 4) to logit P(QoL <= 5); B6 (unitless)") # Table II QoL-A 'B6' = -3.03 (RSE 8.3%)
    pmax <- -2.95
    label("Maximal placebo shift of logit P(QoL >= X) (unitless)") # Table II QoL-A 'Asymptote' = -2.95 (RSE 5.4%)
    lthalf_placebo <- log(15)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table II QoL-A 'Progression half-life' = 15 (RSE 9.9%)

    etalogite0 ~ 8.219689 # Table II QoL-A IIV 'Baseline' = 286.7% (SD on the logit scale) -> 2.867^2
  })

  model({
    thalf_placebo <- exp(lthalf_placebo)
    pl <- pmax * (1 - exp(-log(2) / thalf_placebo * t))

    # logit P(Y <= m) = -(logit P(Y >= m + 1)): the paper's fixed effects
    # enter the >= logit with a plus sign, so they are subtracted here. The
    # eta is symmetric about zero, so its sign is immaterial; it is added to
    # keep logite0 + etalogite0 mu-referenced.
    lp <- logite0 + etalogite0 - pl
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    pcum4 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4)
    pcum5 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5)
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- pcum4 - pcum3
    p5 <- pcum5 - pcum4

    # rxode2 ordinal endpoint: categories 1-7 carry p0-p5 and 1 - sum(p0..p5),
    # so simulated category k is QoL score k - 1.
    ipssqol ~ c(p0, p1, p2, p3, p4, p5)
  })
}
