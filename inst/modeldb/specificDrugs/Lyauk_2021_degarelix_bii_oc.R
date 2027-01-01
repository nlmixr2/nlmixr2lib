Lyauk_2021_degarelix_bii_oc <- function() {
  description <- paste(
    "Ordered-categorical proportional-odds model of the benign prostatic",
    "hyperplasia impact index (BII, 0-13, 14 grades) in men with",
    "moderate-to-severe lower urinary tract symptoms secondary to benign",
    "prostatic hyperplasia after a single subcutaneous dose of degarelix or",
    "placebo (Lyauk 2021, model BII-B). The cumulative logits carry a constant",
    "placebo shift and a dose-independent offset degarelix effect from day 0",
    "and an additive random effect on the baseline logit."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Methods proportional-odds equations and Results ('the same type of longitudinal model as in the BII CV model').",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "bii (ordinal endpoint; simulated category k is BII score k - 1)"
  )

  depends <- c("ON_TREATMENT")

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Randomized to any degarelix dose (10, 20 or 30 mg) rather than placebo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = "Switches on the offset drug effect from the first post-dose record (Lyauk 2021 Methods: 'Drug = 0 if Dose = 0 or Time = 0; Drug = theta if Dose > 0 & Time > 0'). Dose- and exposure-response models were not significant, so the three degarelix arms share one effect. Time-fixed per subject.",
      source_name = "GRP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 403L,
    n_studies = 1L,
    n_observations = 1116L,
    age_range = "50-87 years (median 65-66 by arm)",
    weight_range = "54.1-183.8 kg (median 84-87 by arm)",
    sex_female_pct = 0,
    disease_state = "Moderate-to-severe lower urinary tract symptoms secondary to benign prostatic hyperplasia (IPSS >= 13 and IPSS quality-of-life score >= 3 at screening)",
    dose_range = "Single subcutaneous injection of placebo or degarelix 10, 20 or 30 mg (40 mg/mL); followed 182 days",
    regions = "Not reported in this paper",
    notes = "Ferring phase II trial CS36 (NCT00947882): placebo n = 98, 10 mg n = 101, 20 mg n = 99, 30 mg n = 105. The BPH impact index (BII, 0-13) was recorded at baseline and days 91 and 182. Demographics are from Lyauk 2020 (AAPS J 22:115, Table I), which analysed the same data set."
  )

  paper_specific_parameters <- c("logitstep8", "logitstep9", "logitstep10", "logitstep11", "logitstep12")

  ini({
    # Lyauk 2021 models logit P(Y >= j) = B1 + ... + Bj + placebo + drug + eta.
    # The library convention is logit P(Y <= m), so the thresholds are stored
    # sign-flipped: logit P(Y <= 0) = -B1 and each increment is -B(m+1).
    logite0 <- -5.98
    label("Cumulative logit of P(BII <= 0) at baseline; B1 (unitless)") # Table III BII-B 'B1' = 5.98 (RSE 4.4%)
    logitstep1 <- 1.08
    label("Increment from logit P(BII <= 0) to logit P(BII <= 1); B2 (unitless)") # Table III BII-B 'B2' = -1.08 (RSE 12.1%)
    logitstep2 <- 1.06
    label("Increment from logit P(BII <= 1) to logit P(BII <= 2); B3 (unitless)") # Table III BII-B 'B3' = -1.06 (RSE 11.4%)
    logitstep3 <- 0.993
    label("Increment from logit P(BII <= 2) to logit P(BII <= 3); B4 (unitless)") # Table III BII-B 'B4' = -0.993 (RSE 8.8%)
    logitstep4 <- 0.968
    label("Increment from logit P(BII <= 3) to logit P(BII <= 4); B5 (unitless)") # Table III BII-B 'B5' = -0.968 (RSE 8.7%)
    logitstep5 <- 0.701
    label("Increment from logit P(BII <= 4) to logit P(BII <= 5); B6 (unitless)") # Table III BII-B 'B6' = -0.701 (RSE 9.9%)
    logitstep6 <- 0.704
    label("Increment from logit P(BII <= 5) to logit P(BII <= 6); B7 (unitless)") # Table III BII-B 'B7' = -0.704 (RSE 9.1%)
    logitstep7 <- 1.01
    label("Increment from logit P(BII <= 6) to logit P(BII <= 7); B8 (unitless)") # Table III BII-B 'B8' = -1.01 (RSE 8.3%)
    logitstep8 <- 1.54
    label("Increment from logit P(BII <= 7) to logit P(BII <= 8); B9 (unitless)") # Table III BII-B 'B9' = -1.54 (RSE 8.6%)
    logitstep9 <- 0.75
    label("Increment from logit P(BII <= 8) to logit P(BII <= 9); B10 (unitless)") # Table III BII-B 'B10' = -0.75 (RSE 13.1%)
    logitstep10 <- 1.03
    label("Increment from logit P(BII <= 9) to logit P(BII <= 10); B11 (unitless)") # Table III BII-B 'B11' = -1.03 (RSE 14.3%)
    logitstep11 <- 1.2
    label("Increment from logit P(BII <= 10) to logit P(BII <= 11); B12 (unitless)") # Table III BII-B 'B12' = -1.2 (RSE 21.5%)
    logitstep12 <- 2.79
    label("Increment from logit P(BII <= 11) to logit P(BII <= 12); B13 (unitless)") # Table III BII-B 'B13' = -2.79 (RSE 26.1%)
    logit_placebo <- -1.44
    label("Placebo shift of logit P(BII >= j), constant from day 0 (unitless)") # Table III BII-B 'Placebo effect' = -1.44 (RSE 15.8%)
    cov_on_treatment_bii <- -0.595
    label("Offset degarelix shift of logit P(BII >= j) from day 0 (unitless)") # Table III BII-B 'Drug effect' = -0.595 (RSE 43.2%)

    etalogite0 ~ 4.549689 # Table III BII-B IIV 'Baseline' = 213.3% (SD on the logit scale) -> 2.133^2
  })

  model({
    # Placebo and offset drug effects switch on after the dose (time in days)
    pl <- 0
    drug <- 0
    if (t > 0) pl <- logit_placebo
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_bii

    # logit P(Y <= m) = -(logit P(Y >= m + 1)): the paper's fixed effects
    # enter the >= logit with a plus sign, so they are subtracted here. The
    # eta is symmetric about zero, so its sign is immaterial; it is added to
    # keep logite0 + etalogite0 mu-referenced.
    lp <- logite0 + etalogite0 - pl - drug
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    pcum4 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4)
    pcum5 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5)
    pcum6 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6)
    pcum7 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7)
    pcum8 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7 + logitstep8)
    pcum9 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7 + logitstep8 + logitstep9)
    pcum10 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7 + logitstep8 + logitstep9 + logitstep10)
    pcum11 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7 + logitstep8 + logitstep9 + logitstep10 + logitstep11)
    pcum12 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4 + logitstep5 + logitstep6 + logitstep7 + logitstep8 + logitstep9 + logitstep10 + logitstep11 + logitstep12)
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- pcum4 - pcum3
    p5 <- pcum5 - pcum4
    p6 <- pcum6 - pcum5
    p7 <- pcum7 - pcum6
    p8 <- pcum8 - pcum7
    p9 <- pcum9 - pcum8
    p10 <- pcum10 - pcum9
    p11 <- pcum11 - pcum10
    p12 <- pcum12 - pcum11

    # rxode2 ordinal endpoint: categories 1-14 carry p0-p12 and
    # 1 - sum(p0..p12), so simulated category k is BII score k - 1.
    bii ~ c(p0, p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12)
  })
}
