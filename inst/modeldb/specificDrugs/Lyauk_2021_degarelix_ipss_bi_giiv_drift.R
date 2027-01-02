Lyauk_2021_degarelix_ipss_bi_giiv_drift <- function() {
  description <- paste(
    "Bounded-integer (BI) longitudinal model of the total International",
    "Prostate Symptom Score (IPSS, 0-35) in men with moderate-to-severe lower",
    "urinary tract symptoms secondary to benign prostatic hyperplasia after a",
    "single subcutaneous dose of degarelix or placebo (Lyauk 2021, model",
    "IPSS-C: log-normal random effect in the BI variance function g(), drift",
    "retained). The latent",
    "value on the probit scale of the 36 IPSS categories is baseline plus an",
    "exponential placebo effect (maximum pmax, half-life Tprog) plus a",
    "subject-level linear drift (typical value zero) plus a dose-independent",
    "offset degarelix effect from day 0. The observed integer IPSS is",
    "floor(36 * pnorm(latent + g * eps)) with an individual scaling SD g."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Model structure and $OMEGA values from the Supplemental Material section",
    "3.1 NONMEM code (model IPSS-C).",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "ipssprobit (latent IPSS value on the probit scale); ipss on the continuous 0-36 scale"
  )

  paper_specific_etas <- c("etapmax", "etaRUV")
  depends <- c("ON_TREATMENT")

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Randomized to any degarelix dose (10, 20 or 30 mg) rather than placebo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = "Switches on the offset drug effect from the first post-dose record (control stream 'IF(TIME.GT.0.AND.GRP.GT.0) DRUG=THETA(5)'). Dose- and exposure-response models were not significant, so the three degarelix arms share one effect. Time-fixed per subject.",
      source_name = "GRP"
    )
  )

  paper_specific_parameters <- c("lthalf_placebo")

  population <- list(
    species = "human",
    n_subjects = 403L,
    n_studies = 1L,
    n_observations = 3117L,
    age_range = "50-87 years (median 65-66 by arm)",
    weight_range = "54.1-183.8 kg (median 84-87 by arm)",
    sex_female_pct = 0,
    disease_state = "Moderate-to-severe lower urinary tract symptoms secondary to benign prostatic hyperplasia (IPSS >= 13 and IPSS quality-of-life score >= 3 at screening)",
    dose_range = "Single subcutaneous injection of placebo or degarelix 10, 20 or 30 mg (40 mg/mL); followed 182 days",
    regions = "Not reported in this paper",
    notes = "Ferring phase II trial CS36 (NCT00947882): placebo n = 98, 10 mg n = 101, 20 mg n = 99, 30 mg n = 105. IPSS recorded at baseline and days 14, 30, 61, 91, 121, 152 and 182. Demographics are from Lyauk 2020 (AAPS J 22:115, Table I), which analysed the same data set."
  )

  paper_specific_compartments <- c("ipssprobit")

  ini({
    probitrbase <- 0.108
    label("Baseline IPSS on the latent probit scale; z-score (unitless)") # Table I IPSS-C 'Baseline' = 0.108 (RSE 18.1%); Supplement 3.1 $THETA 1 = 0.108
    pmax <- -0.29
    label("Maximal placebo effect on the latent probit scale; z-score (unitless)") # Table I IPSS-C 'Asymptote' = -0.29 (RSE 10.6%); Supplement 3.1 $THETA 3 = -0.29
    lthalf_placebo <- log(17.8)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table I IPSS-C 'Progression half-life' = 17.8 (RSE 18.5%); Supplement 3.1 $THETA 4 = 17.8
    slope_placebo <- fixed(0)
    label("Typical linear drift of the latent value; z-score per day (1/day)") # Supplement 3.1 code 'SLPREL=ETA(3)': drift carries no THETA
    cov_on_treatment_ipssprobit <- -0.13
    label("Offset degarelix effect on the latent probit scale from day 0; z-score (unitless)") # Table I IPSS-C 'Drug effect' = -0.13 (RSE 19.8%); Supplement 3.1 $THETA 5 = -0.13
    addSd_ipssprobit <- 0.163
    label("Typical BI scaling SD g() on the latent probit scale; z-score (unitless)") # Table I IPSS-C 'Standard deviation BI (g())' = 0.163 (RSE 5.9%); Supplement 3.1 $THETA 2 = 0.163

    # Supplement 3.1 $OMEGA values; each squares to the Table I IPSS-C IIV
    # column, which reports 100 x SD. The drift block is the exception: the
    # code lists 0.0001 (drift) and 0.000084 (covariance), which give 1% and a
    # 2.4% correlation, while Table I prints 0.0002% and 99%. Table I is used
    # for the drift block (see vignette).
    etaprobitrbase ~ 0.0777 # Supplement 3.1 $OMEGA IIV_BASE = 0.0777; Table I IIV 'Baseline' = 27.9%
    etapmax + etaslope_placebo ~ c(0.12, 6.858e-7, 4e-12) # Supplement 3.1 $OMEGA IIV_ASY = 0.12 (Table I 34.6%); Table I 'Drift' = 0.0002% (0.000002^2) and 'Asymptote-Drift correlation' = 99% (0.99 * sqrt(0.12) * 0.000002)
    etalthalf_placebo ~ 0.518 # Supplement 3.1 $OMEGA IIV_TPROG = 0.518; Table I IIV 'Progression half-life' = 72%
    etaRUV ~ 0.406 # Supplement 3.1 $OMEGA 'g() function IIV parameter' = 0.406; Table I IIV 'Standard deviation BI (g())' = 63.7%
  })

  model({
    # Individual parameters (Supplement 3.1: BASE = THETA + ETA, ASY = THETA +
    # ETA, TPROG = THETA * EXP(ETA), SLPREL = ETA)
    rbase_i <- probitrbase + etaprobitrbase
    pmax_i <- pmax + etapmax
    thalf_placebo <- exp(lthalf_placebo + etalthalf_placebo)
    drift <- slope_placebo + etaslope_placebo

    # Offset drug effect for every post-dose record of a degarelix-arm subject
    drug <- 0
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_ipssprobit

    # Latent value (Supplement 3.1 IPRED); time in days since the dose
    ipssprobit <- rbase_i + pmax_i * (1 - exp(-log(2) / thalf_placebo * t)) + drift * t + drug

    # The 36 IPSS categories 0-35 have probit cut-offs qnorm((1:35) / 36), so
    # the integer score is floor(36 * pnorm(ipssprobit + g * eps)). ipss is
    # the median of that draw on the continuous scale.
    ipss <- probitInv(ipssprobit, 0, 36)
    # Individual scaling SD (Supplement 3.1: SD = THETA(2) * EXP(ETA(5)))
    gi <- addSd_ipssprobit * exp(etaRUV)
    ipssprobit ~ add(gi)
  })
}
