Lyauk_2021_degarelix_ipss_bi <- function() {
  description <- paste(
    "Bounded-integer (BI) longitudinal model of the total International",
    "Prostate Symptom Score (IPSS, 0-35) in men with moderate-to-severe lower",
    "urinary tract symptoms secondary to benign prostatic hyperplasia after a",
    "single subcutaneous dose of degarelix or placebo (Lyauk 2021, model",
    "IPSS-B: no random effect in the BI variance function g()). The latent",
    "value on the probit scale of the 36 IPSS categories is baseline plus an",
    "exponential placebo effect (maximum pmax, half-life Tprog) plus a",
    "subject-level linear drift (typical value zero) plus a dose-independent",
    "offset degarelix effect from day 0. The observed integer IPSS is",
    "floor(36 * pnorm(latent + g * eps)) with a fixed-effect scaling SD g."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Model structure from the Supplemental Material section 3.1 NONMEM code",
    "(model IPSS-C, whose g() random effect is removed to give IPSS-B).",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "ipssprobit (latent IPSS value on the probit scale); ipss on the continuous 0-36 scale"
  )

  paper_specific_etas <- c("etapmax")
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
    probitrbase <- 0.152
    label("Baseline IPSS on the latent probit scale; z-score (unitless)") # Table I IPSS-B 'Baseline' = 0.152 (RSE 12.6%)
    pmax <- -0.287
    label("Maximal placebo effect on the latent probit scale; z-score (unitless)") # Table I IPSS-B 'Asymptote' = -0.287 (RSE 13.7%)
    lthalf_placebo <- log(14.3)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table I IPSS-B 'Progression half-life' = 14.3 (RSE 35.7%)
    slope_placebo <- fixed(0)
    label("Typical linear drift of the latent value; z-score per day (1/day)") # Supplement 3.1 code 'SLPREL=ETA(3)': drift carries no THETA
    cov_on_treatment_ipssprobit <- -0.173
    label("Offset degarelix effect on the latent probit scale from day 0; z-score (unitless)") # Table I IPSS-B 'Drug effect' = -0.173 (RSE 27.7%)
    addSd_ipssprobit <- 0.208
    label("BI scaling SD g() on the latent probit scale; z-score (unitless)") # Table I IPSS-B 'Standard deviation BI (g())' = 0.208 (RSE 3.1%)

    # Table I reports IIV as 100 x SD (sqrt(omega)); this reading is confirmed
    # by the IPSS-C control stream, whose $OMEGA values square to the IPSS-C
    # column (0.0777 -> 27.9%, 0.12 -> 34.6%, 0.518 -> 72%, 0.406 -> 63.7%).
    etaprobitrbase ~ 0.094249 # Table I IPSS-B IIV 'Baseline' = 30.7% -> 0.307^2
    etapmax + etaslope_placebo ~ c(0.139876, -0.00029172, 0.000004) # Table I IPSS-B IIV 'Asymptote' = 37.4% (0.374^2), 'Drift' = 0.2% (0.002^2), 'Asymptote-Drift correlation' = -39.0% (-0.39 * 0.374 * 0.002)
    etalthalf_placebo ~ 0.229441 # Table I IPSS-B IIV 'Progression half-life' = 47.9% -> 0.479^2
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
    ipssprobit ~ add(addSd_ipssprobit)
  })
}
