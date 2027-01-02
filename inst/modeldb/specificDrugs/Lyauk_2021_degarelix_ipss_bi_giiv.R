Lyauk_2021_degarelix_ipss_bi_giiv <- function() {
  description <- paste(
    "Bounded-integer (BI) longitudinal model of the total International",
    "Prostate Symptom Score (IPSS, 0-35) in men with moderate-to-severe lower",
    "urinary tract symptoms secondary to benign prostatic hyperplasia after a",
    "single subcutaneous dose of degarelix or placebo (Lyauk 2021, model",
    "IPSS-D: log-normal random effect in the BI variance function g(), drift",
    "removed). The latent",
    "value on the probit scale of the 36 IPSS categories is baseline plus an",
    "exponential placebo effect (maximum pmax, half-life Tprog) plus a",
    "dose-independent offset degarelix effect from day 0. The observed integer IPSS is",
    "floor(36 * pnorm(latent + g * eps)) with an individual scaling SD g."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Model structure from the Supplemental Material section 3.1 NONMEM code",
    "(model IPSS-C, whose drift random effect is removed to give IPSS-D).",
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
    probitrbase <- 0.109
    label("Baseline IPSS on the latent probit scale; z-score (unitless)") # Table I IPSS-D 'Baseline' = 0.109 (RSE 3%)
    pmax <- -0.284
    label("Maximal placebo effect on the latent probit scale; z-score (unitless)") # Table I IPSS-D 'Asymptote' = -0.284 (RSE 24.7%)
    lthalf_placebo <- log(19)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table I IPSS-D 'Progression half-life' = 19 (RSE 6.6%)
    cov_on_treatment_ipssprobit <- -0.145
    label("Offset degarelix effect on the latent probit scale from day 0; z-score (unitless)") # Table I IPSS-D 'Drug effect' = -0.145 (RSE 9.9%)
    addSd_ipssprobit <- 0.162
    label("Typical BI scaling SD g() on the latent probit scale; z-score (unitless)") # Table I IPSS-D 'Standard deviation BI (g())' = 0.162 (RSE 10.1%)

    # Table I reports IIV as 100 x SD (sqrt(omega)).
    etaprobitrbase ~ 0.077284 # Table I IPSS-D IIV 'Baseline' = 27.8% -> 0.278^2
    etapmax ~ 0.148225 # Table I IPSS-D IIV 'Asymptote' = 38.5% -> 0.385^2
    etalthalf_placebo ~ 0.502681 # Table I IPSS-D IIV 'Progression half-life' = 70.9% -> 0.709^2
    etaRUV ~ 0.413449 # Table I IPSS-D IIV 'Standard deviation BI (g())' = 64.3% -> 0.643^2
  })

  model({
    # Individual parameters (Supplement 3.1: BASE = THETA + ETA, ASY = THETA +
    # ETA, TPROG = THETA * EXP(ETA); IPSS-D has no SLPREL term)
    rbase_i <- probitrbase + etaprobitrbase
    pmax_i <- pmax + etapmax
    thalf_placebo <- exp(lthalf_placebo + etalthalf_placebo)

    # Offset drug effect for every post-dose record of a degarelix-arm subject
    drug <- 0
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_ipssprobit

    # Latent value (Supplement 3.1 IPRED); time in days since the dose
    ipssprobit <- rbase_i + pmax_i * (1 - exp(-log(2) / thalf_placebo * t)) + drug

    # The 36 IPSS categories 0-35 have probit cut-offs qnorm((1:35) / 36), so
    # the integer score is floor(36 * pnorm(ipssprobit + g * eps)). ipss is
    # the median of that draw on the continuous scale.
    ipss <- probitInv(ipssprobit, 0, 36)
    # Individual scaling SD (Supplement 3.1: SD = THETA(2) * EXP(ETA(5)))
    gi <- addSd_ipssprobit * exp(etaRUV)
    ipssprobit ~ add(gi)
  })
}
