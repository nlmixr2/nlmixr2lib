Lyauk_2021_degarelix_qol_bi_giiv <- function() {
  description <- paste(
    "Bounded-integer (BI) longitudinal model of the quality-of-life score of",
    "the International Prostate Symptom Score questionnaire (IPSS question 8,",
    "0-6) in men with moderate-to-severe lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia in a placebo-controlled trial",
    "of single-dose subcutaneous degarelix (Lyauk 2021, model QoL-C: log-normal random effect in the BI variance function g()).",
    "The latent value on the probit scale of the 7 QoL categories is",
    "baseline plus an exponential placebo effect (maximum pmax, half-life",
    "Tprog) plus a subject-level linear drift (typical value zero); no",
    "degarelix effect was significant, so the model applies to every arm. The",
    "observed integer score is floor(7 * pnorm(latent + g * eps))."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Results ('similar to the BI IPSS model without IIV in g()') and the Supplemental Material section 3.1 BI code, with the QoL category count.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "ipssqolprobit (latent QoL value on the probit scale); ipssqol on the continuous 0-7 scale"
  )

  paper_specific_etas <- c("etapmax", "etaRUV")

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
    probitrbase <- 0.393
    label("Baseline QoL score on the latent probit scale; z-score (unitless)") # Table II QoL-C 'Baseline' = 0.393 (RSE 67.70%)
    pmax <- -0.368
    label("Maximal placebo effect on the latent probit scale; z-score (unitless)") # Table II QoL-C 'Asymptote' = -0.368 (RSE 54.90%)
    lthalf_placebo <- log(13.5)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table II QoL-C 'Progression half-life' = 13.5 (RSE 9.60%)
    slope_placebo <- fixed(0)
    label("Typical linear drift of the latent value; z-score per day (1/day)") # Supplement 3.1 code 'SLPREL=ETA(3)': drift carries no THETA
    addSd_ipssqolprobit <- 0.108
    label("Typical BI scaling SD g() on the latent probit scale; z-score (unitless)") # Table II QoL-C 'Standard deviation BI (g())' = 0.108 (RSE 8.50%)

    # Table II reports IIV as 100 x SD (sqrt(omega)), as Table I does.
    etaprobitrbase ~ 0.119716 # Table II QoL-C IIV 'Baseline' = 34.6% -> 0.346^2
    etapmax + etaslope_placebo ~ c(0.112225, -0.00019363, 0.000004) # Table II QoL-C IIV 'Asymptote' = 33.5%, 'Drift' = 0.2% (0.002^2), 'Asymptote-Drift correlation' = -28.9% (-0.289 * 0.335 * 0.002)
    etalthalf_placebo ~ 0.04 # Table II QoL-C IIV 'Progression half-life' = 20% -> 0.2^2
    etaRUV ~ 0.859329 # Table II QoL-C IIV 'Standard deviation BI (g())' = 92.7% -> 0.927^2
  })

  model({
    # Individual parameters, as in the Supplement 3.1 BI code
    rbase_i <- probitrbase + etaprobitrbase
    pmax_i <- pmax + etapmax
    thalf_placebo <- exp(lthalf_placebo + etalthalf_placebo)
    drift <- slope_placebo + etaslope_placebo

    # Latent value; time in days since the dose
    ipssqolprobit <- rbase_i + pmax_i * (1 - exp(-log(2) / thalf_placebo * t)) + drift * t

    # The 7 QoL categories 0-6 have probit cut-offs qnorm((1:6) / 7), so the
    # integer score is floor(7 * pnorm(ipssqolprobit + g * eps)). ipssqol is
    # the median of that draw on the continuous scale.
    ipssqol <- probitInv(ipssqolprobit, 0, 7)
    # Individual scaling SD (Supplement 3.1: SD = THETA * EXP(ETA))
    gi <- addSd_ipssqolprobit * exp(etaRUV)
    ipssqolprobit ~ add(gi)
  })
}
