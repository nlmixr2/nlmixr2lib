Lyauk_2021_degarelix_bii_bi <- function() {
  description <- paste(
    "Bounded-integer (BI) model of the benign prostatic hyperplasia impact",
    "index (BII, 0-13) in men with moderate-to-severe lower urinary tract",
    "symptoms secondary to benign prostatic hyperplasia after a single",
    "subcutaneous dose of degarelix or placebo (Lyauk 2021, model BII-C; no",
    "random effect in the BI variance function g()). The latent value on the",
    "probit scale of the 14 BII categories is baseline plus a constant",
    "placebo effect and a dose-independent offset degarelix effect, both from",
    "day 0. The observed integer BII is floor(14 * pnorm(latent + g * eps))."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Methods (BII placebo intercept and offset drug effect) with the Supplemental Material section 3.1 BI likelihood and the BII category count.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "biiprobit (latent BII value on the probit scale); bii on the continuous 0-14 scale"
  )

  paper_specific_etas <- c("etapmax")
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

  ini({
    probitrbase <- 0.0312
    label("Baseline BII on the latent probit scale; z-score (unitless)") # Table III BII-C 'Baseline' = 0.0312 (RSE 130.8%)
    pmax <- -0.316
    label("Placebo effect on the latent probit scale, constant from day 0; z-score (unitless)") # Table III BII-C 'Placebo effect' = -0.316 (RSE 19.4%)
    cov_on_treatment_biiprobit <- -0.141
    label("Offset degarelix effect on the latent probit scale from day 0; z-score (unitless)") # Table III BII-C 'Drug effect' = -0.141 (RSE 44.5%)
    addSd_biiprobit <- 0.328
    label("BI scaling SD g() on the latent probit scale; z-score (unitless)") # Table III BII-C 'Standard deviation BI (g())' = 0.328 (RSE 5.2%)

    # Table III reports IIV as 100 x SD (sqrt(omega)); both are normal
    # (additive) random effects.
    etaprobitrbase ~ 0.191844 # Table III BII-C IIV 'Baseline' = 43.8% -> 0.438^2
    etapmax ~ 0.149769 # Table III BII-C IIV 'Placebo effect' = 38.7% -> 0.387^2
  })

  model({
    rbase_i <- probitrbase + etaprobitrbase
    pmax_i <- pmax + etapmax

    # Placebo and offset drug effects switch on after the dose (time in days)
    pl <- 0
    drug <- 0
    if (t > 0) pl <- pmax_i
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_biiprobit

    biiprobit <- rbase_i + pl + drug

    # The 14 BII categories 0-13 have probit cut-offs qnorm((1:13) / 14), so
    # the integer score is floor(14 * pnorm(biiprobit + g * eps)). bii is the
    # median of that draw on the continuous scale.
    bii <- probitInv(biiprobit, 0, 14)
    biiprobit ~ add(addSd_biiprobit)
  })
}
