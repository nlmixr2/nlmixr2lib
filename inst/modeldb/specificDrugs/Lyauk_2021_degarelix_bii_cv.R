Lyauk_2021_degarelix_bii_cv <- function() {
  description <- paste(
    "Continuous-variable model of the benign prostatic hyperplasia impact",
    "index (BII, 0-13) in men with moderate-to-severe lower urinary tract",
    "symptoms secondary to benign prostatic hyperplasia after a single",
    "subcutaneous dose of degarelix or placebo (Lyauk 2021, model BII-A).",
    "BII = baseline + a constant placebo effect + a dose-independent offset",
    "degarelix effect (both from day 0), with correlated normal random",
    "effects on baseline and placebo effect and an additive residual error.",
    "The integer, bounded nature of the score is not modelled."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Methods equation for the BII CV model.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "bii (BII score points, 0-13)"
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
    rbase <- 6.7
    label("Baseline BII (score points)") # Table III BII-A 'Baseline' = 6.7 (RSE 2.1%)
    pmax <- -1.5
    label("Placebo effect, constant from day 0 (score points)") # Table III BII-A 'Placebo effect' = -1.5 (RSE 19.2%)
    e_on_treatment_bii <- -0.577
    label("Offset degarelix effect from day 0 (score points)") # Table III BII-A 'Drug effect' = -0.577 (RSE 56%)
    addSd <- 1.47
    label("Additive residual error SD (score points)") # Table III BII-A residual 'Additive' = 147% -> SD 1.47

    # Table III reports IIV as 100 x SD (sqrt(omega)); a 228% CV on a 6.7
    # baseline would exceed the 0-13 range, so these are SDs in score points
    # of normal (additive) random effects, as the Methods state.
    etarbase + etapmax ~ c(5.212089, -1.419398, 3.659569) # Table III BII-A IIV 'Baseline' = 228.3% (2.283^2), 'Placebo effect' = 191.3% (1.913^2), 'Baseline-placebo effect correlation' = -32.5% (-0.325 * 2.283 * 1.913)
  })

  model({
    rbase_i <- rbase + etarbase
    pmax_i <- pmax + etapmax

    # Placebo and offset drug effects switch on after the dose (time in days)
    pl <- 0
    drug <- 0
    if (t > 0) pl <- pmax_i
    if (ON_TREATMENT == 1 && t > 0) drug <- e_on_treatment_bii

    bii <- rbase_i + pl + drug
    bii ~ add(addSd)
  })
}
