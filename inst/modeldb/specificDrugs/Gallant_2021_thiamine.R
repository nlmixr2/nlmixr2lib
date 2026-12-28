Gallant_2021_thiamine <- function() {
  description <- paste(
    "Dose-response model for human-milk total thiamine concentration at",
    "24 weeks postpartum in lactating Cambodian women given a daily oral",
    "thiamine supplement (0, 1.2, 2.4 or 10 mg/day) from 2 to 24 weeks",
    "postpartum. Three-parameter hyperbolic Emax model (Hill coefficient 1)",
    "driven directly by the daily supplemental dose:",
    "Cmilk = E0 + Emax * DOSE / (ED50 + DOSE). Fitted by the authors with",
    "non-linear least squares to the raw intention-to-treat 24-week milk",
    "data, so it carries no random effects; the residual standard",
    "deviation was not reported and is held at 0. There is no PK layer:",
    "the dose enters as the covariate DOSE (mg/day), not as dose events."
  )
  reference <- paste(
    "Gallant J, Chan K, Green TJ, Wieringa FT, Leemaqz S, Ngik R,",
    "Measelle JR, Baldwin DA, Borath M, Sophonneary P, Yelland LN,",
    "Hampel D, Shahab-Ferdows S, Allen LH, Jones KS, Koulman A,",
    "Parkington DA, Meadows SR, Kroeun H, Whitfield KC. (2021).",
    "Low-dose thiamine supplementation of lactating Cambodian mothers",
    "improves human milk thiamine concentrations: a randomized controlled",
    "trial. Am J Clin Nutr 114(1):90-100. doi:10.1093/ajcn/nqab052.",
    "Parameter values are the fitted Emax parameters printed in the",
    "bottom-right box of Figure 2; the structural equation is in the",
    "Figure 2 legend."
  )
  vignette <- "Gallant_2021_thiamine"
  units <- list(
    time = "week",
    dosing = "mg/day (daily oral supplement, supplied as the DOSE covariate)",
    concentration = "ug/L"
  )

  covariateData <- list(
    DOSE = list(
      description = "Daily oral supplemental thiamine dose of the randomized arm",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the DOSE register entry: the randomized daily dose",
        "of thiamine (given as thiamine hydrochloride in one capsule a day)",
        "taken from 2 through 24 weeks postpartum; 0 for the placebo arm,",
        "whose prediction is then E0. Studied levels 0, 1.2, 2.4 and",
        "10 mg/day. The dose is on top of the usual diet; dietary thiamine",
        "intake was not measured. The Emax fit is to the 24-week milk",
        "samples only, so the model is a single-time-point dose-response",
        "and does not describe a time course."
      ),
      source_name = "dose (Figure 2 legend; thiamine dose in mg/d)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 335L,
    n_studies = 1L,
    age_range = "18-45 years (eligibility); mean 28 years (arm means 27.9-28.3 +/- 5.9-6.7)",
    sex_female_pct = 100,
    race_ethnicity = "Khmer (100%, self-reported)",
    disease_state = "Healthy lactating mothers of singleton infants, intending to breastfeed exclusively for 6 months; population at risk of thiamine deficiency (infantile beriberi endemic region). Mean postpartum BMI about 22.5 kg/m2 at 2 weeks.",
    dose_range = "Thiamine 0 (placebo), 1.2, 2.4 or 10 mg orally once daily from 2 to 24 weeks postpartum",
    regions = "Cambodia (Kampong Thom province)",
    lactation_stage = "2 to 24 weeks postpartum; the modelled endpoint is the 24-week milk sample",
    notes = paste(
      "Gallant 2021 Results and Table 1: 335 mother-infant dyads randomized",
      "(placebo n = 83, 1.2 mg n = 86, 2.4 mg n = 81, 10 mg n = 85); milk",
      "samples at 24 weeks were available from 295 mothers, and the Emax",
      "model was fitted to these raw (non-imputed) data in an",
      "intention-to-treat analysis. Compliance was high (89% took >= 80% of",
      "capsules). Milk was one full single-breast expression; total",
      "thiamine = free thiamine + 0.871 * thiamine monophosphate + 0.707 *",
      "thiamine diphosphate, by HPLC with fluorescence detection."
    )
  )

  ini({
    le0 <- log(149.242)
    label("Milk total thiamine concentration without supplementation E0 (ug/L)") # Figure 2 parameter box: E0 = 149.242
    lemax <- log(63.027)
    label("Maximum increase in milk total thiamine concentration Emax (ug/L)") # Figure 2 parameter box: Emax = 63.027
    led50 <- log(1.196)
    label("Daily thiamine dose giving half the maximum increase ED50 (mg/day)") # Figure 2 parameter box: ED50 = 1.196

    # The non-linear least squares fit's residual standard error is not
    # reported anywhere in the paper or its supplement.
    addSd <- fixed(0)
    label("Additive residual SD on milk total thiamine; not reported, held at 0 (ug/L)")
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ed50 <- exp(led50)

    # Figure 2 legend: concentration = E0 + Emax * (dose / (ED50 + dose)),
    # a 3-parameter Emax model with the Hill factor fixed at 1 (Methods,
    # Statistical analysis).
    Cmilk <- e0 + emax * DOSE / (ed50 + DOSE)

    Cmilk ~ add(addSd)
  })
}
