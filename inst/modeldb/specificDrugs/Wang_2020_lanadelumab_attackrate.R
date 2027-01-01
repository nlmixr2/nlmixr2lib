Wang_2020_lanadelumab_attackrate <- function() {
  description <- "Longitudinal Poisson exposure-response model for the monthly hereditary angioedema (HAE) attack count under lanadelumab in the phase III HELP study (Wang 2020): the log monthly attack rate falls linearly with time on study (placebo effect) and by an Emax function of the lanadelumab average concentration that builds up over time through a first-order delay, with the baseline attack rate as a power covariate on the intercept. Lanadelumab exposure enters through the CAV covariate, which can be computed from modellib('Wang_2020_lanadelumab')."
  reference <- paste(
    "Wang Y, Marier JF, Kassir N, Chang C, Martin P.",
    "Pharmacokinetics, pharmacodynamics, and exposure-response of lanadelumab",
    "for hereditary angioedema.",
    "Clin Transl Sci. 2020;13(6):1208-1216. doi:10.1111/cts.12806.",
    "Parameter estimates from Supplementary Table S18.",
    sep = " "
  )
  vignette <- "Wang_2020_lanadelumab"
  units <- list(
    time = "month",
    dosing = "n/a (lanadelumab acts through the CAV covariate)",
    concentration = "ug/mL (CAV)",
    hae_attacks = "count of HAE attacks in the month ending at the observation time",
    attack_rate = "attacks/month"
  )

  covariateData <- list(
    CAV = list(
      description = "Lanadelumab average plasma concentration over the month",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying exposure driving the Emax drug effect (main text 'Exposure-response",
        "analysis of efficacy': 'the Cave,ss of lanadelumab over each month'). In the source",
        "analysis it was derived from the individual PopPK predictions; with",
        "modellib('Wang_2020_lanadelumab') it is the AUC over the month divided by the month",
        "length. Set CAV = 0 for placebo. The paper's own typical-value predictions (main text",
        "Results) hold CAV at the regimen-mean Cave,ss of Table 1 (8.31, 15.8 and 29.2 ug/mL) from",
        "month 1 onward and let the delay term carry the build-up."
      ),
      source_name = "Cave,ss"
    ),
    HAERATE_BL = list(
      description = "Baseline HAE attack rate during the 4-week HELP run-in",
      units = "attacks per 4 weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the intercept, (HAERATE_BL / 3)^0.697 (Supplementary Table S18 'Effect HAE",
        "Frequency at Baseline on Intercept' = 0.697). The paper does not print the functional",
        "form or the reference value; the power form is the covariate form in Supplementary",
        "Method S2 equation 9, and the reference 3 attacks/month is the HELP median baseline rate",
        "(Supplementary Table S4). The paper's typical-value attack rates are reproduced exactly",
        "at the reference. Source covariate 'RATE, monthly rate of HAE attack at baseline'.",
        "Units: the source writes \"per month\" for a 4-week window."
      ),
      source_name = "RATE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 125L,
    n_studies = 1L,
    age_range = "12-73 years",
    age_median = "42 years (lanadelumab arms)",
    weight_range = "46.8-150 kg",
    weight_median = "78.5 kg (lanadelumab arms)",
    sex_female_pct = 63.4,
    race_ethnicity = "White 88.1%, Black or African American 9.5%, Asian 2.4% (lanadelumab arms; Supplementary Table S3)",
    disease_state = "Type I or II hereditary angioedema with at least one attack during the 4-week run-in",
    dose_range = "Placebo, lanadelumab 150 mg Q4W, 300 mg Q4W or 300 mg Q2W SC for 26 weeks",
    regions = "Multinational (HELP; not itemised)",
    notes = paste(
      "HELP (DX-2930-03; NCT02586805): 84 patients randomised to lanadelumab and 41 to placebo",
      "(Supplementary Table S1). Demographics in Supplementary Tables S3-S4 are for the 84",
      "lanadelumab-treated patients; baseline attack rate mean 3.48, median 3 (0.966-10.5)",
      "attacks/month. The analysis paired each patient's monthly attack count with the monthly",
      "average lanadelumab concentration. Fitted with a log-Poisson likelihood (R 3.4.2 or",
      "NONMEM 7.3)."
    )
  )

  ini({
    # Supplementary Table S18. The equation is not printed; the form
    #   rate = Intercept * (RATE/3)^0.697 *
    #          exp(Placebo * t + Emax * CAV / (EC50 + CAV) * (1 - exp(-Delay * t)))
    # with t the month index reproduces every typical-value attack rate the
    # main text quotes (0.583 / 0.473 / 0.411 attacks/month at month 1 and
    # 0.105 / 0.0673 / 0.0499 at month 6) to three significant figures.
    lrbase <- log(2.01)
    label("Monthly HAE attack rate at baseline rate 3/month with no time or drug effect (events/month)") # Table S18 'Intercept' = 2.01
    cov_haerate_bl_rbase <- 0.697
    label("Power exponent of HAERATE_BL/3 on the intercept (unitless)") # Table S18 'Effect HAE Frequency at Baseline on Intercept' = 0.697
    slope_pbo <- -0.0824
    label("Placebo (time) effect on the log attack rate (1/month)") # Table S18 'Placebo Effect' = -0.0824
    emax <- -3.74
    label("Maximum drug effect on the log attack rate (unitless)") # Table S18 'Emax' = -3.74
    lec50 <- log(4.03)
    label("Lanadelumab CAV giving half-maximal effect, EC50 (ug/mL)") # Table S18 'EC50 (ug/mL)' = 4.03
    lkdelay <- log(0.613)
    label("First-order rate of build-up of the drug effect (1/month)") # Table S18 'Delay (month-1)' = 0.613

    # IIV printed as %CV; variances are log(1 + CV^2), the conversion the paper
    # defines in the Table S17 footnote. IIV on placebo, EC50 and delay was
    # fixed to 0 in the source.
    etalrbase ~ 0.3057 # Table S18 Intercept IIV 59.8% -> log(1 + 0.598^2)
    etaemax ~ 1.704 # Table S18 Emax IIV 212.0% -> log(1 + 2.12^2)
  })

  model({
    rbase <- exp(lrbase + etalrbase) * (HAERATE_BL / 3)^cov_haerate_bl_rbase
    emax_i <- emax * exp(etaemax)
    ec50 <- exp(lec50)
    kdelay <- exp(lkdelay)

    drugeff <- emax_i * CAV / (ec50 + CAV) * (1 - exp(-kdelay * t))
    attack_rate <- rbase * exp(slope_pbo * t + drugeff)

    # One observation per month, placed at the month index t = 1, 2, ...;
    # the count is the number of attacks in that month.
    hae_attacks <- attack_rate
    hae_attacks ~ pois(attack_rate)
  })
}
