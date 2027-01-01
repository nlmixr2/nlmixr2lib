Arievich_2012_glycopyrronium_peak_fev1 <- function() {
  description <- paste(
    "Landmark (static, time-independent) dose-response model for the",
    "placebo-adjusted steady-state (day 28) change in peak FEV1 after",
    "inhaled glycopyrronium bromide (NVA237) once or twice daily in adults",
    "with moderate-to-severe chronic obstructive pulmonary disease (COPD)",
    "(Arievich 2012, NCT01119950). Endpoint: peak FEV1 (the highest post-dose FEV1 of the day-28 profile).",
    "The source characterised each spirometry endpoint by BIC-weighted model",
    "averaging over eight prespecified nonlinear mixed-effects dose-response",
    "models (Emax or sigmoid Emax in total daily dose, each with one of four",
    "time courses), fitted in SAS NLMIXED, with the dosing regimen acting as",
    "a potency modifier: ED50 is divided by a relative potency theta for the",
    "twice-daily regimen, and Emax is shared (Eq. 1). The paper prints the",
    "model-averaged steady-state predictions but no parameter estimates; the",
    "Emax, ED50, theta and Hill exponent here were back-solved by the",
    "maintainers from those printed predictions and reproduce them to the",
    "rounding of the table. Placebo response, covariate adjustments, the",
    "longitudinal (day 1 to day 28) component and all random effects are",
    "not reported and are not encoded: the output is the typical",
    "placebo-adjusted response. Drug input is the TOTAL daily dose",
    "(DOSE_GLYCOPYRRONIUM_UGD) with REGI_BID selecting the twice-daily",
    "potency; the model consumes no rxode2 dose events. Companion endpoints",
    "from the same paper: Arievich_2012_glycopyrronium_trough_fev1, Arievich_2012_glycopyrronium_fev1_auc0_24, Arievich_2012_glycopyrronium_fev1_auc0_12, Arievich_2012_glycopyrronium_fev1_auc0_4, Arievich_2012_glycopyrronium_fev1_auc12_24."
  )
  reference <- paste(
    "Arievich H, Overend T, Renard D, Gibbs M, Alagappan V, Looby M, Banerji D.",
    "(2012). A novel model-based approach for dose determination of",
    "glycopyrronium bromide in COPD. BMC Pulmonary Medicine 12:74.",
    "doi:10.1186/1471-2466-12-74. PMID 23217058; PMCID PMC3528484.",
    sep = " "
  )
  vignette <- "Arievich_2012_glycopyrronium"

  units <- list(
    time = "day (placeholder; a steady-state landmark dose-response with no time dimension)",
    dosing = "ug/day (total daily glycopyrronium bromide dose supplied as the DOSE_GLYCOPYRRONIUM_UGD covariate; the model consumes no rxode2 dose events)",
    concentration = "L (placebo-adjusted change in peak FEV1, a lung volume rather than a drug concentration)"
  )

  covariateData <- list(
    DOSE_GLYCOPYRRONIUM_UGD = list(
      description = "Total daily inhaled glycopyrronium bromide dose",
      units = "ug/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "'dose represents total daily dose' (Arievich 2012 Eq. 1). The trial",
        "randomised 12.5, 25, 50 and 100 ug once daily and 12.5, 25 and 50 ug",
        "twice daily, i.e. total daily doses of 12.5-100 ug/day; set to 0 for",
        "placebo, which makes the drug term exactly 0. The back-solved",
        "parameters are supported only over the studied 12.5-100 ug/day range."
      ),
      source_name = "dose (Arievich 2012 Eq. 1)"
    ),
    REGI_BID = list(
      description = "Twice-daily regimen indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (once-daily regimen)",
      notes = paste(
        "I_BID of Arievich 2012 Eq. (1): ED50 is divided by theta^I_BID, so the",
        "twice-daily ED50 in total daily dose is ED50 / theta. In the trial the",
        "once-daily arms took placebo in the evening to keep the regimens",
        "blinded. A given total daily dose given twice daily is half that",
        "amount per administration."
      ),
      source_name = "I_BID (Arievich 2012 Eq. 1)"
    )
  )

  covariatesDataExcluded <- list(
    FEV1_BL = list(
      description = "Period-baseline FEV1",
      units = "L",
      type = "continuous",
      notes = paste(
        "Every candidate model was adjusted for the period-baseline FEV1, the",
        "two components of ipratropium reversibility (FEV1 before and 45 min",
        "after ipratropium bromide), smoking status, baseline inhaled",
        "corticosteroid use and period as fixed effects (Statistical",
        "analyses; Appendix 2 'Covariate adjustment'). None of the",
        "coefficients is printed, and the reported results are placebo-",
        "adjusted, so these adjustments are not encoded."
      )
    ),
    SMOKE_CURRENT = list(
      description = "Current smoker indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Adjustment covariate of every candidate model (current versus",
        "ex-smoker); coefficient not printed, not encoded. See FEV1_BL."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 385,
    n_studies = 1,
    age_range = "40-81 years (mean 61.2)",
    sex_female_pct = 35.0,
    disease_state = paste(
      "Moderate-to-severe COPD: post-bronchodilator FEV1 >= 30% and < 80% of",
      "predicted (mean 53%) and FEV1/FVC < 0.7, smoking history >= 10",
      "pack-years, symptomatic during run-in"
    ),
    dose_range = paste(
      "Placebo or inhaled glycopyrronium bromide 12.5, 25, 50 or 100 ug once",
      "daily or 12.5, 25 or 50 ug twice daily for 28 days per period"
    ),
    regions = "50 centres in Belgium, Germany, Hungary, India, the Netherlands, Poland, Romania, Spain and the USA",
    notes = paste(
      "Double-blind, randomised, eight-treatment, two-period balanced",
      "incomplete block dose-finding trial (NCT01119950, April-December",
      "2010): each patient received two of the eight treatments for 28 days",
      "each, separated by a 7-day washout. 385 patients randomised and",
      "treated (modified ITT), 341 completed; 87-96 evaluable patients per",
      "treatment (Results; Table 1). The dose-response analysis used",
      "spirometry from days 1, 7, 14 and 28; pharmacodynamic steady state",
      "was reached by day 7."
    )
  )

  paper_specific_compartments <- c("FEV1cfb")

  ini({
    # Arievich 2012 Eq. (1) (Statistical analyses; Appendix 2):
    #
    #   effect = Emax * dose^gamma / ((ED50 / theta^I_BID)^gamma + dose^gamma)
    #
    # with dose the total daily dose, a common Emax for both regimens and the
    # twice-daily regimen acting only on potency. The paper reports
    # model-averaged steady-state predictions, not parameter estimates:
    # Results, section 'Secondary endpoint: peak FEV1 at Day 28'.
    # Peak FEV1 is not in Table 2; the Results text prints three regimens -- 50
    # ug once daily 168 mL (82% of Emax), 25 ug twice daily 156 mL (76%) and
    # 12.5 ug twice daily 126 mL (61%). The three values were back-solved by the
    # maintainers as the least-squares fit of Eq. (1) with gamma = 1 to those
    # six numbers, weighted by their printing precision; the fit reproduces
    # every printed value to within 0.2 mL and 0.3 percentage points. With a
    # single once-daily regimen the Hill exponent is not identifiable, so it is
    # fixed at 1, the value the paper itself used for its per-timepoint steady-
    # state analyses (Statistical analyses, last paragraph). The once-daily ED50
    # rests on the one 50 ug once-daily value.
    # Emax is also pinned on its own by the ratio of the two rows
    # (absolute increase / % of maximum). The validation vignette re-derives
    # every value from the printed numbers.
    lemax <- log(0.2054); label("Maximum placebo-adjusted increase Emax, common to both regimens (L)") # back-solved by the maintainers from 'peak FEV1' Results text (not a printed value)
    led50 <- log(11.09); label("Total daily dose giving half of Emax on the once-daily regimen, ED50 (ug/day)") # back-solved by the maintainers from 'peak FEV1' Results text (not a printed value)
    cov_regi_bid_ed50 <- 0.7021; label("Relative potency theta of the twice-daily regimen; ED50 is divided by theta when REGI_BID = 1 (unitless)") # back-solved by the maintainers from 'peak FEV1' Results text (not a printed value)
    lhill <- fixed(log(1)); label("Hill exponent gamma of the dose-response (unitless)") # fixed at 1 by the maintainers: not identifiable from the three printed peak-FEV1 regimens (see the comment above)
    # No residual error, placebo response or random effect is reported for the
    # model-averaged prediction; the output is the typical placebo-adjusted
    # response, and a zero residual SD keeps simulation deterministic.
    addSd_FEV1cfb <- fixed(0); label("Additive residual SD on the placebo-adjusted FEV1 change; not reported (L)") # not reported in the source; see the vignette Assumptions and deviations
  })

  model({
    emax <- exp(lemax)
    ed50 <- exp(led50) / cov_regi_bid_ed50^REGI_BID
    hill <- exp(lhill)
    FEV1cfb <- emax * DOSE_GLYCOPYRRONIUM_UGD^hill /
      (ed50^hill + DOSE_GLYCOPYRRONIUM_UGD^hill)
    FEV1cfb ~ add(addSd_FEV1cfb)
  })
}
