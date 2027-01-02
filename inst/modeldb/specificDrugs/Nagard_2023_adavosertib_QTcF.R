Nagard_2023_adavosertib_QTcF <- function() {
  description <- paste(
    "Prespecified linear mixed-effects concentration-QTc model for the Wee1",
    "kinase inhibitor adavosertib (AZD1775) in 21 adults with advanced solid",
    "tumors (NCT03333824 part B) receiving 225 mg twice daily on days 1-2 and",
    "once on day 3. The endpoint is the time-matched change from the day -1",
    "baseline in the Fridericia-corrected QT interval (DeltaQTcF, ms):",
    "DeltaQTcF = e0 + cov_day1_e0 * (1 - DAY2) + slope * CP_ADAVOSERTIB_NGML,",
    "with intercept -2.4 ms (day 3 level), day 1 effect -1.6 ms and slope",
    "0.005 ms/(ng/mL) (P = 0.27, 95% CI includes 0). The random effects and",
    "residual SD were not reported, so this is a typical-value model. PD-only:",
    "the adavosertib plasma concentration is supplied as the time-varying",
    "covariate CP_ADAVOSERTIB_NGML (ng/mL; the paper reports concentrations in",
    "nM, 1 ng/mL = 1.9976 nM).",
    sep = " "
  )

  reference <- paste(
    "Nagard M, Ah-See M-L, Strauss J, Wise-Draper T, Safran HP, Nadeau L,",
    "Edenfield WJ, Lewis LD, Rekic D, Dota C, Ottesen LH, Li Y, Mugundu GM.",
    "Adavosertib (AZD1775) does not prolong the QTc interval in patients with",
    "advanced solid tumors: a phase I open-label study. Cancer Chemother",
    "Pharmacol. 2023;92(2):141-150.",
    "doi:10.1007/s00280-023-04555-2.",
    sep = " "
  )

  vignette <- "Nagard_2023_adavosertib"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external adavosertib plasma-concentration covariate)",
    concentration = "(observation QTcF is the time-matched CHANGE FROM the day -1 BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_ADAVOSERTIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_ADAVOSERTIB_NGML = list(
      description = "Adavosertib plasma concentration of the PK sample paired with each triplicate ECG, supplied as a time-varying covariate (ng/mL).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper reports every concentration in nM (Table 2, Figure 2 axis, Supplementary Table S4) but the Supplementary Table S1 slope is per ng/mL: Figure 2's fitted line and the Table 2 predictions rise by 1.6 ms over the 749 nM between the day 1 and day 3 geometric-mean Cmax values, i.e. 0.00225 ms/nM = 0.0045 ms/(ng/mL), which rounds to the printed 0.005; read per nM, the printed slope would raise the prediction by 3.7 ms over the same span.",
        "Convert with the adavosertib molar mass 500.6 g/mol (C27H32N8O2): ng/mL = nM * 500.6 / 1000. Geometric-mean Cmax 712.8 nM (356.8 ng/mL) on day 1 and 1462 nM (731.9 ng/mL) on day 3 (Table 2).",
        "Observed concentrations ranged 4-2000 nM (Results). Set to 0 for drug-free records."
      ),
      source_name = "adavosertib plasma concentration (nM in the paper)"
    ),
    DAY2 = list(
      description = "Study-day indicator: 1 = the ECG belongs to day 3 (the single 225 mg dose after 2 days of twice-daily dosing, including its 24 h record on day 4), 0 = the ECG belongs to day 1 (the first dose).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (day 1, the first dose)",
      notes = paste(
        "ECG and PK were collected on days 1 and 3 only, so DAY2 (day 2 or later) separates the two analysis days exactly.",
        "Supplementary Table S1 lists one 'Day' coefficient (-1.6 ms) with the intercept (-2.4 ms). The model applies the -1.6 ms to day 1, i.e. day 3 is the reference level, as a SAS class variable with its last level as reference does; the observed day means of Supplementary Table S2 discriminate the two codings (see the vignette).",
        "Table 2 and Figure 2 print one line for both days at the day 1 level (DAY2 = 0): -4.0 ms + slope * concentration."
      ),
      source_name = "Day (day 1 / day 3)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "41-74 years (median 61, mean 59.3, SD 8.7)",
    weight_range = "46-103 kg (median 75.8)",
    sex_female_pct = 57.1,
    race_ethnicity = c(White = 81.0, Black = 14.3, Asian = 4.8),
    disease_state = paste(
      "Advanced (locally advanced or metastatic) solid tumors with no standard",
      "therapy; ECOG 0-1; baseline QTcF <= 450 ms. Primary sites pancreas,",
      "colon, ovary (3 each), lung, peritoneum (2 each) and 8 others."
    ),
    dose_range = paste(
      "Oral adavosertib 225 mg (3 x 75 mg capsules) twice daily at 12 h",
      "intervals on days 1-2 and once on day 3 (five doses), fasted, after",
      "granisetron 1 mg."
    ),
    regions = "USA (7 sites)",
    notes = paste(
      "NCT03333824 part B, open-label, non-randomized, no placebo or positive control.",
      "Triplicate digital ECGs at baseline (day -1, time-matched) and on days 1 and 3 pre-dose and 0.5, 1, 2, 3, 4, 6, 8, 12 and 24 h post-dose, each paired with a PK sample.",
      "All 21 patients were in the PD analysis set; 19 in the PK analysis set (gastrectomy and small-bowel resection excluded).",
      "BMI 17.5-36.9 kg/m2 (median 28.0). Table 1."
    )
  )

  ini({
    # Nagard 2023 Methods 'Concentration-QTc model' (Garnett et al. linear
    # mixed-effects model), fixed effects from Supplementary Table S1:
    #   DeltaQTcF = Intercept + Concentration * C + Day effect
    e0 <- -2.4
    label("Intercept on DeltaQTcF at zero concentration on day 3 (ms)")
    # Supplementary Table S1 'Intercept' = -2.4 (95% CI -6.2, 1.4), P = 0.21

    slope <- 0.005
    label("Concentration-DeltaQTcF slope; 95% CI includes 0 (ms/(ng/mL))")
    # Supplementary Table S1 'Concentration (linear model) slope' = 0.005 (95% CI -0.004, 0.01), P = 0.27

    cov_day1_e0 <- -1.6
    label("Shift in the DeltaQTcF intercept on day 1 relative to day 3 (ms)")
    # Supplementary Table S1 'Day' = -1.6 (95% CI -4.3, 1.0), P = 0.23

    # Random-effect variances and the residual SD of the linear mixed-effects
    # model are not reported (Supplementary Table S1 lists fixed effects only),
    # so the residual SD is fixed to 0 and there are no etas.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF, not reported (ms)")
  })

  model({
    e0_i <- e0 + cov_day1_e0 * (1 - DAY2)

    # Change from the time-matched day -1 baseline in QTcF (ms)
    QTcF <- e0_i + slope * CP_ADAVOSERTIB_NGML
    QTcF ~ add(addSd)
  })
}
