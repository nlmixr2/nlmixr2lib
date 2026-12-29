Hwang_2017_GSK3532795 <- function() {
  description <- paste(
    "Static exposure-response Emax model relating the observed steady-state",
    "24-hour trough plasma concentration (C24, day 10) of the second-generation",
    "HIV-1 maturation inhibitor GSK3532795 (formerly BMS-955176; no INN",
    "assigned) to the maximum change from baseline in plasma HIV-1 RNA between",
    "baseline and study discharge on day 24, in adults infected with HIV-1",
    "subtype B given 10 days of once-daily oral monotherapy (5-120 mg) or",
    "placebo in the fasted state (part A of the phase 2a study AI468002,",
    "Hwang 2017). The model is",
    "d_viral_load = e0 - emax * CTROUGH / (ec50 + CTROUGH),",
    "with e0 = -0.417 log10 copies/mL (placebo response), emax = 1.334",
    "log10 copies/mL and ec50 = 227.429 ng/mL, printed as the fitted equation",
    "on Figure 8 of the source; there is no Hill coefficient despite the",
    "paper's '3-parameter sigmoid Emax' wording. The predicted maximum",
    "decline at saturating exposure is 1.75 log10 copies/mL. Placebo subjects",
    "enter with CTROUGH = 0. There is no structural pharmacokinetic component",
    "(the paper's PK analysis is noncompartmental only) and no between-subject",
    "random effect; the additive residual SD of 0.57 log10 copies/mL is not",
    "printed in the source and was derived by the maintainers from the",
    "constant-width 5th-95th percentile band drawn on Figure 8.",
    sep = " "
  )

  reference <- paste(
    "Hwang C, Schurmann D, Sobotha C, Boffito M, Sevinsky H, Ray N, Ravindran P,",
    "Xiao H, Keicher C, Huser A, Krystal M, Dicker IB, Grasela D, Lataillade M.",
    "Antiviral activity, safety, and exposure-response",
    "relationships of GSK3532795, a second-generation human immunodeficiency",
    "virus type 1 maturation inhibitor, administered as monotherapy or in",
    "combination with atazanavir with or without ritonavir in a phase 2a",
    "randomized, dose-ranging, controlled trial (AI468002).",
    "Clin Infect Dis. 2017;65(3):442-452. doi:10.1093/cid/cix239.",
    "PMCID PMC5848258. The Emax form is in Methods 'Pharmacokinetics,",
    "Exposure-Response, and Statistical Analysis'; the fitted equation, the",
    "individual data and the 5th/95th percentile band are Figure 8.",
    sep = " "
  )

  vignette <- "Hwang_2017_GSK3532795"

  units <- list(
    time = "h",
    dosing = "not applicable (static exposure-response model; GSK3532795 exposure enters through the covariate CTROUGH rather than through rxode2 dose events)",
    concentration = "log10 copies/mL (the modelled observation d_viral_load is the MAXIMUM change from baseline in plasma HIV-1 RNA observed between baseline and day 24, i.e. each subject's nadir change, NOT a drug concentration; the driving covariate CTROUGH is in ng/mL)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed GSK3532795 plasma concentration 24 hours after the day-10 dose (C24), i.e. the steady-state trough of once-daily dosing, per subject. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL (not unbound) plasma GSK3532795 measured by a validated LC-MS method; a MEASURED value, not an empirical-Bayes prediction (Hwang 2017 Methods: 'C, observed plasma concentration at 24 hours value on day 10').",
        "Landmark: steady state on day 10 of once-daily dosing in the FASTED state (at least 10 hours) as monotherapy; the source's Figure 8 x-axis writes it 'Ctrough 24h'.",
        "Part A cohort C24 (%CV) from Table 3: 81.6 (23.1) at 5 mg, 138.8 (34.1) at 10 mg, 325.9 (19.4) at 20 mg, 713.1 (21.9) at 40 mg, 1150.4 (31.5) at 80 mg and 1289.0 (26.8) at 120 mg QD; the individual values in Figure 8 span about 0-1700 ng/mL.",
        "PLACEBO subjects carry CTROUGH = 0, which is how they enter the fit (Figure 8 plots them on the y-axis); set CTROUGH = 0 to simulate placebo.",
        "There is no compartmental PK model of GSK3532795 in the source; exposure rose less than dose-proportionally above 40 mg (power-model slope 0.914 for AUCtau), and was about 40-50% higher with atazanavir and food (part B), conditions under which this E-R model was not fitted."
      ),
      source_name = "C (C24, Ctrough 24h)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "18-55 years (inclusion criterion); part A dose-group medians 31.5-43.5 years (Table 1)",
    sex_female_pct = 100 * 1 / 60,
    race_ethnicity = c(White = 95.0, Black = 1.7, Other = 3.3),
    disease_state = "HIV-1 subtype B infection, plasma HIV-1 RNA at least 5000 copies/mL and CD4+ T-cell count at least 200 cells/uL; antiretroviral treatment-naive or treatment-experienced but protease-inhibitor and maturation-inhibitor naive; part A dose-group mean baseline HIV-1 RNA 3.7-4.0 log10 copies/mL",
    dose_range = "GSK3532795 5, 10, 20, 40, 80 or 120 mg once daily (8 per dose) or placebo (12) for 10 days as an oral suspension after an overnight fast",
    regions = "Germany and United Kingdom (part A); the study also enrolled in South Africa (part C)",
    endpoint = "maximum change from baseline in plasma log10 HIV-1 RNA between baseline and day 24 (study discharge)",
    notes = paste(
      "Part A of the 3-part phase 2a study AI468002 (Hwang 2017 Figure 2A,",
      "Table 1): 40 subjects randomised 4:1 within the 5-40 mg groups, and the",
      "80 and 120 mg groups added by protocol amendment, giving 48 on",
      "GSK3532795 and 12 on placebo, all completing the study. Part A was 59",
      "male / 1 female and 57 White, 1 Black, 2 other. The exposure-response",
      "analysis uses part A only; parts B (with atazanavir +/- ritonavir, fed,",
      "28 days) and C (subtype C, 40 or 120 mg) are not in the fit."
    )
  )

  ini({
    # Hwang 2017 Figure 8, fitted equation printed on the panel:
    #   Y = -0.417 - 1.334 * Ctrough / (227.429 + Ctrough)
    # The minus sign in front of Emax is carried explicitly in model() so
    # that emax is positive and can be log-transformed; E0 is a negative
    # placebo response and is kept on the natural scale.
    e0 <- -0.417
    label("Maximum change from baseline in plasma HIV-1 RNA at zero GSK3532795 exposure (placebo), E0 (log10 copies/mL)") # Figure 8 equation: E0 = -0.417
    lemax <- log(1.334)
    label("Maximum GSK3532795-attributable decline in plasma HIV-1 RNA below E0, Emax (log10 copies/mL)") # Figure 8 equation: -1.334 * C/(EC50 + C), i.e. Emax = 1.334 below E0
    lec50 <- log(227.429)
    label("Day-10 C24 producing half of Emax, EC50 (ng/mL)") # Figure 8 equation: EC50 = 227.429 ng/mL

    # Residual SD is not printed. Figure 8 draws the 5th and 95th percentiles
    # as dashed lines a constant distance from the fitted curve across the
    # whole exposure range; digitised by the maintainers at 0.926 above and
    # 0.951 below the curve (mean half-width 0.938 log10 copies/mL), so
    # SD = 0.938 / qnorm(0.95) = 0.570 for an additive normal residual.
    addSd <- 0.57
    label("Additive residual SD on the maximum change in HIV-1 RNA (log10 copies/mL)") # digitised from the Figure 8 5th-95th percentile band (half-width 0.938 / 1.645); not printed in the source
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Figure 8 equation; negative values are declines.
    d_viral_load <- e0 - emax * CTROUGH / (ec50 + CTROUGH)

    d_viral_load ~ add(addSd)
  })
}
