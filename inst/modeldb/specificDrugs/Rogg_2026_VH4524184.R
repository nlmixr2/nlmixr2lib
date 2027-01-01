Rogg_2026_VH4524184 <- function() {
  description <- paste(
    "Static exposure-response Emax model relating the observed steady-state",
    "minimum plasma concentration (Cmin, day 7/10) of the third-generation",
    "HIV-1 integrase strand transfer inhibitor VH4524184 (VH-184; no INN",
    "assigned) to the change from baseline in plasma HIV-1 RNA after 10 days",
    "of oral monotherapy (10, 50 or 300 mg on days 1, 4 and 7) in",
    "antiretroviral-naive adults with HIV-1 (proof-of-concept phase 2a trial",
    "NCT06214052, Rogg 2026). The model is",
    "d_viral_load = e0 - emax * CTROUGH / (ec50 + CTROUGH), a simple",
    "(hyperbolic, Hill coefficient 1) Emax model with E0 fixed at 0,",
    "Emax = 2.54 log10 copies/mL (printed as -2.54) and EC50 = 0.099 ug/mL.",
    "There is no structural pharmacokinetic component (the paper's PK",
    "analysis is noncompartmental only) and no between-subject random effect;",
    "the residual error is not reported, so addSd is fixed at 0 and the model",
    "returns the typical (population-mean) response.",
    sep = " "
  )

  reference <- paste(
    "Rogg L, Nunez SA, Mingrone MV, Domingo P, Rolle CP, Guerri-Fernandez R,",
    "Estrada V, Lopez M, Hanan N, Ghita GL, Jeffrey JL, Underwood M,",
    "Castillo-Mancilla JR, Halliday F, Ezeadi E, Gartland M.",
    "Proof-of-Concept Phase 2a Trial of VH4524184: An Emerging",
    "Third-Generation Integrase Strand Transfer Inhibitor With an Enhanced",
    "Resistance Profile. Clin Infect Dis. 2026;83(4):e819-e825.",
    "doi:10.1093/cid/ciag357.",
    "PMID 42283218; PMCID PMC13715974. The Emax form is in Methods",
    "'Statistical and Exposure-Response Analysis'; the final model choice",
    "(Hill coefficient = 1, E0 = 0) and the Cmin-based estimates are in",
    "Results 'Pharmacokinetics and Exposure-Response Analysis' and Figure 3.",
    sep = " "
  )

  vignette <- "Rogg_2026_VH4524184"

  units <- list(
    time = "day",
    dosing = "not applicable (static exposure-response model; VH4524184 exposure enters through the covariate CTROUGH rather than through rxode2 dose events)",
    concentration = "log10 copies/mL (the modelled observation d_viral_load is the change from baseline in plasma HIV-1 RNA through day 10, NOT a drug concentration; the driving covariate CTROUGH is in ug/mL)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed steady-state (day 7/10) minimum plasma VH4524184 concentration (Cmin), per subject. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL (not unbound) plasma VH4524184 from noncompartmental analysis (WinNonlin 8.3) of the observed concentrations, a MEASURED value, not an empirical-Bayes prediction.",
        "Landmark: steady state on day 7/10 of every-3-day (Q3D) oral dosing on days 1, 4 and 7. The paper distinguishes Cmin (minimum observed concentration) from Ctau (concentration at the end of the dosing interval); Cmin is the metric of the final model, chosen for its relevance to long-acting injectable development.",
        "Day 7 Cmin geometric mean (%CVb) from Table 2: 0.1 (66.1) at 10 mg, 0.5 (59.7) at 50 mg and 2.9 (184.1) at 300 mg; the corresponding Ctau are 0.1 (62.5), 0.5 (59.0) and 1.2 (42.2) ug/mL. The 300 mg Cmin geometric mean exceeding its Ctau, with a 184% CV, is not explained in the source.",
        "PLACEBO subjects would carry CTROUGH = 0, which with E0 = 0 predicts no change; whether the 3 placebo participants entered the fit is not stated in the text."
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "19-60 years (median 32; all 22 enrolled, Table 1)",
    sex_female_pct = 100 * 3 / 22,
    race_ethnicity = c(
      White = 68,
      `American Indian or Alaska Native` = 14,
      `Black or African American` = 14,
      Asian = 5
    ),
    disease_state = "HIV-1 infection, antiretroviral-naive, plasma HIV-1 RNA at least 3000 copies/mL and CD4+ count at least 200 cells/mm^3 at screening; dose-group mean baseline HIV-1 RNA 4.32-5.00 log10 copies/mL (Table 1)",
    dose_range = "VH4524184 10, 50 or 300 mg orally on days 1, 4 and 7 (every 3 days), or matching placebo; standard-of-care combination ART from day 10",
    regions = "Argentina, Canada, Italy, Spain and United States (14 centres)",
    endpoint = "change from baseline in plasma log10 HIV-1 RNA through day 10 (Methods: maximum change from baseline; Results: reduction from baseline to day 10)",
    notes = paste(
      "22 participants were randomised (VH4524184 10 mg n = 6, 50 mg n = 6,",
      "300 mg n = 7, placebo n = 3); 19 were male (86%) and 59% were of",
      "Hispanic or Latin American ethnicity. One 300 mg participant with a",
      "baseline HIV-1 RNA of 838 copies/mL was excluded from the Emax analysis",
      "(Figure 3 footnote), leaving 18 VH4524184 recipients; n_subjects counts",
      "those. Mean BMI 23.6 kg/m^2 (SD 2.4)."
    )
  )

  ini({
    # Rogg 2026 Results, 'Pharmacokinetics and Exposure-Response Analysis':
    # "best described with a simple Emax model (Hill coefficient = 1; E0 = 0)
    # ... Using the Cmin exposure metric, the estimated Emax maximum HIV-1
    # RNA decline after 10 days of VH-184 monotherapy was -2.54 log10
    # copies/mL, and the EC50 was 0.099 ug/mL." The minus sign of the printed
    # Emax is carried explicitly in model() so that emax is positive and can
    # be log-transformed.
    e0 <- fixed(0)
    label("Change from baseline in plasma HIV-1 RNA at zero VH4524184 exposure, E0 (log10 copies/mL)") # Results: 'E0 = 0' (fixed in the final simple Emax model)
    lemax <- log(2.54)
    label("Maximum VH4524184-attributable decline in plasma HIV-1 RNA, Emax (log10 copies/mL)") # Results: Emax = -2.54 log10 copies/mL (Cmin metric); also Discussion
    lec50 <- log(0.099)
    label("Steady-state Cmin producing half of Emax, EC50 (ug/mL)") # Results: EC50 = 0.099 ug/mL (Cmin metric); also Discussion

    # Residual error is not reported anywhere in the article or its
    # supplement. Fixed to 0: the model returns the typical response only.
    addSd <- fixed(0)
    label("Additive residual SD on the change in HIV-1 RNA (log10 copies/mL)") # not reported in the source; fixed to 0
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Simple Emax model, Hill coefficient 1; negative values are declines.
    d_viral_load <- e0 - emax * CTROUGH / (ec50 + CTROUGH)

    d_viral_load ~ add(addSd)
  })
}
