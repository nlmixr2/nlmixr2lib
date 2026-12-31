Shet_2016_hiv1c_viral_decay <- function() {
  description <- paste(
    "Bi-exponential viral-decay model of plasma HIV-1 RNA in adults with",
    "HIV-1 subtype C infection starting first-line combination antiretroviral",
    "therapy (2 NRTIs + 1 NNRTI) with >95% adherence (Shet 2016, Equation 7).",
    "Under a quasi-steady state for free virus and maximal drug efficacy, the",
    "viral load is V(t) = A exp(-eps delta t) + B exp(-eps_M delta_M t), where",
    "A and B are the baseline viral loads produced by productively infected",
    "and long-lived infected cells and delta, delta_M their loss rates; delta",
    "is fixed to 1/day and eps = eps_M = 1. The authors fitted Equation 7 to",
    "each patient separately (MATLAB LSQCURVEFIT) and printed no population",
    "model, so the typical values and the 3 x 3 log-scale covariance on A, B",
    "and delta_M are a two-stage summary computed by the maintainers from the",
    "112 non-outlier individual fits in Supplemental Table 6 (geometric means",
    "and the empirical covariance of the log estimates). The paper's own",
    "summary is delta_M = 0.030 +/- 0.014 /day (mean +/- SD, n = 112). The",
    "baseline infected-cell counts T0* = A c / (N delta) and",
    "M0* = B c / (N delta_M) are returned as derived outputs using the HIV-1B",
    "constants N = 50,000 virions/cell and c = 23/day. No dosing events; time",
    "is days since the start of therapy and the solution describes the",
    "on-treatment decline only. The residual error is not reported and is",
    "fixed to 0.",
    sep = " "
  )
  reference <- paste(
    "Shet A, Nagaraja P, Dixit NM. Viral Decay Dynamics and Mathematical",
    "Modeling of Treatment Response: Evidence of Lower in vivo Fitness of",
    "HIV-1 Subtype C. J Acquir Immune Defic Syndr. 2016;73(3):245-251.",
    "doi:10.1097/QAI.0000000000001101.",
    "Model equations 6-7 from the main text (Methods); individual-patient",
    "estimates from Supplemental Digital Content 6 (Table).",
    sep = " "
  )
  vignette <- "Shet_2016_hiv1c_viral_decay"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; treatment acts with constant maximal efficacy from time 0, the start of therapy)",
    concentration = "copies/mL for viral_load; log10(copies/mL) for log10_viral_load; cells/uL for the derived baseline infected-cell counts"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 1L,
    age_range = NA_character_,
    age_mean = "36.7 years (SD 8.2) in the full cohort of 257; not reported for the 112-patient analysis subset",
    sex_female_pct = 40,
    race_ethnicity = "South Indian (Bangalore, India)",
    disease_state = "Chronic HIV-1 subtype C infection, ART-naive, baseline CD4+ T-cell count > 100 cells/uL (105-427 cells/uL in the analysis subset), no primary drug resistance.",
    dose_range = "First-line fixed-dose combination ART: zidovudine or tenofovir with lamivudine, plus nevirapine or efavirenz.",
    regions = "India",
    notes = paste(
      "257 patients started ART in 2010-2011 at St John's Medical College,",
      "Bangalore (median baseline viral load 5.7 log10 copies/mL, median CD4",
      "165 cells/mm3; 60% men). 116 met the modelling criteria (no primary",
      "resistance, CD4 > 100, detectable at week 4, no rebound, >95% pill-count",
      "adherence); 4 with long-lived-cell lifespan > 180 days were treated as",
      "outliers, leaving 112. Viral load at day 0 and weeks 4, 12 and 24 (until",
      "first undetectable, LOD 150 copies/mL); 67 of 112 were undetectable by",
      "week 12. The sex percentage refers to the full cohort of 257."
    )
  )

  ini({
    # Pre-exponential constants of Equation 7 (copies/mL). Two-stage summary of
    # Supplemental Table 6 (n = 112 non-outliers): geometric mean of the
    # 'A - (best fit)' and 'B - (best fit)' columns.
    lvirus0_productive <- log(549228)
    label("Baseline viral load from productively infected cells, A = N delta T0*/c (copies/mL)") # Table S6 'A' column, geometric mean over n = 112 (median 525,900); computed by the maintainers
    lvirus0_long_lived <- log(2641)
    label("Baseline viral load from long-lived infected cells, B = N delta_M M0*/c (copies/mL)") # Table S6 'B' column, geometric mean over n = 112 (median 2,148); computed by the maintainers

    # Loss rates of infected cells (1/day)
    lkdeath_infected <- fixed(log(1))
    label("Loss rate of productively infected cells delta; sets the first-phase slope (1/day)") # Methods 'Model Fitting to Patient Data': delta assumed 1 per day (Refs 23-24), not estimated
    lkdeath_infected_long_lived <- log(0.02716)
    label("Loss rate of long-lived infected cells delta_M; sets the second-phase slope (1/day)") # Table S6 'deltaM (best fit)' column, geometric mean over n = 112; Results print 0.030 +/- 0.014 /day (arithmetic mean +/- SD)

    # Drug efficacy (Methods: eps = eps_M ~ 1 under >95% adherence; Results:
    # sensitivity analysis after Wein et al replaces delta, delta_M by
    # eps delta, eps_M delta_M with eps = eps_M = 0.7)
    efficacy <- fixed(1)
    label("Treatment efficacy in blocking infection of target CD4+ T cells eps (fraction)") # Methods 'Viral Load Decline During Therapy': eps = eps_M ~ 1 for >95% adherence
    efficacy_long_lived <- fixed(1)
    label("Treatment efficacy in blocking infection of long-lived cells eps_M (fraction)") # Methods 'Viral Load Decline During Therapy': eps = eps_M ~ 1 for >95% adherence

    # HIV-1B constants used to convert A and B to baseline infected-cell counts
    n_burst <- fixed(50000)
    label("Viral burst size N (virions/cell)") # Methods 'Basic Reproductive Ratio and Critical Efficacy': N = 50,000 virions per cell (Ref 26)
    lkel_virus <- fixed(log(23))
    label("Free-virion clearance rate constant c (1/day)") # Methods 'Basic Reproductive Ratio and Critical Efficacy': c = 23/d (Ref 27)

    # Between-subject variability: empirical covariance of
    # (log A, log B, log delta_M) across the 112 non-outlier individual fits of
    # Table S6, computed by the maintainers. Correlations: r(A, B) = 0.611,
    # r(A, delta_M) = 0.538, r(B, delta_M) = 0.862.
    etalvirus0_productive + etalvirus0_long_lived + etalkdeath_infected_long_lived ~ c(
      1.6071,
      0.99964, 1.6662,
      0.34114, 0.55711, 0.25050
    )

    # Residual error: not reported (individual least-squares fits); the scale
    # of the LSQCURVEFIT objective is not stated.
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HIV-1 RNA (log10 copies/mL)") # not reported in the paper
  })

  model({
    virus0_productive <- exp(lvirus0_productive + etalvirus0_productive)
    virus0_long_lived <- exp(lvirus0_long_lived + etalvirus0_long_lived)
    kdeath_infected <- exp(lkdeath_infected)
    kdeath_infected_long_lived <- exp(lkdeath_infected_long_lived + etalkdeath_infected_long_lived)
    kel_virus <- exp(lkel_virus)

    # Equation 7, with the Wein et al efficacy scaling of the two slopes
    # (eps = eps_M = 1 recovers the printed form).
    viral_load <- virus0_productive * exp(-efficacy * kdeath_infected * t) +
      virus0_long_lived * exp(-efficacy_long_lived * kdeath_infected_long_lived * t)

    # Baseline infected-cell counts (Methods: A = N delta T0*/c,
    # B = N delta_M M0*/c); copies/mL -> cells/uL by the factor 1/1000.
    infected0 <- virus0_productive * kel_virus / (n_burst * kdeath_infected) / 1000
    infected0_long_lived <- virus0_long_lived * kel_virus / (n_burst * kdeath_infected_long_lived) / 1000
    frac_productive0 <- infected0 / (infected0 + infected0_long_lived)
    lifespan_long_lived <- 1 / kdeath_infected_long_lived

    log10_viral_load <- log10(viral_load)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
