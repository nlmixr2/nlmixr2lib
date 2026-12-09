Srivastava_2021_cefazolin_hfs <- function() {
  description <- paste(
    "In vitro (intracellular hollow fiber system model of tuberculosis).",
    "Inhibitory sigmoid Emax exposure-response model of cefazolin, with",
    "avibactam held at 15 mg/L, against intracellular Mycobacterium",
    "tuberculosis H37Ra in THP-1 monocytes, driven by the percentage of the",
    "dosing interval the cefazolin concentration stays above the MIC",
    "(%T>MIC; Srivastava 2021 Figure 4A and Table 3). One fit per sampling",
    "day (days 3, 7, 10, 14, 21 and 28), the day chosen from the simulation",
    "time in days. The paper prints only the across-day mean and SD of EC50",
    "and the Hill coefficient (Table 3); the per-day E0, Emax, EC50 and Hill",
    "coefficients were digitised by the maintainers from the fitted curves",
    "of Figure 4A and reproduce the Table 3 means and SDs. Algebraic model",
    "with no ODE: exposure enters as a covariate. No residual error was",
    "reported, so addSd is fixed at 0. Companion of the paediatric PK prior",
    "Srivastava_2021_cefazolin."
  )
  reference <- paste(
    "Srivastava S, Gumbo T, Thomas T. Repurposing cefazolin-avibactam for",
    "the treatment of drug resistant Mycobacterium tuberculosis. Front",
    "Pharmacol. 2021;12:776969. doi:10.3389/fphar.2021.776969.",
    "Per-day curves digitised from Figure 4A; across-day EC50 and Hill",
    "summaries from Table 3; MIC from Results."
  )
  vignette <- "Srivastava_2021_cefazolin"
  units <- list(
    time = "day (sampling day of the hollow fiber study; the Emax fit is selected by day)",
    dosing = "percent (cefazolin %T>MIC, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("FTMIC_CEFAZOLIN")

  covariateData <- list(
    FTMIC_CEFAZOLIN = list(
      description = "Percentage of the dosing interval during which the cefazolin concentration exceeds the MIC (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Srivastava 2021 calculated %T>MIC from the one-compartment model of the hollow-fiber central-compartment concentrations against the H37Ra cefazolin MIC of 2 mg/L (with 15 mg/L avibactam). Percent scale (0-100), the scale of the fitted EC50 (Figure 4A x-axis). Exposures tested: 0, 38, 40, 46, 58, 75 and 100%. Set to 0 for non-treated controls.",
      source_name = "%TMIC, 'Cefazolin %TMIC' (Figure 4A x-axis, Table 3)"
    )
  )

  population <- list(
    species = "in vitro (intracellular hollow fiber system model of tuberculosis, HFS-TB; Mycobacterium tuberculosis H37Ra, ATCC 25177, in THP-1 monocytes)",
    n_subjects = 12L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Ra (ATCC 25177); cefazolin MIC 64 mg/L alone and 2 mg/L with 15 mg/L avibactam",
    system = paste(
      "Twelve hollow fiber units, each with 20 mL of H37Ra-infected THP-1",
      "monocytes (intended multiplicity of infection 1:1) in the peripheral",
      "compartment, in RPMI-1640 with 2% fetal bovine serum. Cefazolin was",
      "infused into the central compartment once or twice daily for 28 days",
      "to mimic a 2-h human half-life (measured half-life in the system 3.21",
      "+/- 0.84 h), with exposures from 0 (non-treated control) to 100%",
      "T>MIC. Avibactam was added to the circulating medium at a constant 15",
      "mg/L. Peripheral compartments were cultured on Middlebrook 7H10 agar",
      "on days 3, 7, 10, 14, 21 and 28."
    ),
    disease_state = "in vitro model of intracellular tuberculosis",
    dose_range = "cefazolin exposures of 0 to 100% T>MIC (once- and twice-daily schedules) with avibactam 15 mg/L constant",
    notes = paste(
      "The paper fitted the inhibitory sigmoid Emax model to the CFU/mL on",
      "each sampling day (GraphPad Prism) and reports the mean, SD, SEM and",
      "95% CI of the six per-day EC50 and Hill estimates (Table 3); %T>MIC",
      "was the index retained. Twice-daily exposures similar to once-daily",
      "ones were pooled in the figures. No cefazolin-resistant colonies grew",
      "on 3x MIC agar, so the model has no resistant subpopulation."
    )
  )

  ini({
    # log_cfu = e0 - emax * TMIC^hill / (TMIC^hill + ec50^hill), TMIC in %.
    # Not tabulated per day in Srivastava 2021: each day's four parameters
    # come from a least-squares fit by the maintainers to the pixels of that
    # day's curve in Figure 4A (axes calibrated on the printed ticks; columns
    # under the data symbols excluded). Their across-day mean and SD are
    # EC50 38.90 and 3.00 (Table 3: 38.9 and 2.98) and Hill 7.53 and 1.75
    # (Table 3: 7.53 and 1.72).
    le0_d3 <- log(5.66)
    label("Day 3 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, Day 3 curve
    lemax_d3 <- log(1.37)
    label("Day 3 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, Day 3 curve
    lec50_d3 <- log(36.29)
    label("Day 3 %T>MIC at half-maximal effect EC50 (percent)") # Digitised by the maintainers from Figure 4A, Day 3 curve
    hill_d3 <- 4.45
    label("Day 3 Hill coefficient H (unitless)") # Digitised by the maintainers from Figure 4A, Day 3 curve

    le0_d7 <- log(6.92)
    label("Day 7 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 7 curve
    lemax_d7 <- log(2.85)
    label("Day 7 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 7 curve
    lec50_d7 <- log(35.71)
    label("Day 7 %T>MIC at half-maximal effect EC50 (percent)") # Digitised by the maintainers from Figure 4A, day 7 curve
    hill_d7 <- 8.40
    label("Day 7 Hill coefficient H (unitless)") # Digitised by the maintainers from Figure 4A, day 7 curve

    le0_d10 <- log(6.48)
    label("Day 10 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 10 curve
    lemax_d10 <- log(2.64)
    label("Day 10 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 10 curve
    lec50_d10 <- log(38.61)
    label("Day 10 %T>MIC at half-maximal effect EC50 (percent)") # Digitised by the maintainers from Figure 4A, day 10 curve
    hill_d10 <- 7.08
    label("Day 10 Hill coefficient H (unitless)") # Digitised by the maintainers from Figure 4A, day 10 curve

    # Day 14: only the plateau left of 38% T>MIC is unobstructed; the lower
    # plateau lies under the day 10 curve, so Emax = 6.82 - 3.84. EC50 and H
    # are the values that make the six-day means equal Table 3 (38.9, 7.53);
    # they reproduce the visible day 14 pixels at 32-38% T>MIC within 0.04.
    le0_d14 <- log(6.82)
    label("Day 14 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 14 curve
    lemax_d14 <- log(2.98)
    label("Day 14 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Figure 4A: day 14 E0 6.82 minus the shared lower plateau 3.84 of the day 10 curve
    lec50_d14 <- log(38.18)
    label("Day 14 %T>MIC at half-maximal effect EC50 (percent)") # Table 3 mean EC50 38.9 x 6 minus the other five digitised days
    hill_d14 <- 7.25
    label("Day 14 Hill coefficient H (unitless)") # Table 3 mean H 7.53 x 6 minus the other five digitised days

    le0_d21 <- log(7.77)
    label("Day 21 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 21 curve
    lemax_d21 <- log(3.43)
    label("Day 21 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 21 curve (lower plateau under the Day 3 curve)
    lec50_d21 <- log(40.86)
    label("Day 21 %T>MIC at half-maximal effect EC50 (percent)") # Digitised by the maintainers from Figure 4A, day 21 curve
    hill_d21 <- 9.44
    label("Day 21 Hill coefficient H (unitless)") # Digitised by the maintainers from Figure 4A, day 21 curve

    le0_d28 <- log(7.39)
    label("Day 28 drug-free bacterial burden E0 (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 28 curve
    lemax_d28 <- log(3.22)
    label("Day 28 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Digitised by the maintainers from Figure 4A, day 28 curve
    lec50_d28 <- log(43.75)
    label("Day 28 %T>MIC at half-maximal effect EC50 (percent)") # Digitised by the maintainers from Figure 4A, day 28 curve
    hill_d28 <- 8.56
    label("Day 28 Hill coefficient H (unitless)") # Digitised by the maintainers from Figure 4A, day 28 curve

    # Table 3 gives r^2-type summaries only; no residual SD was reported.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL (not reported)") # Srivastava 2021 reports no residual SD or standard errors for the per-day fits
  })

  model({
    # Each sampling day has its own fit, chosen from the simulation time in
    # days with midpoints between sampling days as cut points; predictions
    # are meaningful only at t = 3, 7, 10, 14, 21 and 28.
    is_d3 <- (t < 5)
    is_d7 <- (t >= 5) * (t < 8.5)
    is_d10 <- (t >= 8.5) * (t < 12)
    is_d14 <- (t >= 12) * (t < 17.5)
    is_d21 <- (t >= 17.5) * (t < 24.5)
    is_d28 <- (t >= 24.5)

    e0 <- is_d3 * exp(le0_d3) + is_d7 * exp(le0_d7) + is_d10 * exp(le0_d10) + is_d14 * exp(le0_d14) + is_d21 * exp(le0_d21) + is_d28 * exp(le0_d28)
    emax <- is_d3 * exp(lemax_d3) + is_d7 * exp(lemax_d7) + is_d10 * exp(lemax_d10) + is_d14 * exp(lemax_d14) + is_d21 * exp(lemax_d21) + is_d28 * exp(lemax_d28)
    ec50 <- is_d3 * exp(lec50_d3) + is_d7 * exp(lec50_d7) + is_d10 * exp(lec50_d10) + is_d14 * exp(lec50_d14) + is_d21 * exp(lec50_d21) + is_d28 * exp(lec50_d28)
    hill <- is_d3 * hill_d3 + is_d7 * hill_d7 + is_d10 * hill_d10 + is_d14 * hill_d14 + is_d21 * hill_d21 + is_d28 * hill_d28

    # PK/PD index %T>MIC (percent, 0-100).
    tmic <- FTMIC_CEFAZOLIN

    log_cfu <- e0 - emax * tmic^hill / (tmic^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
