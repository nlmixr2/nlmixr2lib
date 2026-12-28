Patel_2022_CRS0540_hfs <- function() {
  description <- paste(
    "In vitro (hollow-fibre system model of disseminated Listeria",
    "monocytogenes, HFS-Lister, intracellular THP-1 monocytes, reference",
    "strain ATCC 15313). Exposure-response model for CRS0540 (CRS370540)",
    "monotherapy (Patel 2022): on each sampling day (Days 1 to 7) the total",
    "bacterial burden (log10 CFU/mL) is an inhibitory sigmoid Emax function",
    "of the free extracellular CRS0540 AUC0-24/MIC exposure (Table 2, Figure",
    "3b). The model is algebraic with no ODE: the day-specific parameter set",
    "is selected from the simulation time in days (cut points at 1.5, 2.5,",
    "3.5, 4.5, 5.5, and 6.5 days), and predictions are defined at Days 1-7.",
    "Exposure enters as the free daily AUC covariate AUC_CRS0540 divided by",
    "the strain MIC (1 mg/L). Day 1 had the highest R^2 (>0.99) and lowest",
    "AIC (-49.62) and defined the clinical target exposure EC80 = 36.40",
    "fAUC0-24/MIC. No residual SD was reported, so addSd is fixed at 0.",
    "Companion model: Patel_2022_CRS0540."
  )
  reference <- paste(
    "Patel S, Chapagain M, Mason C, Gingrich M, Athale S, Ribble W,",
    "Hoang T, Day J, Sun X, Jarvis T, Ochsner UA, Howe D, Gumbo T.",
    "Potency of the novel PolC DNA polymerase inhibitor CRS0540 in a",
    "disseminated Listeria monocytogenes intracellular hollow-fibre model.",
    "J Antimicrob Chemother. 2022;77(10):2876-2885.",
    "doi:10.1093/jac/dkac269. PMCID: PMC9525089. Inhibitory sigmoid Emax",
    "parameters from Table 2; observed HFS exposures from Table 1; strain",
    "MIC from Results."
  )
  vignette <- "Patel_2022_CRS0540"
  units <- list(
    time = "day",
    dosing = "mg*h/L (free CRS0540 AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("AUC_CRS0540")

  covariateData <- list(
    AUC_CRS0540 = list(
      description = "Free (unbound) CRS0540 area under the concentration-time curve over one 24 h dosing interval (AUC0-24) in the hollow-fibre central compartment",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Patel 2022 expresses exposure as free AUC0-24/MIC. The ratio is split",
        "into the absolute free AUC0-24 and the model parameter mic = 1 mg/L",
        "(the L. monocytogenes ATCC 15313 agar-dilution MIC; microbroth MIC",
        "0.5-1.0 mg/L), so the covariate equals the Figure 3b x-axis",
        "numerically. Observed HFS-Lister exposures (Table 1): 0, 1.8, 3.339,",
        "6.27, 12.2, 24.0, 54.8, and 106.0 mg*h/L. Set to 0 for non-treated",
        "controls. When linking from Patel_2022_CRS0540, pass the unbound",
        "plasma AUC0-24 (from Cu, 79% protein binding)."
      ),
      source_name = "Observed AUC0-24 (Table 1); Observed CRS0540 AUC0-24/MIC x MIC (Table 2, Figure 3b)"
    )
  )

  population <- list(
    species = "in vitro (hollow-fibre system, Listeria monocytogenes ATCC 15313 in THP-1 monocytes)",
    n_subjects = 16L,
    n_studies = 1L,
    organism = "Listeria monocytogenes ATCC 15313; CRS0540 MIC 1 mg/L by agar dilution (MHA + 5% horse blood + 20 mg/L beta-NAD, and BHI agar) and 0.5-1.0 mg/L by broth microdilution",
    system = paste(
      "Sixteen HFS-Lister units (cellulosic hollow-fibre cartridges, FiberCell",
      "Systems): eight regimens (non-treated control R1 plus seven daily",
      "CRS0540 doses R2-R8) in duplicate replicates. THP-1 human monocytes",
      "(10^6 cells) were co-incubated with 10^5 CFU/mL L. monocytogenes for",
      "1 h at 37 C, washed, and inoculated into the peripheral compartment",
      "circulating RPMI + 2% FBS. CRS0540 treatment began 1 h after",
      "inoculation and was dosed once daily for 7 days to mimic a 6.7 h human",
      "free-drug half-life (observed mean +/- SD: 7.84 +/- 0.50 h). Bacterial",
      "burden was quantified on Days 0-7 after lysing THP-1 cells with 0.5%",
      "Triton X-100 on BHI agar (total CFU) and BHI agar with 4x MIC",
      "(4 mg/L) CRS0540 (resistant colonies)."
    ),
    disease_state = "in vitro intracellular disseminated listeriosis model",
    dose_range = "Once-daily free CRS0540 AUC0-24/MIC of 0, 1.8, 3.339, 6.27, 12.2, 24.0, 54.8, and 106.0 for 7 days",
    regions = "USA (Praedicare Inc., Dallas, TX)",
    notes = paste(
      "Day-0 bacterial burden was ~4.7 log10 CFU/mL (Figure 3a). Non-treated",
      "controls grew to ~13 log10 CFU/mL. AUC0-24/MIC = 54.8 killed below",
      "stasis on Days 1-2 but regrew with resistance (22.5% resistant on",
      "Day 7); AUC0-24/MIC = 106.0 sterilized the system by Day 5. Day 1 had",
      "the highest R^2 (>0.99) and best AIC (-49.62) and defined the clinical",
      "target EC80 = 36.40 (95% CI 34.85-38.27). Note that on Day 5 the",
      "printed Emax mean (10.13) sits slightly below its printed 95% CI",
      "(10.41-12.05) in Table 2; the printed mean 10.13 is encoded verbatim."
    )
  )

  ini({
    # Challenge-strain MIC; measured design constant, not estimated.
    mic <- fixed(1)
    label("CRS0540 MIC of L. monocytogenes ATCC 15313 (mg/L)") # Patel 2022 Results 'MICs', agar dilution MIC = 1 mg/L (microbroth 0.5-1.0 mg/L); matches Table 1 AUC0-24 to Figure 3b AUC0-24/MIC

    # ----- Patel 2022 Table 2, inhibitory sigmoid Emax parameters (Days 1-7) -----
    # log_cfu = e0 - emax * (aucmic / ec50)^hill / (1 + (aucmic / ec50)^hill)
    # Hill coefficients are encoded bare on the natural scale per the 2026-12-01
    # ruling (Table 2 reports natural-scale H without log estimation).

    le0_d1 <- log(9.39)
    label("Day 1 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 1, Econ = 9.39 (95% CI 9.28-9.52)
    lemax_d1 <- log(6.63)
    label("Day 1 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 1, Emax = 6.63 (95% CI 6.409-6.863)
    hill_d1 <- 3.84
    label("Day 1 Hill slope H (unitless)") # Table 2, Day 1, H = 3.84 (95% CI 3.154-5.188), natural scale
    lec50_d1 <- log(25.36)
    label("Day 1 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 1, EC50 = 25.36 (95% CI 24.28-26.66)

    le0_d2 <- log(9.99)
    label("Day 2 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 2, Econ = 9.99 (95% CI 9.74-10.24)
    lemax_d2 <- log(6.84)
    label("Day 2 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 2, Emax = 6.84 (95% CI 6.392-7.310)
    hill_d2 <- 3.36
    label("Day 2 Hill slope H (unitless)") # Table 2, Day 2, H = 3.36 (95% CI 2.508-5.531), natural scale
    lec50_d2 <- log(24.92)
    label("Day 2 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 2, EC50 = 24.92 (95% CI 22.73-27.69)

    le0_d3 <- log(11.26)
    label("Day 3 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 3, Econ = 11.26 (95% CI 10.55-12.04)
    lemax_d3 <- log(9.09)
    label("Day 3 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 3, Emax = 9.09 (95% CI 7.532-11.67)
    hill_d3 <- 2.24
    label("Day 3 Hill slope H (unitless)") # Table 2, Day 3, H = 2.24 (95% CI 1.279-4.124), natural scale
    lec50_d3 <- log(39.67)
    label("Day 3 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 3, EC50 = 39.67 (95% CI 28.79-58.08)

    le0_d4 <- log(11.98)
    label("Day 4 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 4, Econ = 11.98 (95% CI 11.45-12.54)
    lemax_d4 <- log(10.70)
    label("Day 4 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 4, Emax = 10.70 (95% CI 9.461-12.53)
    hill_d4 <- 5.15
    label("Day 4 Hill slope H (unitless)") # Table 2, Day 4, H = 5.15 (95% CI 2.282-imprecise), natural scale
    lec50_d4 <- log(58.10)
    label("Day 4 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 4, EC50 = 58.10 (95% CI 51.35-67.10)

    le0_d5 <- log(11.92)
    label("Day 5 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 5, Econ = 11.92 (95% CI 11.77-12.39)
    lemax_d5 <- log(10.13)
    label("Day 5 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 5, Emax = 10.13 (printed 95% CI 10.41-12.05)
    hill_d5 <- 24.34
    label("Day 5 Hill slope H (unitless)") # Table 2, Day 5, H = 24.34 (95% CI 17.59-34.82), natural scale
    lec50_d5 <- log(57.78)
    label("Day 5 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 5, EC50 = 57.78 (95% CI 56.58-59.53)

    le0_d6 <- log(11.55)
    label("Day 6 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 6, Econ = 11.55 (95% CI 11.00-12.10)
    lemax_d6 <- log(11.20)
    label("Day 6 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 6, Emax = 11.20 (95% CI 10.10-12.66)
    hill_d6 <- 23.73
    label("Day 6 Hill slope H (unitless)") # Table 2, Day 6, H = 23.73 (95% CI imprecise), natural scale
    lec50_d6 <- log(62.16)
    label("Day 6 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 6, EC50 = 62.16 (95% CI imprecise)

    le0_d7 <- log(11.77)
    label("Day 7 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Day 7, Econ = 11.77 (95% CI 11.09-12.51)
    lemax_d7 <- log(11.77)
    label("Day 7 maximal kill Emax (log10 CFU/mL)") # Table 2, Day 7, Emax = 11.77 (95% CI imprecise)
    hill_d7 <- 29.65
    label("Day 7 Hill slope H (unitless)") # Table 2, Day 7, H = 29.65 (95% CI imprecise), natural scale
    lec50_d7 <- log(67.32)
    label("Day 7 AUC0-24/MIC at half-maximal kill EC50 (h)") # Table 2, Day 7, EC50 = 67.32 (95% CI imprecise)

    # Table 2 reports R^2 and AIC only; no residual SD was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (log10 CFU/mL)") # Patel 2022 Table 2 gives R^2 and AIC only, no residual SD
  })

  model({
    # PK/PD exposure index free AUC0-24/MIC (h); floored at 0 to guard the
    # non-integer Hill powers against negative inputs.
    aucmic <- max(AUC_CRS0540 / mic, 0)

    # Each sampling day (Days 1-7) has its own independent fit; day is chosen
    # from simulation time in days using midpoints as cut points.
    is_d1 <- (t < 1.5)
    is_d2 <- (t >= 1.5) * (t < 2.5)
    is_d3 <- (t >= 2.5) * (t < 3.5)
    is_d4 <- (t >= 3.5) * (t < 4.5)
    is_d5 <- (t >= 4.5) * (t < 5.5)
    is_d6 <- (t >= 5.5) * (t < 6.5)
    is_d7 <- (t >= 6.5)

    e0 <- is_d1 * exp(le0_d1) + is_d2 * exp(le0_d2) + is_d3 * exp(le0_d3) +
      is_d4 * exp(le0_d4) + is_d5 * exp(le0_d5) + is_d6 * exp(le0_d6) +
      is_d7 * exp(le0_d7)
    emax <- is_d1 * exp(lemax_d1) + is_d2 * exp(lemax_d2) + is_d3 * exp(lemax_d3) +
      is_d4 * exp(lemax_d4) + is_d5 * exp(lemax_d5) + is_d6 * exp(lemax_d6) +
      is_d7 * exp(lemax_d7)
    hill <- is_d1 * hill_d1 + is_d2 * hill_d2 + is_d3 * hill_d3 +
      is_d4 * hill_d4 + is_d5 * hill_d5 + is_d6 * hill_d6 +
      is_d7 * hill_d7
    ec50 <- is_d1 * exp(lec50_d1) + is_d2 * exp(lec50_d2) + is_d3 * exp(lec50_d3) +
      is_d4 * exp(lec50_d4) + is_d5 * exp(lec50_d5) + is_d6 * exp(lec50_d6) +
      is_d7 * exp(lec50_d7)

    # Inhibitory sigmoid Emax on total bacterial burden (Patel 2022 Table 2).
    # Ratio form avoids overflow at steep Hill slopes (H up to 29.65).
    ratio_h <- (aucmic / ec50)^hill
    log_cfu <- e0 - emax * ratio_h / (1 + ratio_h)

    log_cfu ~ add(addSd)
  })
}
