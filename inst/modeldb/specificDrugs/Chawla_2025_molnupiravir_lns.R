Chawla_2025_molnupiravir_lns <- function() {
  description <- paste(
    "Landmark Emax exposure-response model for the change from baseline in",
    "SARS-CoV-2 low-frequency nucleotide substitution (LNS) errors per",
    "10,000 nucleotides (variant allele frequency 0.4% to 10%) on Day 3 and",
    "Day 5 of molnupiravir treatment, in adults with COVID-19 from the",
    "phase 2 parts of MOVe-IN (hospitalised) and MOVe-OUT (nonhospitalised)",
    "(Chawla 2025). LNS errors relative to baseline = E0 + bVL * SARS_VLOAD",
    "+ Emax(day) * AUC / (AUC50 + AUC), with E0 = 282.3, bVL = -41.9 per",
    "log10 copies/mL of baseline viral load, Emax = 104.7 on Day 3 and",
    "243.8 on Day 5 (selected by the DAY5 indicator) and AUC50 = 4447.7",
    "nM*h (Table 1). AUC is the individual steady-state plasma",
    "beta-D-N4-hydroxycytidine (NHC) AUC over the 12 h dosing interval,",
    "supplied in the AUC_NHC covariate column; it was derived post hoc from",
    "the population PK model modellib('Bihorel_2023_molnupiravir'). No PK",
    "layer and no ODE. The residual SD was not reported; a placeholder is",
    "carried. Companion files cover the probability of more than 20, 35 or",
    "50 LNS errors, the probability of more than 3, 6 or 9 treatment-emergent",
    "single nucleotide variants, and the Day 5 and Day 10 viral-load change",
    "from baseline."
  )
  reference <- paste(
    "Chawla A, Birger R, Maas BM, Cao Y, Wan H, Strizki J, Fridman A,",
    "Paschke A, De Anda C, Gao W, Rizk ML, Painter W, Holman W, Sardella S,",
    "Kondragunta S, Painter G, Stone JA. Comparison of Molnupiravir",
    "Exposure-Response Relationships for Virology Response and Mechanism of",
    "Action Biomarkers With Clinical Outcomes in Treatment of COVID-19.",
    "Clin Transl Sci. 2025;18(4):e70184. doi:10.1111/cts.70184.",
    "Individual NHC exposures derive from the population PK model of",
    "Bihorel et al. (2023); see modellib('Bihorel_2023_molnupiravir')."
  )
  vignette <- "Chawla_2025_molnupiravir"
  units <- list(
    time = "n/a (static landmark exposure-response model for the Day 3 and Day 5 assessments; no time dimension)",
    dosing = "n/a (no dose events; NHC exposure enters through the AUC_NHC covariate)",
    concentration = "lns_errorscfb (change from baseline in LNS errors per 10,000 nucleotides of SARS-CoV-2 RNA; positive = more errors); AUC_NHC in nmol*h/L"
  )

  covariateData <- list(
    AUC_NHC = list(
      description = "Individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC over the 12 h dosing interval (AUC0-12)",
      units = "nmol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Post hoc estimate from simulated Day 5 concentration profiles of",
        "the population PK model (Chawla 2025 Methods 'NHC PK Data'; Bihorel",
        "2023, modellib('Bihorel_2023_molnupiravir')). Day 5 is at steady",
        "state and NHC accumulates very little. Placebo participants carry",
        "AUC_NHC = 0. Enters the Emax term uncentred. Chawla 2025 compared",
        "AUC0-12 with Ctrough and retained AUC (Table S4 runs 1 and 1a)."
      ),
      source_name = "NHC AUC"
    ),
    SARS_VLOAD = list(
      description = "Baseline SARS-CoV-2 RNA viral load in nasopharyngeal swabs",
      units = "log10 copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Additive linear effect on E0, uncentred (Table 1 'VL on E0' =",
        "-41.9). The paper names the covariate 'baseline viral RNA levels'",
        "(Methods) and 'VL RNA' (Table S4) without restating its unit; the",
        "log10 copies/mL scale is the unit the paper uses for viral load",
        "everywhere else, and it is the only scale on which E0 + bVL * VL",
        "gives a near-zero placebo change at a typical baseline (282.3 -",
        "41.9 * 6.5 = 10 errors), matching the small placebo changes of",
        "Table S2. The LNS assay required a viral load above 600 copies/mL",
        "(2.78 log10 copies/mL)."
      ),
      source_name = "VL (VL RNA)"
    ),
    DAY5 = list(
      description = "Assessment-day indicator: 1 = Day 5 (end of treatment), 0 = Day 3",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Day 3)",
      notes = paste(
        "Selects the Day 3 or Day 5 Emax. Chawla 2025 fitted one model to",
        "the pooled Day 3 and Day 5 records with day as a factor on Emax",
        "(Table S4 run 9; Results: 'the day variable was shown to be more",
        "significant when included as a covariate on Emax instead of E0')."
      ),
      source_name = "Day"
    )
  )

  covariatesDataExcluded <- list(
    LNS_BL = list(
      description = "Baseline LNS error count per 10,000 nucleotides",
      units = "errors per 10,000 nucleotides",
      type = "continuous",
      notes = "Tested as a covariate and not retained (Table S4 runs 4, 6 and 7 against runs 3 and 5). Not a register canonical; documentation only."
    ),
    TSSO_GT5 = list(
      description = "Time since symptom onset above 5 days",
      units = "(binary)",
      type = "binary",
      notes = "Assessed in the exploratory covariate analysis for the mutation endpoints (Methods) and not retained. Not a register canonical; documentation only."
    )
  )

  population <- list(
    species = "human",
    n_subjects = "up to 247 participants with a baseline LNS sequence (Table S2 Day 1 counts: MOVe-IN 105, MOVe-OUT 142); 238 Day 3 and 140 Day 5 records",
    n_studies = 2L,
    disease_state = "Adults with laboratory-confirmed COVID-19: hospitalised (MOVe-IN, treatment start within 10 days of symptom onset) and nonhospitalised (MOVe-OUT phase 2, within 7 days); next-generation sequencing required a viral load above 600 copies/mL",
    dose_range = "Placebo or molnupiravir 200, 400 or 800 mg orally every 12 hours for 5 days",
    regions = "Multinational",
    notes = paste(
      "Pooled phase 2 data from MOVe-IN (NCT04575584) and MOVe-OUT",
      "(NCT04575597); no restriction on time since symptom onset. The",
      "paper reports no age, weight or sex summary for this subset.",
      "LNS errors are counted against the participant's baseline sequence."
    )
  )

  paper_specific_compartments <- c("lns_errorscfb")

  ini({
    # Chawla 2025 Table 1, 'Final parameter estimates of the final model
    # for LNS error counts relative to baseline' (Table S4 run 9). The
    # Supplementary Methods give the continuous Emax form
    #   y = e0 + b0 + Emax * EXP / (EC50 + EXP)
    # with the placebo terms (here E0 and the baseline viral load) additive.
    e0 <- 282.3; label("Intercept E0 of the LNS change from baseline at zero NHC exposure and zero log10 baseline viral load, in LNS errors per 10,000 nucleotides (count)") # Chawla 2025 Table 1, E0 = 282.3 (SE 39.4)
    cov_sars_vload_e0 <- -41.9; label("Additive effect on E0 per 1 log10 copies/mL of baseline viral load, in LNS errors per 10,000 nucleotides (count)") # Chawla 2025 Table 1, 'VL on E0' = -41.9 (SE 5.9)
    lemax_day3 <- log(104.7); label("Maximal drug effect Emax on the LNS change from baseline on Day 3, in LNS errors per 10,000 nucleotides (count)") # Chawla 2025 Table 1, 'Emax (day 3)' = 104.7 (SE 26.3)
    lemax_day5 <- log(243.8); label("Maximal drug effect Emax on the LNS change from baseline on Day 5, in LNS errors per 10,000 nucleotides (count)") # Chawla 2025 Table 1, 'Emax (day 5)' = 243.8 (SE 46.5)
    lauc50 <- log(4447.7); label("NHC AUC0-12 giving half of Emax, AUC50 (nmol*h/L)") # Chawla 2025 Table 1, 'AUC50 (nM*hr)' = 4447.7 (SE 3472.1); the Abstract and Discussion quote 4390 nM*hr, see vignette Errata
    addSd_lns_errorscfb <- fixed(0.001); label("Placeholder additive residual SD on the typical-value prediction; the source residual is not reported; LNS errors per 10,000 nucleotides (count)") # not from source; see vignette Assumptions and deviations
  })

  model({
    emax_day3 <- exp(lemax_day3)
    emax_day5 <- exp(lemax_day5)
    auc50 <- exp(lauc50)

    # Day as a factor on Emax (Table S4 run 9): Day 3 is the reference.
    emax <- emax_day3 * (1 - DAY5) + emax_day5 * DAY5

    lns_errorscfb <- e0 + cov_sars_vload_e0 * SARS_VLOAD + emax * AUC_NHC / (auc50 + AUC_NHC)

    lns_errorscfb ~ add(addSd_lns_errorscfb)
  })
}
