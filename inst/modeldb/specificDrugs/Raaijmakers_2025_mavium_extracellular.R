Raaijmakers_2025_mavium_extracellular <- function() {
  description <- paste(
    "In vitro (hollow-fiber infection model; THP-1 human",
    "macrophage-like cells infected with Mycobacterium avium ATCC",
    "700898, extracellular fraction). Logistic bacterial",
    "growth-and-kill pharmacodynamic model of a clofazimine-",
    "azithromycin-ethambutol regimen with or without bedaquiline",
    "against extracellular M. avium (Raaijmakers 2025). The single",
    "bacterial state cfu (linear CFU/mL) follows the logistic law",
    "fitted in nlmixr2: for the untreated growth control (F1)",
    "d/dt(cfu) = knet * (1 - cfu/bmax) * cfu, and under an active",
    "regimen (F2) the net rate becomes the reported kill rate, so",
    "d/dt(cfu) = -kkill * (1 - cfu/bmax) * cfu. The arm is selected",
    "by the covariate TRT (0 = growth control, 1 = 3-drug regimen",
    "azithromycin+ethambutol+clofazimine, 2 = 4-drug regimen with",
    "bedaquiline added); the kill rate is gated on TRT >= 1 and is",
    "identical for the 3-drug and 4-drug arms, which is the paper's",
    "central finding -- bedaquiline adds no killing. The reported",
    "'kill rate' is the net decline rate under treatment: the",
    "digitised early growth rate (0.96 /day) exceeds the reported",
    "extracellular kill rate (0.65 /day), so the kill rate cannot be",
    "an antibiotic-effect term subtracted from knet (that would",
    "leave net growth); it is the magnitude of F2's net rate",
    "(knet - antibiotic effect). The growth parameters knet, bmax and",
    "the day-0 burden are not tabulated and were digitised by the",
    "maintainers from Figure 1 (a logistic fit to the five",
    "growth-control time points); only the kill rate is a reported",
    "estimate. No between-replicate variability or residual error was",
    "reported, so the model is typical-value only and the residual SD",
    "is fixed at 0. The sibling intracellular fraction is",
    "Raaijmakers_2025_mavium_intracellular.",
    sep = " "
  )
  reference <- paste(
    "Raaijmakers J, Salillas S, Aarnoutse R, Svensson E, Te Brake L,",
    "Stemkens R, Wertheim H, Hoefsloot W, van Ingen J.",
    "Bedaquiline does not enhance a clofazimine-azithromycin-ethambutol",
    "regimen against Mycobacterium avium in the hollow-fiber system.",
    "Antimicrob Agents Chemother. 2025;69(5):e01464-24.",
    "doi:10.1128/aac.01464-24.",
    "Kill rate from the Abstract and Results (Pharmacodynamic effect);",
    "growth rate, carrying capacity and day-0 burden digitised from",
    "Figure 1 (extracellular growth control); model equations F1 and F2.",
    sep = " "
  )
  vignette <- "Raaijmakers_2025_mavium"
  units <- list(
    time = "day",
    dosing = "no dosing events -- the regimen is selected by the TRT covariate",
    concentration = "CFU/mL (cfu state); log10 CFU/mL (log_cfu output)"
  )

  depends <- c("TRT")

  covariateData <- list(
    TRT = list(
      description = "Hollow-fiber treatment-arm indicator selecting growth vs the active regimen.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0 (untreated growth control)",
      notes = paste(
        "0 = growth control (no antibiotics; net rate = knet),",
        "1 = 3-drug regimen (azithromycin + ethambutol + clofazimine),",
        "2 = 4-drug regimen (3-drug regimen + bedaquiline). The kill",
        "term is gated on TRT >= 1 and uses the same kkill for levels",
        "1 and 2 because Raaijmakers 2025 found no difference in kill",
        "rate between the 3-drug and 4-drug arms; levels 1 and 2 are",
        "therefore informational (they record which arm was simulated),",
        "as in the per-arm TRT coding of Novakovic_2017_cladribine.",
        "Each experimental arm was run in triplicate."
      ),
      source_name = "treatment arm (Figure 1 legend; Hollow-fiber study design)"
    )
  )

  compartmentData <- list(
    cfu = list(
      analyte = "Mycobacterium avium subsp. hominissuis ATCC 700898 (extracellular fraction)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (hollow-fiber infection model; THP-1 macrophages infected with Mycobacterium avium ATCC 700898)",
    n_subjects = 3L,
    n_studies = 1L,
    organism = "Mycobacterium avium subsp. hominissuis ATCC 700898; MICs azithromycin 64, ethambutol 8, clofazimine 0.12, bedaquiline 0.06 mg/L",
    system = paste(
      "Cellulosic C8008 hollow-fiber cartridges (FiberCell Systems)",
      "seeded with THP-1 cells (2e6 cells/mL) infected with a 0.5",
      "McFarland M. avium suspension (1:3 bacteria:cells). Protein-unbound",
      "epithelial-lining-fluid profiles of azithromycin (250 mg/day) and",
      "ethambutol (15 mg/kg/day) were simulated; clofazimine (Cavg 2.2",
      "mg/L) and bedaquiline (Cavg 0.0612 mg/L target) were dosed daily",
      "into the extra-capillary space. Fresh-medium inflow 0.4 mL/min;",
      "37 C, 5% CO2; 3-week experiment."
    ),
    disease_state = "in vitro extracellular Mycobacterium avium complex infection in the hollow-fiber medium",
    dose_range = "Growth control and two triplicate arms: 3-drug (AZT+EMB+CFZ) and 4-drug (+bedaquiline), each over 21 days",
    sampling = "Intracellular and extracellular bacterial densities enumerated on days 0, 3, 7, 14 and 21 (log10 CFU/mL on Middlebrook 7H10)",
    regions = "The Netherlands (Radboud University Medical Center, Nijmegen)",
    notes = paste(
      "n_subjects records the triplicate cartridges per arm. The",
      "extracellular kill rate was 0.65 (95% CI 0.63-0.67 for the 3-drug",
      "regimen and 0.64-0.67 for the 4-drug regimen). Macrolide-tolerant",
      "subpopulations (growth on 8x MIC azithromycin agar) emerged by day",
      "21 in both arms but are not part of this total-burden model. The",
      "late flattening of the treated curve near 2.4 log10 CFU/mL (Figure",
      "1) is not reproduced by the simple logistic kill model, which",
      "decays monotonically; see the vignette Errata."
    )
  )

  ini({
    # Growth-control parameters: NOT tabulated by Raaijmakers 2025.
    # Digitised by the maintainers from Figure 1 (extracellular growth
    # control) and fitted to the logistic law d/dt(cfu) = knet*(1-cfu/bmax)*cfu
    # on the five time points (days 0, 3, 7, 14, 21).
    knet <- 0.96
    label("Net bacterial growth rate of the untreated control (1/day)") # Digitised from Raaijmakers 2025 Figure 1 (extracellular growth control); logistic fit knet = 0.96 /day
    log10_cfumax <- 10.7
    label("Maximum bacterial density Bmax (log10 CFU/mL)") # Digitised from Raaijmakers 2025 Figure 1 plateau (~10.7 log10 CFU/mL); logistic fit 10.67
    e0_cfu <- 5.9
    label("Day-0 extracellular bacterial burden (log10 CFU/mL)") # Digitised from Raaijmakers 2025 Figure 1 (extracellular, day 0) ~5.9 log10 CFU/mL

    # Reported estimate: the net decline rate under an active regimen,
    # identical for the 3-drug and 4-drug arms.
    kkill <- 0.65
    label("Net kill rate under an active regimen (1/day)") # Raaijmakers 2025 Abstract and Results: extracellular kill rate 0.65 (95% CI 0.63-0.67), same for both regimens

    # Raaijmakers 2025 reports kill-rate 95% CIs only; no residual SD or
    # between-replicate variability is given, so the model is deterministic.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (log10 CFU/mL)") # Raaijmakers 2025 reports kill-rate CIs only, no residual SD
  })

  model({
    bmax <- 10^log10_cfumax
    cfu(0) <- 10^e0_cfu

    # Net rate: +knet for the growth control (TRT = 0), -kkill for any
    # active regimen (TRT = 1 or 2). F1: d/dt(cfu) = knet*(1-cfu/bmax)*cfu;
    # F2: d/dt(cfu) = -kkill*(1-cfu/bmax)*cfu.
    is_growth <- (TRT < 0.5)
    netrate <- is_growth * knet - (1 - is_growth) * kkill
    d/dt(cfu) <- netrate * (1 - cfu / bmax) * cfu

    # 1-CFU/mL floor keeps log10 finite if the burden is driven below 1.
    log_cfu <- log10(cfu + 1)
    log_cfu ~ add(addSd)
  })
}
