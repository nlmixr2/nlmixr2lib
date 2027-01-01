LeBihan_2016_act451840_mouse_activity <- function() {
  description <- paste(
    "Preclinical (mouse, female NMRI, Plasmodium berghei ANKA infection).",
    "Exposure-response Emax model relating antimalarial activity (% reduction",
    "in parasitemia relative to untreated control on Day 3 for single-dose",
    "or Day 4 for triple-dose regimens) to total whole-blood ACT-451840 AUC",
    "over the 1- or 3-day treatment period (Le Bihan 2016, Table 4,",
    "AUC/Antimalarial activity row, and Figure 11 left panel; R^2 = 0.88).",
    "Equation: effect = emax * AUC_ACT451840 / (ec50 + AUC_ACT451840), with",
    "E0 = 0 (unparameterized), emax = 110% (CV 8.3%), and ec50 (EX50) =",
    "8,100 ng*h/mL (CV 35%). There is no PK ODE in this file: exposure",
    "enters via the covariate AUC_ACT451840 (predicted from the companion",
    "mouse PK model LeBihan_2016_act451840_mouse). Fitted in Phoenix",
    "WinNonlin 6.3 to group means across 17 single- and triple-dose",
    "regimens; no between-animal variability or residual-error SD was",
    "reported, so addSd is held at 0. Companion survival model:",
    "LeBihan_2016_act451840_mouse_survival."
  )
  reference <- paste(
    "Le Bihan A, de Kanter R, Angulo-Barturen I, et al. (2016).",
    "Characterization of Novel Antimalarial Compound ACT-451840: Preclinical",
    "Assessment of Activity and Dose-Efficacy Modeling.",
    "PLoS Med. 2016;13(10):e1002138.",
    "doi:10.1371/journal.pmed.1002138. PMID: 27701420. PMCID: PMC5049785.",
    sep = " "
  )
  vignette <- "LeBihan_2016_act451840_mouse"
  units <- list(
    time = "h",
    dosing = "none (ACT-451840 blood AUC is supplied as a covariate)",
    concentration = "% (antimalarial activity, effect)"
  )

  covariateData <- list(
    AUC_ACT451840 = list(
      description = "Total ACT-451840 whole-blood AUC over the 1- or 3-day treatment period in mice",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Predicted total blood AUC over the 1-day (single-dose) or 3-day",
        "(triple-dose) treatment period computed from the companion mouse PK",
        "model LeBihan_2016_act451840_mouse (Figure 6 and S2 Tab; range 0 to",
        "377,000 ng*h/mL across 0-300 mg/kg single and triple doses). Set to",
        "0 for untreated controls, where antimalarial activity is 0%."
      ),
      source_name = "Total AUC over the treatment period (Le Bihan 2016 Fig 6, Fig 11, Table 4, S2 Tab)"
    )
  )

  population <- list(
    species = "mouse (NMRI, female, Plasmodium berghei ANKA infected)",
    n_subjects = 60L,
    n_studies = 1L,
    sex_female_pct = 100,
    organism = "GFP-transfected Plasmodium berghei ANKA strain",
    disease_state = "Experimental rodent malaria (P. berghei ANKA infection); antimalarial activity defined as percent reduction in mean parasitemia relative to untreated control measured by flow cytometry on Day 3 (72 h, single dose) or Day 4 (96 h, triple dose)",
    dose_range = "Single oral dose 24 h post-infection (10, 15, 20, 25, 30, 60, 80, 100, 300 mg/kg) or triple oral dose at 24, 48, and 72 h post-infection (3, 10, 30, 50, 100, 300 mg/kg q.d. and 2 x 15, 2 x 30 mg/kg b.i.d. 8 h apart) in corn oil, plus untreated control",
    regions = "Switzerland (Swiss TPH, Basel; Actelion Pharmaceuticals, Allschwil)",
    notes = paste(
      "Group sizes across the 18 rows of S2 Tab (17 active regimens plus",
      "untreated control): n = 3 mice per group for 15 regimens, n = 5 for",
      "3 x 100 mg/kg, n = 5 for 3 x 300 mg/kg, and n = 5 for untreated",
      "control (60 mice total; Methods and S2 Tab footnote). Triple-dose ED90",
      "against P. berghei was 13 mg/kg (95% CI 11-16 mg/kg; corresponding",
      "total blood AUC 16,300 ng*h/mL). Emax regression in Phoenix WinNonlin",
      "6.3 achieved R^2 = 0.88 (Table 5)."
    )
  )

  ini({
    # Le Bihan 2016 Table 4, 'AUC' row, 'Antimalarial activity' columns
    # (Figure 11 left): E = Emax * AUC / (EX50 + AUC) with baseline fixed at 0.
    # Reported values include %CV of the Phoenix WinNonlin 6.3 estimates.
    lemax <- log(110)
    label("Maximum antimalarial activity Emax (%)") # Table 4, AUC / Antimalarial activity: Emax = 110 (%) +/- 8.3% CV

    lec50 <- log(8100)
    label("Total blood AUC producing 50% of maximal antimalarial activity EX50 (ng*h/mL)") # Table 4, AUC / Antimalarial activity: EX50 = 8,100 (ng*h/mL) +/- 35% CV

    addSd <- fixed(0)
    label("Additive residual SD on antimalarial activity; not reported in Le Bihan 2016 (%)") # Table 4 and Table 5 report R^2 = 0.88 only, no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Antimalarial activity (%) as an Emax function of total blood AUC (Table 4, Fig 11 left)
    effect <- emax * AUC_ACT451840 / (ec50 + AUC_ACT451840)
    effect ~ add(addSd)
  })
}
