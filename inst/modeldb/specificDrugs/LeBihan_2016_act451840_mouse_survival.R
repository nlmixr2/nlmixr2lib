LeBihan_2016_act451840_mouse_survival <- function() {
  description <- paste(
    "Preclinical (mouse, female NMRI, Plasmodium berghei ANKA infection).",
    "Exposure-response Emax model relating survival duration (days) to total",
    "whole-blood ACT-451840 AUC over the 1- or 3-day treatment period",
    "(Le Bihan 2016, Table 4, AUC/Survival row, and Figure 10 left panel;",
    "R^2 = 0.96). This AUC-survival model was selected by the authors over",
    "Cmax (R^2 = 0.85) and time above a 1,000 ng/mL threshold (R^2 = 0.96)",
    "as the primary PK/PD relationship for projecting efficacious human",
    "exposure: effect = e0 + emax * AUC_ACT451840 / (ec50 + AUC_ACT451840),",
    "with e0 = 5.1 day (untreated survival), emax = 35 day, and",
    "ec50 (EX50) = 170,000 ng*h/mL. There is no PK ODE in this file:",
    "exposure enters via the covariate AUC_ACT451840 (predicted from the",
    "companion mouse PK model LeBihan_2016_act451840_mouse). Fitted in",
    "Phoenix WinNonlin 6.3 to group means across 17 single- and triple-dose",
    "regimens; no between-animal variability or residual-error SD was",
    "reported, so addSd is held at 0. Companion antimalarial-activity model:",
    "LeBihan_2016_act451840_mouse_activity."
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
    concentration = "day (survival duration, effect)"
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
        "0 for untreated controls, where effect equals e0 = 5.1 day."
      ),
      source_name = "Total AUC over the treatment period (Le Bihan 2016 Fig 6, Fig 10, Table 4, S2 Tab)"
    )
  )

  population <- list(
    species = "mouse (NMRI, female, Plasmodium berghei ANKA infected)",
    n_subjects = 60L,
    n_studies = 1L,
    sex_female_pct = 100,
    organism = "GFP-transfected Plasmodium berghei ANKA strain",
    disease_state = "Experimental rodent malaria (P. berghei ANKA infection); Day 5 treated as untreated day of death for modeling consistency, and mice with no detectable parasites at Day 30 post-infection were considered cured (confirmed by blood sub-inoculation)",
    dose_range = "Single oral dose 24 h post-infection (10, 15, 20, 25, 30, 60, 80, 100, 300 mg/kg) or triple oral dose at 24, 48, and 72 h post-infection (3, 10, 30, 50, 100, 300 mg/kg q.d. and 2 x 15, 2 x 30 mg/kg b.i.d. 8 h apart) in corn oil, plus untreated control",
    regions = "Switzerland (Swiss TPH, Basel; Actelion Pharmaceuticals, Allschwil)",
    notes = paste(
      "Group sizes across the 18 rows of S2 Tab (17 active regimens plus",
      "untreated control): n = 3 mice per group for 15 regimens (9 single-dose",
      "and 6 triple-dose groups), n = 5 for 3 x 100 mg/kg (20% cure), n = 5",
      "for 3 x 300 mg/kg (100% cure), and n = 5 for untreated control (60",
      "mice total; Methods and S2 Tab footnote). Emax regression in Phoenix",
      "WinNonlin 6.3 achieved R^2 = 0.96 (Table 5)."
    )
  )

  ini({
    # Le Bihan 2016 Table 4, 'AUC' row, 'Survival' columns (Figure 10 left):
    # E = E0 + Emax * AUC / (EX50 + AUC). Reported values include %CV of the
    # Phoenix WinNonlin 6.3 parameter estimates.
    le0 <- log(5.1)
    label("Baseline survival duration at zero ACT-451840 exposure E0 (day)") # Table 4, AUC / Survival: E0 = 5.1 (day) +/- 17% CV

    lemax <- log(35)
    label("Maximum drug-attributable increase in survival duration Emax (day)") # Table 4, AUC / Survival: Emax = 35 (day) +/- 35% CV

    lec50 <- log(170000)
    label("Total blood AUC producing 50% of maximal survival increase EX50 (ng*h/mL)") # Table 4, AUC / Survival: EX50 = 170,000 (ng*h/mL) +/- 16% CV

    addSd <- fixed(0)
    label("Additive residual SD on survival duration; not reported in Le Bihan 2016 (day)") # Table 4 and Table 5 report R^2 = 0.96 only, no residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Survival (days) as an Emax function of total blood AUC (Table 4, Fig 10 left)
    effect <- e0 + emax * AUC_ACT451840 / (ec50 + AUC_ACT451840)
    effect ~ add(addSd)
  })
}
