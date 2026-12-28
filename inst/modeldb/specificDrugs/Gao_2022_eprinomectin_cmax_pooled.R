Gao_2022_eprinomectin_cmax_pooled <- function() {
  description <- "Preclinical (goat, dairy breed). Sigmoid Emax exposure-response model for the anthelmintic efficacy of a single 1 mg/kg pour-on dose of eprinomectin against adult Trichostrongylus colubriformis, driven by the individual eprinomectin plasma Cmax, fitted to the pooled lactating female (Study 1) and male castrated growing (Studies 2, 3 and 4) dairy breed goats (n = 34 treated). Gao 2022 used the Phoenix WinNonlin sigmoid Emax model 105 with no baseline, E = Emax * C^Gamma / (C^Gamma + EC50^Gamma), where E is the individual percent efficacy (100 * (1 - count in the treated goat / geometric mean count in the untreated controls)) and C is the exposure. Parameters from Gao 2022 Table 2, pooled population, Cmax column: Emax = 92.1 %, EC50 = 1.92 ng/mL, Gamma = 9.19; the paper's derived EC90 (the Cmax producing 90% OF Emax, not 90% efficacy) of 2.43 ng/mL follows from EC50 * 9^(1/Gamma). There is NO PK component: the exposure enters as the externally supplied covariate CMAX_EPRINOMECTIN, because Gao 2022 analysed the plasma concentrations non-compartmentally only. The paper reports no residual error magnitude and no between-subject variability, so addSd is FIXED at 0 for deterministic typical-value prediction. Sibling models from the same paper: Gao_2022_eprinomectin_cmax_lactating, Gao_2022_eprinomectin_auclast_pooled and Gao_2022_eprinomectin_auclast_lactating."
  reference <- paste(
    "Gao X, Kvaternick V, Rehbein S, Hamel D. (2022).",
    "Pharmacokinetic-pharmacodynamic relationships of pour-on administered",
    "eprinomectin in nematode-infected lactating female and male castrated",
    "dairy breed goats. Parasitology Research 121(5):1533-1538.",
    "doi:10.1007/s00436-022-07483-x. PMID: 35277753. PMCID: PMC8993713.",
    "Model equation and EC90 equation: Methods. Parameter estimates: Table 2,",
    "pooled lactating female + male castrated growing goats, Cmax column.",
    "Observed exposures and efficacies: Table 1. Fitted curves: Figure 2A.",
    sep = " "
  )
  vignette <- "Gao_2022_eprinomectin"
  units <- list(
    time = "day",
    dosing = "ng/mL (eprinomectin plasma Cmax, supplied as a covariate)",
    concentration = "% (observation; anthelmintic efficacy against adult T. colubriformis 14 days after treatment)"
  )

  depends <- c("CMAX_EPRINOMECTIN")

  covariateData <- list(
    CMAX_EPRINOMECTIN = list(
      description = "Individual eprinomectin maximum plasma concentration after a single 1 mg/kg pour-on dose, read non-compartmentally from plasma sampled up to day 12 (Study 1) or day 14 (Studies 2-4)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Gao 2022 Table 1: mean (SD) 5.35 (2.27) ng/mL in lactating female goats (n = 10), 4.94 (1.73) ng/mL in male castrated goats (n = 24) and 5.06 (1.88) ng/mL pooled (n = 34); the two populations did not differ (non-parametric ANOVA, p > 0.05). Set to 0 for an untreated goat, for which the model predicts 0% efficacy.",
      source_name = "Cmax (Gao 2022 Table 1 and Figure 2)"
    )
  )

  population <- list(
    species = "goat (dairy breed; lactating female and male castrated growing)",
    n_subjects = 34L,
    n_studies = 4L,
    sex_female_pct = 29.4,
    disease_state = "Induced mixed adult gastrointestinal strongylid nematode infection (Haemonchus contortus, Teladorsagia circumcincta, Trichostrongylus axei, Trichostrongylus colubriformis, Cooperia curticei, Nematodirus battus, Nematodirus spathiger and/or Oesophagostomum venulosum); only the T. colubriformis efficacy data could be described by the sigmoid Emax model",
    dose_range = "Single topical (pour-on) dose of 1 mg/kg eprinomectin (5 mg/mL EPRINEX Multi, Boehringer Ingelheim)",
    design = "Retrospective pooled analysis of four VICH-guideline controlled anthelmintic efficacy studies of essentially identical design: each allocated goats to an untreated control and an eprinomectin-treated group of equal size (n = 10 per group in Study 1 with lactating female goats, Hamel 2021; n = 8 per group in Studies 2, 3 and 4 with male castrated growing goats, Rehbein 2014 and Hamel 2015); necropsy and adult worm counts 14 days after treatment",
    sampling = "Plasma sampled at intervals up to day 12 (Study 1) or day 14 (Studies 2-4) for non-compartmental Cmax and AUClast (WinNonlin version 5.0 or higher)",
    notes = "n_subjects counts the 34 eprinomectin-treated goats whose individual exposure and efficacy were fitted; the 34 untreated controls supplied only the geometric-mean reference count. sex_female_pct = 10/34 (the 10 lactating females of Study 1). Observed T. colubriformis efficacy per study (geometric means) 97.0, 99.6, 98.7 and 96.5% for Studies 1-4 (Table 1)."
  )

  ini({
    # Gao 2022 Methods, sigmoid Emax model 105 (Phoenix WinNonlin), no baseline:
    #   E = Emax * C^Gamma / (C^Gamma + EC50^Gamma)
    # Values from Gao 2022 Table 2, pooled lactating female + male castrated
    # growing goats, Cmax column (estimate +/- as printed).
    lemax <- log(92.1)
    label("Log maximum anthelmintic efficacy against T. colubriformis Emax (%)") # Gao 2022 Table 2, Emax (%), pooled, Cmax column = 92.1 +/- 2.84
    lec50 <- log(1.92)
    label("Log eprinomectin plasma Cmax producing 50% of Emax EC50 (ng/mL)") # Gao 2022 Table 2, EC50/50% efficacy, pooled, Cmax column = 1.92 +/- 0.09 ng/mL
    lhill <- log(9.19)
    label("Log Hill coefficient Gamma of the Cmax-efficacy curve (unitless)") # Gao 2022 Table 2, Gamma, pooled, Cmax column = 9.19 +/- 3.65

    # Gao 2022 reports no residual error for the WinNonlin fit, so the
    # residual SD is held at zero for deterministic typical-value prediction.
    addSd <- fixed(0)
    label("Additive residual SD on percent efficacy; not reported in Gao 2022 (%)") # Gao 2022 Table 2 reports no residual error
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Gao 2022 Methods sigmoid Emax equation; Cc is the percent anthelmintic
    # efficacy against adult T. colubriformis 14 days after the pour-on dose.
    Cc <- emax * CMAX_EPRINOMECTIN^hill / (CMAX_EPRINOMECTIN^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
