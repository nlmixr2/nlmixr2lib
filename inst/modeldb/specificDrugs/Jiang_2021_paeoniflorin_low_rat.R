Jiang_2021_paeoniflorin_low_rat <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley, CCl4-induced acute hepatic injury).",
    "Direct-effect inhibitory sigmoid Emax PK/PD model relating serum paeoniflorin",
    "concentration to serum total bile acids (TBA, umol/L) after a single oral dose",
    "of 0.705 g/kg Total Glucosides of Paeony (TGP) capsule (treated-L group, n = 6).",
    "There is no structural PK model: Jiang 2021 analysed PK non-compartmentally only",
    "(Table 3), so paeoniflorin enters as the time-varying covariate CP_PAEONIFLORIN_UGML.",
    "Jiang 2021 Equation 1 is E = Emax - (Emax - E0) * C^gamma / (C^gamma + EC50^gamma),",
    "which takes the value Emax at C = 0 and E0 as C grows; this file maps the paper's",
    "Emax onto the canonical e0 (effect at zero concentration) and the paper's E0 onto",
    "the canonical emax (effect at saturating concentration), an algebraically identical",
    "curve with no value changed. Table 4 reports the mean of the per-rat estimates;",
    "no between-subject variance or residual error was reported, so there are no etas",
    "and addSd_total_bile_acids is fixed at 0. Sibling models from the same paper: Jiang_2021_paeoniflorin_high_rat, Jiang_2021_albiflorin_high_rat, Jiang_2021_paeoniflorin_middle_rat, Jiang_2021_albiflorin_middle_rat, Jiang_2021_albiflorin_low_rat."
  )
  reference <- paste(
    "Jiang N, Zheng B, Feng Y, Yin L, Liu Y, Cao L, Zheng N, Wu S, Ding B, Huang X, Wang J, Zhan S. (2021).",
    "A pharmacokinetics-pharmacodynamics study of single-dose total glucosides of paeony",
    "capsule on reducing serum total bile acid in hepatic injury rats.",
    "Pharmaceutical Biology 59(1):767-775. doi:10.1080/13880209.2021.1937232.",
    "PMID: 34152236. PMCID: PMC8218697.",
    "Model equation: Equation 1. Parameter estimates: Table 4 (0.705 g/kg, paeoniflorin column).",
    "Non-compartmental PK: Table 3. Observed and predicted TBA: Figure 7."
  )
  vignette <- "Jiang_2021_total_glucosides_of_paeony"
  units <- list(
    time = "min",
    dosing = "none (paeoniflorin serum concentration enters as covariate CP_PAEONIFLORIN_UGML in ug/mL)",
    concentration = "umol/L (serum total bile acids, observation)"
  )

  depends <- c("CP_PAEONIFLORIN_UGML")

  covariateData <- list(
    CP_PAEONIFLORIN_UGML = list(
      description = "Instantaneous serum paeoniflorin concentration supplied as an external time-varying covariate",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Jiang 2021 reports non-compartmental PK only (Table 3), so users supply the serum trajectory. Set to 0 before dosing.",
      source_name = "C (Jiang 2021 Equation 1; Figures 4 and 7, Conc in ug/mL)"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "200-250 g",
    sex_female_pct = 0,
    disease_state = "acute hepatic injury induced 24 h before dosing by intraperitoneal CCl4 (5 mL/kg of a 10% solution in soybean oil)",
    dose_range = "single intragastric 0.705 g/kg TGP capsule (0.312 g/g paeoniflorin, 0.165 g/g albiflorin)",
    regions = "China (Jiaxing University)",
    notes = "Five groups of six male rats (control, model, treated-H 2.82, treated-M 1.41, treated-L 0.705 g/kg TGP). Serum sampled before CCl4, before dosing, and at 5-720 min after dosing. PK-PD fitted in WinNonlin 5.3."
  )

  ini({
    # Jiang 2021 Equation 1: E = Emax - (Emax - E0) * C^gamma / (C^gamma + EC50^gamma).
    # Paper Emax is the value at C = 0 -> canonical e0; paper E0 is the value at
    # saturating C -> canonical emax. Same curve, labels swapped.
    le0 <- log(97.1)
    label("Log serum total bile acids at zero paeoniflorin concentration (umol/L)") # Jiang 2021 Table 4, 0.705 g/kg paeoniflorin, 'Emax' = 97.1
    lemax <- log(245.4)
    label("Log serum total bile acids at saturating paeoniflorin concentration (umol/L)") # Jiang 2021 Table 4, 0.705 g/kg paeoniflorin, 'E0' = 245.4
    lec50 <- log(2.7)
    label("Log paeoniflorin concentration giving half the change EC50 (ug/mL)") # Jiang 2021 Table 4, 0.705 g/kg paeoniflorin, EC50 = 2.7
    hill <- 2.1
    label("Hill coefficient gamma (unitless)") # Jiang 2021 Table 4, 0.705 g/kg paeoniflorin, gamma = 2.1

    # Table 4 gives means of per-rat estimates; no residual SD reported.
    addSd_bile_acids_total <- fixed(0)
    label("Additive residual SD on serum total bile acids; not reported (umol/L)") # Jiang 2021 reports AIC, SSR and CORR only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    conc <- CP_PAEONIFLORIN_UGML

    bile_acids_total <- e0 - (e0 - emax) * conc^hill / (conc^hill + ec50^hill)
    bile_acids_total ~ add(addSd_bile_acids_total)
  })
}
