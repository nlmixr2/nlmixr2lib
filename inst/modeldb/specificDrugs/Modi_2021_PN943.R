Modi_2021_PN943 <- function() {
  description <- paste(
    "Direct-effect sigmoid Emax (Hill) concentration-receptor occupancy",
    "model for PN-943, a gastrointestinal-restricted oral peptide",
    "antagonist of the alpha4beta7 integrin, in healthy adult volunteers.",
    "Percent alpha4beta7 receptor occupancy on circulating memory CD4+",
    "T cells is RO = E0 + (Emax - E0) / (1 + (EC50 / C)^gamma), with E0",
    "12.5%, a plateau of 107.2%, EC50 0.69 ng/mL and gamma 0.65, fitted",
    "to pooled single- and multiple-dose PN-943 plasma concentration and",
    "receptor-occupancy pairs by nonlinear least squares in GraphPad",
    "Prism. PD-only model: the PN-943 plasma concentration is supplied as",
    "the time-varying covariate CP_PN943_NGML (the paper characterises",
    "the pharmacokinetics by non-compartmental analysis only).",
    "Typical-value model; no between-subject or residual variability is",
    "reported.",
    sep = " "
  )

  reference <- paste(
    "Modi NB, Cheng X, Mattheakis L, Hwang CC, Nawabi R, Liu D,",
    "Gupta S. (2021). Single- and Multiple-Dose Pharmacokinetics and",
    "Pharmacodynamics of PN-943, a Gastrointestinal-Restricted Oral",
    "Peptide Antagonist of alpha4beta7, in Healthy Volunteers.",
    "Clinical Pharmacology in Drug Development 10(11):1263-1278.",
    "doi:10.1002/cpdd.946.",
    sep = " "
  )

  vignette <- "Modi_2021_PN943"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external PN-943 plasma-concentration covariate)",
    concentration = "(observation ro is the percent alpha4beta7 receptor occupancy on memory CD4+ T cells, %; driving covariate CP_PN943_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_PN943_NGML = list(
      description = "Instantaneous PN-943 plasma concentration at the time of the receptor-occupancy blood sample, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the sigmoid Emax term (EC50 / CP_PN943_NGML)^gamma; at 0",
        "ng/mL the occupancy equals E0. Modi 2021 regressed the observed",
        "receptor occupancy on the PN-943 plasma concentration measured",
        "by LC-MS/MS (calibration range 0.200-100 ng/mL; Methods 'Sample",
        "Analysis Method'). Figure 4 shows concentrations from about 0.2",
        "to 70 ng/mL. Observed mean Cmax ranged from 0.745 ng/mL (100 mg",
        "fed, day 1; Table 2) to 23.5 ng/mL (1400 mg single dose; Table",
        "1)."
      ),
      source_name = "PN-943 plasma concentration (C)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 107L,
    n_studies = 2L,
    age_range = "18-55 years (inclusion); mean 28.7 (SAD), 30.9 (MAD), 25.1 (study 2)",
    weight_range = "mean 74.6 kg (SAD), 76.1 kg (MAD), 71.9 kg (study 2); BMI 18-30 kg/m^2 (inclusion)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(White = 71.0, Black = 3.7, Asian = 15.0, Other = 9.3),
    disease_state = "Healthy adult volunteers.",
    dose_range = paste(
      "Study 1: single oral doses of 100, 300 (fasted and after a",
      "high-fat meal), 1000 and 1400 mg; once-daily 100-1000 mg for 14",
      "days (fed and fasted cohorts); 900 mg once daily and 450 mg twice",
      "daily for 5 days (crossover); liquid solution. Study 2: 450 mg",
      "twice daily for 5 days as liquid solution and as an",
      "immediate-release tablet (crossover)."
    ),
    regions = "Australia (Nucleus Network, Melbourne)",
    notes = paste(
      "Study 1 enrolled 97 healthy men (40 single ascending dose, 57",
      "multiple ascending dose; 8 active and 2 placebo per cohort).",
      "Study 2 enrolled 10 healthy men and women (sex split not",
      "reported). Race percentages pool the three columns of Table S1",
      "(76 White, 4 Black or African American, 16 Asian, 10 Other of",
      "107). The paper does not state which subjects contributed the",
      "concentration-occupancy pairs of Figure 4; the figure shows",
      "several hundred points spanning the single- and multiple-dose",
      "concentration range. Receptor occupancy was measured by flow",
      "cytometry on vedolizumab+ memory CD4+ T cells in whole blood."
    )
  )

  ini({
    # Modi 2021 Table 7 'Concentration-Receptor Occupancy Relationship',
    # estimate (95% CI); equation in Methods 'Pharmacokinetic/
    # Pharmacodynamic Analysis'. Fitted in GraphPad Prism 9.0.0.
    le0 <- log(12.5)
    label("Baseline receptor occupancy at zero concentration, E0 (%)") # Table 7 'E0, %' = 12.5 (10.4-14.0)
    lrmax_ro <- log(107.2)
    label("Plateau receptor occupancy at saturating concentration, Emax (%)") # Table 7 'Emax, %' = 107.2 (100.8-117.3); a level, span Emax - E0 = 94.7% (Results)
    lec50 <- log(0.69)
    label("PN-943 plasma concentration at half the E0-to-Emax span, EC50 (ng/mL)") # Table 7 'EC50, ng/mL' = 0.69 (0.55-0.95)
    lhill <- log(0.65)
    label("Hill coefficient of the concentration-occupancy relationship, gamma (unitless)") # Table 7 'gamma' = 0.65 (0.52-0.77)

    # Prism least-squares fit: no between-subject variability and no
    # residual SD are reported (Figure 4 prints only R^2 = 0.8859).
    addSd <- fixed(0)
    label("Additive residual error SD on receptor occupancy; not reported in source (%)")
  })

  model({
    e0 <- exp(le0)
    rmax_ro <- exp(lrmax_ro)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Methods: RO = E0 + (Emax - E0) / (1 + (EC50 / C)^gamma), written in
    # the equivalent form that is finite at C = 0 (where RO = E0).
    ro <- e0 + (rmax_ro - e0) * CP_PN943_NGML^hill / (ec50^hill + CP_PN943_NGML^hill)
    ro ~ add(addSd)
  })
}
