VeyratFollet_2000_docetaxel_ttp <- function() {
  description <- paste(
    "Weibull time-to-progression (TTP) hazard model for docetaxel in",
    "non-small-cell lung cancer (Veyrat-Follet 2000, 151 patients from six",
    "phase II studies). The log hazard is theta1 + theta2 * log(t) plus linear",
    "effects of the time-varying cumulative docetaxel plasma AUC",
    "(AUC_DOCETAXEL_CUM, which delays progression), baseline",
    "alpha1-acid glycoprotein (AAG) and two or more disease sites (MET_GE2),",
    "both of which hasten progression. Time is in months (unprinted in the",
    "source; see the vignette). The output sur is the probability of remaining",
    "free of progression. Sister models: VeyratFollet_2000_docetaxel_os",
    "(death) and VeyratFollet_2000_docetaxel_dropout (drop-out).",
    sep = " "
  )
  reference <- paste(
    "Veyrat-Follet C, Bruno R, Olivares R, Rhodes GR, Chaikin P. Clinical",
    "trial simulation of docetaxel in patients with cancer as a tool for",
    "dosage optimization. Clin Pharmacol Ther. 2000;68(6):677-687.",
    "doi:10.1067/mcp.2000.111948",
    sep = " "
  )
  vignette <- "VeyratFollet_2000_docetaxel"

  units <- list(
    time = "month",
    dosing = "n/a (no dose events; docetaxel acts through the time-varying AUC_DOCETAXEL_CUM covariate)",
    concentration = "probability (sur is the probability of remaining free of progression, 0-1)"
  )

  paper_specific_parameters <- c("pow_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of disease progression",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_DOCETAXEL_CUM = list(
      description = "Cumulative docetaxel plasma AUC accrued from the first cycle up to the record's time: the sum of the per-cycle AUCs (dose / individual clearance) of the cycles given so far.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      source_name = "Cumulative AUC (Table II)",
      notes = paste(
        "Time-varying, stepping up at the start of each 3-weekly cycle (supply it as a data column; rxode2 carries it forward between records).",
        "Veyrat-Follet 2000 derived the per-cycle AUC from the individual Bayesian clearance of the Bruno 1996 popPK model; Table I gives a first-cycle AUC of 5.42 +/- 2.3 ug*h/mL (range 2.42-16.5).",
        "Uncentred: the source equation adds theta3 * X(t) to the log hazard.",
        "For this model only the values up to the time of progression matter, so the carry-forward question raised for the death model (see VeyratFollet_2000_docetaxel_os) does not arise: treatment stops at progression.",
        sep = " "
      )
    ),
    AAG = list(
      description = "Baseline serum alpha1-acid glycoprotein concentration.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "AAG (Table II); alpha1-acid glycoprotein (Table I)",
      notes = "Time-fixed at baseline. Uncentred linear effect on the log hazard. Table I: mean 1.56 g/L (SD 0.56, range 0.65-3.05); the paper's high-AAG subgroup is AAG > 1.92 g/L (75th percentile)."
    ),
    MET_GE2 = list(
      description = "Two or more disease sites (organs involved) at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fewer than two disease sites)",
      source_name = ">=2 disease sites (Table I and Table II)",
      notes = paste(
        "Time-fixed at baseline. 108 of 151 patients (72%) had two or more disease sites (Table I); the Results call it '2 or more organs involved'.",
        "The paper does not say whether the primary (lung) site counts as one of the disease sites; the canonical MET_GE2 counts metastatic sites, so code the paper's organ count here and see the vignette Assumptions.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 151L,
    n_studies = 6L,
    age_range = "38-79 years",
    age_mean = "58.5 years (SD 9.1)",
    weight_range = "not reported (body surface area 1.37-2.37 m^2, mean 1.84)",
    sex_female_pct = 37.1,
    race_ethnicity = "not reported",
    disease_state = "Non-small-cell lung cancer, first- or second-line docetaxel (six open, nonrandomized, multicentre phase II trials)",
    dose_range = "Docetaxel 75 or 100 mg/m^2 as a 1-hour IV infusion every 3 weeks (144 of 151 patients, 95.4%, at 100 mg/m^2)",
    regions = "Europe and the United States",
    n_progressions = 127L,
    notes = paste(
      "Table I (baseline characteristics) and Methods, Docetaxel data.",
      "151 of the 189 patients with docetaxel pharmacokinetics were evaluable for efficacy. Median TTP 14.1 weeks; 127 progressions (Table III).",
      "Baseline albumin 39.1 g/L (SD 5.0); AAG 1.56 g/L (SD 0.56); median clearance 37.3 L/h; first-cycle AUC 5.42 ug*h/mL (SD 2.3).",
      sep = " "
    )
  )

  ini({
    # Table II, 'Time to progression' column. Log hazard (Methods, Parametric
    # regression models): log(lambda(t)) = theta1 + theta2*log(t) +
    # sum(theta_i * X_i(t)). Each estimate sits at the midpoint of its printed
    # 95% CI. The time unit is not printed; months is the reading under which
    # the drop-out model reproduces the observed drop-out fraction and this
    # model the median TTP (see the vignette).
    lhaz_rate <- -3.44
    label("Intercept theta1 of the log hazard of progression; natural log of the hazard scale exp(theta1), whose unit is 1/month^(1 + theta2) (ln 1/month^1.762)") # Table II TTP: theta1 = -3.44 (95% CI -4.19; -2.69)
    pow_haz <- 0.762
    label("Coefficient theta2 of log(time) in the log hazard of progression; Weibull shape minus 1 (unitless)") # Table II TTP: theta2 = 0.762 (95% CI 0.569; 0.955)
    cov_auc_docetaxel_cum_haz <- -0.0395
    label("Change in the log hazard of progression per ug*h/mL of cumulative docetaxel AUC (mL/(ug*h))") # Table II TTP: theta3 cumulative AUC = -0.0395 (95% CI -0.0527; -0.0263)
    cov_aag_haz <- 1.21
    label("Change in the log hazard of progression per g/L of baseline AAG (L/g)") # Table II TTP: theta4 AAG = 1.21 (95% CI 0.704; 1.72)
    cov_metge2_haz <- 0.739
    label("Change in the log hazard of progression with two or more disease sites (unitless)") # Table II TTP: theta5 >=2 disease sites = 0.739 (95% CI 0.408; 1.07)
  })

  model({
    # Weibull hazard; t^pow_haz is finite (zero) at t = 0 because pow_haz > 0.
    hazard <- exp(lhaz_rate + cov_auc_docetaxel_cum_haz * AUC_DOCETAXEL_CUM +
      cov_aag_haz * AAG + cov_metge2_haz * MET_GE2) * t^pow_haz

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
