FDA_2007_metoprolol_sbp <- function() {
  description <- paste(
    "Log-linear exposure-response model for the change from baseline in",
    "trough sitting systolic blood pressure after 4 weeks of once-daily",
    "metoprolol succinate extended-release tablets (Toprol-XL) in",
    "hypertensive children and adolescents aged 6 to 17 years (Study 307A),",
    "driven by the steady-state metoprolol AUC(0-24) predicted from the",
    "individual post hoc parameters of the population PK model",
    "(FDA_2007_metoprolol). Fitted by the sponsor (AstraZeneca) with NONMEM",
    "FOCE-I and reported in the FDA Clinical Pharmacology Review of NDA",
    "19-962 pediatric supplement 033: change = E0 * exp(eta) + M * ln(AUC)",
    "with additive residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 19-962 SE5-033",
    "(Toprol-XL, metoprolol succinate extended-release tablets; AstraZeneca),",
    "pediatric supplement, Clinical Pharmacology Review dated 2006-10-18",
    "(action date 2007-07-18). Pharmacometrics review section 4.1.1: PK/PD",
    "model equations p. 82, Table 3 'Summary parameters in the final PK/PD",
    "model for the change in SBP' p. 83, Table B demographics p. 69,",
    "Table 1 Bayesian exposure p. 82. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/019962s033_metoprolol_ToprolXL-ClinPharmRev.pdf"
  )
  vignette <- "FDA_2007_metoprolol"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL", sbpcfb = "mmHg")

  covariateData <- list(
    AUC_METOPROLOL = list(
      description = "Steady-state metoprolol plasma AUC over the 24 h dosing interval",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as its natural logarithm. In the source it is the AUC(0-24) at steady state simulated from each patient's post hoc Bayesian PK parameters of the final population PK model (FDA_2007_metoprolol); at steady state this equals 1000 * DOSE / CL with the dose in mg and CL/F in L/h. Range in the PK/PD dataset 42.2-2745 h*ng/mL (median 440; review Table 1 p. 82). Only metoprolol-treated patients were analysed, so AUC must be positive.",
      source_name = "AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 1L,
    studies = "AstraZeneca Study 307A (4-week double-blind, placebo-controlled dose-ranging study; one trough blood pressure change and one exposure value per metoprolol-treated patient).",
    age_range = "6.7-17.1 years",
    age_median = "13.5 years",
    weight_range = "22.0-160 kg",
    weight_median = "71.0 kg",
    sex_female_pct = 27.7,
    race_ethnicity = c(White = 66.2, Black = 30.8, Asian = 1.5, Other = 1.5),
    disease_state = "Pediatric hypertension",
    dose_range = "Toprol-XL 12.5-200 mg orally once daily (median 100 mg; target 0.2, 1.0 or 2.0 mg/kg).",
    notes = "Demographics from Table B of the review (p. 69): 43/20/1/1 White/Black/Asian/Other and 47/18 male/female; observed change in SBP median -7 mmHg (range -31 to 15)."
  )

  ini({
    # Final PK/PD model (sponsor), Table 3 p. 83 of the review; equations
    # E0 = THETA(1)*EXP(ETA(1)), M = THETA(2), Y = E0 + M*LOG(AUC) + EPS(1).
    le0 <- log(8.35)
    label("Intercept E0 of the log-linear AUC relationship (mmHg)") # Table 3 theta1 E0_AUC = 8.35 (SE 53.2%)

    slope <- -2.38
    label("Slope M on ln(AUC(0-24)) of the change in systolic blood pressure (mmHg)") # Table 3 theta2 M_AUC = -2.38 (SE 30.0%)

    etale0 ~ 0.295 # Table 3 omega1^2 E0_AUC = 0.295 (SE 78.0%)

    addSd <- sqrt(38.8)
    label("Additive residual SD of the change in systolic blood pressure (mmHg)") # Table 3 sigma^2 'Residual variance' = 38.8 (SE 30.2%)
  })

  model({
    e0 <- exp(le0 + etale0)
    sbpcfb <- e0 + slope * log(AUC_METOPROLOL)
    sbpcfb ~ add(addSd)
  })
}
