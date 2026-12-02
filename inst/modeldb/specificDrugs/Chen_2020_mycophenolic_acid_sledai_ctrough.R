Chen_2020_mycophenolic_acid_sledai_ctrough <- function() {
  description <- paste(
    "Static exposure-response model for the SLE Disease Activity Index",
    "(SLEDAI, 0-105) as an inhibitory Emax function of the steady-state",
    "mycophenolic acid (MPA) trough concentration in children with",
    "systemic lupus erythematosus on twice-daily mycophenolate mofetil",
    "(Chen 2020): SLEDAI = E0 - Emax * Ctrough / (EC50 + Ctrough) with",
    "E0 = Emax = 105 (the",
    "SLEDAI scale maximum) fixed, log-normal between-subject variability on",
    "EC50 and a proportional residual error. There is no PK layer and no",
    "ODE: the individual pre-dose MPA concentration enters as the CTROUGH",
    "covariate column (ug/mL). One of four exposure-response",
    "models in the Chen_2020_mycophenolic_acid_* family (SLEDAI Emax and",
    "active-SLE logistic regression, each driven by AUC0-12 or Ctrough)."
  )
  reference <- paste(
    "Chen Y, Sun L, Xu H, Dong M, Mizuno T, Vinks AA, Brunner HI, Li Y,",
    "Li Z. PK/PD Study of Mycophenolate Mofetil in Children With Systemic",
    "Lupus Erythematosus to Inform Model-Based Precision Dosing. Front",
    "Pharmacol. 2020;11:605060. doi:10.3389/fphar.2020.605060. PMID:",
    "33488386. PMCID: PMC7819284. Parameter values are the",
    "'Ctrough-response model' block of Table 4."
  )
  vignette <- "Chen_2020_mycophenolic_acid"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "sledai (SLE Disease Activity Index score, 0-105 points; not a drug concentration)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual steady-state mycophenolic acid trough (pre-dose) plasma concentration on twice-daily mycophenolate mofetil.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma MPA (EMIT immunoassay, Siemens Viva-E; linear range",
        "0.1-15 ug/mL) at steady state on a stable MMF dose for at least 10",
        "weeks. Taken as the measured pre-dose sample, drawn 30 min before",
        "the morning MMF dose (Methods, 'Laboratory Analysis'); the paper",
        "does not say whether Ctrough is that measured value or a Bayesian",
        "prediction at the end of the 12 h interval. Mean (SD) 1.3 (1.0) in",
        "active and 2.5 (1.7) ug/mL in inactive SLE (Results). Enters the",
        "Emax term untransformed."
      ),
      source_name = "Ctrough"
    )
  )

  paper_specific_compartments <- c("sledai")

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 1L,
    age_range = "4-18 years",
    age_mean = "13.2 years (SD 2.8) (Supplementary Table S3)",
    weight_range = "18-73 kg (Supplementary Table S3)",
    weight_mean = "45.0 kg (SD 11.1) (Supplementary Table S3)",
    sex_female_pct = 83.6,
    race_ethnicity = "Chinese (single centre, Shanghai)",
    disease_state = paste(
      "Paediatric systemic lupus erythematosus (ACR criteria) on mycophenolate",
      "mofetil with prednisolone and hydroxychloroquine; 25 active (SLEDAI >=",
      "6, mean 13.4) and 42 inactive (mean SLEDAI 2.6) at the time of PK",
      "sampling (Table 1)."
    ),
    dose_range = paste(
      "Mycophenolate mofetil 20-40 mg/kg/day orally in two divided doses",
      "(maximum 1.5 g/day at initiation), as CellCept capsules (n = 21) or",
      "dispersible tablets (n = 46); mean 22.8-24.0 mg/kg/day by group",
      "(Table 1); 500-2000 mg per day (Supplementary Table S3)."
    ),
    regions = "China (Children's Hospital of Fudan University, Shanghai)",
    notes = paste(
      "Retrospective cross-sectional study, December 2015 to December 2017;",
      "one PK evaluation and one SLEDAI per patient. Patients on",
      "cyclosporine, tacrolimus or methotrexate were excluded. Fitting",
      "software not stated; 1000-sample bootstrap (991 successful) and a",
      "1000-replicate VPC (Figure 7B)."
    )
  )

  ini({
    # Chen 2020 Eq. 4 with gamma = 1 (Results: 'There was no improvement
    # when gamma (hill coefficient) was included'). Table 4 prints the
    # model as E = E0 - Emax * Ctrough / (EC50 + Ctrough) (Eq. 4).
    e0 <- fixed(105)
    label("Baseline SLEDAI at zero MPA exposure E0 (points)") # Table 4, Ctrough-response model, 'E0 105 (fixed)'; Results: fixed for lack of patients with SLEDAI > 22
    emax <- fixed(105)
    label("Maximum SLEDAI reduction Emax (points)") # Table 4, Ctrough-response model, 'EMAX 105 (fixed)'; Results: total inhibition of baseline, so Emax = E0
    lec50 <- log(0.0664)
    label("Log of the MPA trough concentration giving half-maximal SLEDAI reduction EC50 (log ug/mL)") # Table 4, Ctrough-response model, 'EC50 (ug/ml) 0.0664', RSE 14.1%, bootstrap median 0.0667 (95% CI 0.0485-0.0866)

    # Table 4 prints the IIV as 52.1 %CV; omega^2 = log(1 + 0.521^2).
    etalec50 ~ 0.2402 # Table 4, Ctrough-response model, IIV 'EC50 (%CV) 52.1', RSE 40.2%

    propSd <- 0.762
    label("Proportional residual error on SLEDAI (fraction)") # Table 4, Ctrough-response model, 'Proportional (%CV) 76.2', RSE 20.3%
  })

  model({
    ec50 <- exp(lec50 + etalec50)

    sledai <- e0 - emax * CTROUGH / (ec50 + CTROUGH)
    sledai ~ prop(propSd)
  })
}
