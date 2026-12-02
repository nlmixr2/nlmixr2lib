Chen_2020_mycophenolic_acid_sledai_auc <- function() {
  description <- paste(
    "Static exposure-response model for the SLE Disease Activity Index",
    "(SLEDAI, 0-105) as an inhibitory Emax function of the steady-state",
    "mycophenolic acid (MPA) AUC0-12 in children with systemic lupus",
    "erythematosus on twice-daily mycophenolate mofetil (Chen 2020):",
    "SLEDAI = E0 - Emax * AUC / (EC50 + AUC) with E0 = Emax = 105 (the",
    "SLEDAI scale maximum) fixed, log-normal between-subject variability on",
    "EC50 and a proportional residual error. There is no PK layer and no",
    "ODE: the individual AUC0-12 (a Bayesian estimate from four samples",
    "with the Woillard 2014 paediatric-SLE MPA model as prior) enters as",
    "the AUC_MPA_SS12 covariate column. One of four exposure-response",
    "models in the Chen_2020_mycophenolic_acid_* family (SLEDAI Emax and",
    "active-SLE logistic regression, each driven by AUC0-12 or Ctrough)."
  )
  reference <- paste(
    "Chen Y, Sun L, Xu H, Dong M, Mizuno T, Vinks AA, Brunner HI, Li Y,",
    "Li Z. PK/PD Study of Mycophenolate Mofetil in Children With Systemic",
    "Lupus Erythematosus to Inform Model-Based Precision Dosing. Front",
    "Pharmacol. 2020;11:605060. doi:10.3389/fphar.2020.605060. PMID:",
    "33488386. PMCID: PMC7819284. Parameter values are the 'AUC-response",
    "model' block of Table 4."
  )
  vignette <- "Chen_2020_mycophenolic_acid"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_MPA_SS12 covariate column)",
    concentration = "sledai (SLE Disease Activity Index score, 0-105 points; not a drug concentration)"
  )

  covariateData <- list(
    AUC_MPA_SS12 = list(
      description = "Individual steady-state mycophenolic acid AUC over the 12 h twice-daily mycophenolate mofetil dosing interval (AUC0-12).",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma MPA (EMIT immunoassay, Siemens Viva-E) on a stable MMF",
        "dose for at least 10 weeks. Each child's AUC0-12 was a maximum a",
        "posteriori Bayesian estimate in MW/Pharm++ from samples at 30 min",
        "pre-dose and 20 min, 1 h and 3 h post-dose, with the Woillard 2014",
        "paediatric-SLE MPA population PK model as prior. Median 40.6, range",
        "12.6-170.8 ug*h/mL; mean (SD) 32.4 (14.8) in active and 55.7 (31.1)",
        "in inactive SLE (Results). Not dose-normalised, unlike AUC_MPA.",
        "Enters the Emax term untransformed."
      ),
      source_name = "MPA AUC0-12"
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
      "software not stated; 1000-sample bootstrap (995 successful) and a",
      "1000-replicate VPC (Figure 7A)."
    )
  )

  ini({
    # Chen 2020 Eq. 3 with gamma = 1 (Results: 'There was no improvement
    # when gamma (hill coefficient) was included'). Table 4 prints the
    # model as E = E0 - Emax * AUC / (EC50 + AUC).
    e0 <- fixed(105)
    label("Baseline SLEDAI at zero MPA exposure E0 (points)") # Table 4, AUC-response model, 'E0 105 (fixed)'; Results: fixed for lack of patients with SLEDAI > 22
    emax <- fixed(105)
    label("Maximum SLEDAI reduction Emax (points)") # Table 4, AUC-response model, 'Emax 105 (fixed)'; Results: total inhibition of baseline, so Emax = E0
    lec50 <- log(1.97)
    label("Log of the MPA AUC0-12 giving half-maximal SLEDAI reduction EC50 (log ug*h/mL)") # Table 4, AUC-response model, 'EC50 (ug.h/ml) 1.97', RSE 14.3%, bootstrap median 1.99 (95% CI 1.43-2.54)

    # Table 4 prints the IIV as 31.6 %CV; omega^2 = log(1 + 0.316^2).
    etalec50 ~ 0.09518 # Table 4, AUC-response model, IIV 'EC50 (%CV) 31.6', RSE 49.4%

    propSd <- 0.767
    label("Proportional residual error on SLEDAI (fraction)") # Table 4, AUC-response model, 'Proportional (%CV) 76.7', RSE 18.5%
  })

  model({
    ec50 <- exp(lec50 + etalec50)

    sledai <- e0 - emax * AUC_MPA_SS12 / (ec50 + AUC_MPA_SS12)
    sledai ~ prop(propSd)
  })
}
