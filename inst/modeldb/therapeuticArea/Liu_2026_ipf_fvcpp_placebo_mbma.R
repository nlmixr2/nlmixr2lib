Liu_2026_ipf_fvcpp_placebo_mbma <- function() {
  description <- paste(
    "MBMA. Placebo-arm disease-progression model of the change from baseline",
    "in forced vital capacity percent predicted (FVC%) in idiopathic",
    "pulmonary fibrosis (IPF), fit in NONMEM 7.4 (FOCE-I) to the arm-mean",
    "changes of 25 placebo arms (3,356 participants) from placebo-controlled",
    "randomized trials published 2004-2024 (Liu 2026). The decline approaches",
    "a plateau exponentially, fvcppcfb = -emax * (1 - exp(-kel * t)), with",
    "kel fixed at 0.0452 /month (half the plateau at 15.3 months) and a",
    "maximal decline emax = 13.2 percentage points at the reference arm-mean",
    "baseline of 73.1% predicted, scaled by (FVC_PCTPRED / 73.1)^2.09 so",
    "arms with better baseline lung function decline more. Between-trial",
    "variability is exponential on emax (SD 0.292). The additive residual SD",
    "is divided by sqrt(N_ARM), so the arm size is a required model input.",
    "The output is the PLAIN (not placebo-corrected) change from baseline of",
    "a placebo arm. Suitable simulation scope is study-arm-mean FVC% change",
    "over roughly 3-30 months, NOT individual-patient FVC. Companion",
    "placebo-arm models from the same paper:",
    "modellib('Liu_2026_ipf_mortality_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvc_placebo_mbma'),",
    "modellib('Liu_2026_ipf_6mwd_placebo_mbma') and",
    "modellib('Liu_2026_ipf_dlco_placebo_mbma').",
    sep = " "
  )

  reference <- paste(
    "Liu Y, et al. Construction and application of a disease progression",
    "model for the placebo group in clinical trials of idiopathic pulmonary",
    "fibrosis. BMC Pulm Med. 2026. doi:10.1186/s12890-026-04638-9.",
    "Final estimates are Supplementary Material 2 Table S5; the covariate",
    "model is main-text Equation 1; the model structure is the NONMEM",
    "control stream in Supplementary Material 2 Method 7 ('NONMEM codes of",
    "FVC% model') and Equation 6 of Method 5.",
    sep = " "
  )

  vignette <- "Liu_2026_ipf_placebo"

  units <- list(
    time = "month (months since randomization)",
    dosing = "(no dose events; placebo arm only)",
    concentration = "% predicted (change from baseline in FVC percent predicted, in percentage points)"
  )

  covariateData <- list(
    FVC_PCTPRED = list(
      description = "Arm-mean baseline forced vital capacity as a percent of the reference-equation predicted value.",
      units = "% predicted",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on emax, (FVC_PCTPRED / 73.1)^2.09 (main-text Equation 1; control stream TVEM = THETA(1)*(Baseline/73.1)**THETA(3)). 73.1 is the median arm baseline (Table 1: 55.2-81.7%).",
      source_name = "Baseline"
    ),
    N_ARM = list(
      description = "Number of participants in the placebo arm behind the arm-mean change of the record (the source's 'Size').",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Enters only the residual weight W = 1/sqrt(N_ARM) of the control stream. Must be strictly positive.",
      source_name = "Size"
    )
  )

  covariatesDataExcluded <- list(
    SEX_MALE_PCT = list(
      description = "Percentage of male participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Entered in forward selection (Supplementary Table S4 models 4-9; best (Male-79)*theta, dOFV -6.504) but removed in backward elimination (model 10, dOFV +5.561 < 6.63). Subgroup analysis only (Figure 5)."
    ),
    CONMED_ANTIFIBROTIC = list(
      description = "Whether the placebo arm received background antifibrotic therapy (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Supplementary Figure S5, Discussion) but not retained. Subgroup analysis only (Figure 4)."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S5) but not retained."
    ),
    SMOKE_PCT = list(
      description = "Percentage of current or former smokers in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S5) but not retained."
    ),
    RACE_WHITE_PCT = list(
      description = "Percentage of White participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S5) but not retained."
    ),
    DISEASE_DURATION = list(
      description = "Arm-mean time since IPF diagnosis.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S5) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3356L,
    n_studies = 22L,
    n_arms = 25L,
    age_range = "arm-mean age 64.8-71.6 years (median 67.6; Liu 2026 Table 1)",
    weight_range = "not reported",
    sex_female_pct = 21.0,
    race_ethnicity = "arm-level percentage White screened as a covariate; not tabulated in the main text",
    disease_state = "idiopathic pulmonary fibrosis, placebo arms of randomized drug trials",
    dose_range = "placebo only (with or without background antifibrotic therapy)",
    regions = "multinational",
    baseline_endpoint = "arm-mean baseline FVC 55.2-81.7% predicted (median 73.1%; Table 1)",
    notes = paste(
      "Arm-level MBMA: each observation is one placebo arm's mean change",
      "from baseline in FVC% predicted at one time point. Male percentage",
      "58.5-91.3% (median 79.0%), so sex_female_pct is 100 - 79.0.",
      "Literature search of PubMed, Embase and Cochrane Library to",
      "12 November 2024 (PROSPERO CRD42024557923)."
    )
  )

  ini({
    lemax <- log(13.2)
    label("Log of the maximal placebo-arm decline in FVC percent predicted at a baseline of 73.1% predicted (%)") # Supplementary Material 2 Table S5 (FVC%) 'theta Emax' = 13.2 (RSE 6.5%; bootstrap median 13.2, 95% CI 11.9-14.8); main-text Equation 1.

    lkonset <- fixed(log(0.0452))
    label("Log of the first-order rate constant of the approach to the plateau decline (1/month)") # Supplementary Material 2 Table S5 'theta K' = 0.0452 (Fixed); control stream '$THETA 0.0452,Fixed;k'. Discussion: half of the maximal decline at 15.3 months = log(2)/0.0452.

    cov_fvc_pctpred_emax <- 2.09
    label("Power exponent of the arm baseline FVC percent predicted (relative to 73.1) on emax (unitless)") # Supplementary Material 2 Table S5 'theta Baseline on Emax' = 2.09 (RSE 34.9%; bootstrap median 2.03, 95% CI 0.247-3.14); main-text Equation 1.

    etalemax ~ 0.085264 # Supplementary Material 2 Table S5 'eta Emax' = 0.292 (RSE 16.9%), read as an SD: 0.292^2 = 0.085264. Between-trial variability; the control stream's ETA(2) on k is $OMEGA 0 FIX and is not carried.

    addSd <- 6.701
    label("Additive residual SD on the FVC percent-predicted change for an arm of one participant; the per-record SD is addSd / sqrt(N_ARM) (%)") # Supplementary Material 2 Table S5 'epsilon' = 6.701 (RSE 11.4%), read as an SD. Control stream Y = EFT + ERR(1)*W, W = 1/SQRT(Size).
  })

  model({
    konset <- exp(lkonset)
    emax <- exp(lemax + etalemax) * (FVC_PCTPRED / 73.1)^cov_fvc_pctpred_emax

    fvcppcfb <- -emax * (1 - exp(-konset * time))

    addSdArm <- addSd / sqrt(N_ARM)
    fvcppcfb ~ add(addSdArm)
  })
}
