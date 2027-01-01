Liu_2026_ipf_fvc_placebo_mbma <- function() {
  description <- paste(
    "MBMA. Placebo-arm disease-progression model of the change from baseline",
    "in absolute forced vital capacity (FVC, mL) in idiopathic pulmonary",
    "fibrosis (IPF), fit in NONMEM 7.4 (FOCE-I) to the arm-mean changes of",
    "26 placebo arms (3,089 participants) from placebo-controlled randomized",
    "trials published 2004-2024 (Liu 2026). The decline approaches a plateau",
    "exponentially, fvccfb = -emax * (1 - exp(-kel * t)), with kel fixed at",
    "0.0697 /month (half the plateau at 9.9 months) and a maximal decline",
    "emax = 332 mL at the reference arm-mean baseline of 2768 mL, scaled by",
    "(FVC_BL / 2768)^2.64 so arms with a larger baseline FVC decline more.",
    "Between-trial variability is exponential on emax (SD 0.277). The",
    "residual error is proportional and its SD is divided by sqrt(N_ARM), so",
    "the arm size is a required model input. The output is the PLAIN (not",
    "placebo-corrected) change from baseline of a placebo arm. Suitable",
    "simulation scope is study-arm-mean FVC change over roughly 3-30 months,",
    "NOT individual-patient FVC. Companion placebo-arm models from the same",
    "paper: modellib('Liu_2026_ipf_mortality_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvcpp_placebo_mbma'),",
    "modellib('Liu_2026_ipf_6mwd_placebo_mbma') and",
    "modellib('Liu_2026_ipf_dlco_placebo_mbma').",
    sep = " "
  )

  reference <- paste(
    "Liu Y, et al. Construction and application of a disease progression",
    "model for the placebo group in clinical trials of idiopathic pulmonary",
    "fibrosis. BMC Pulm Med. 2026. doi:10.1186/s12890-026-04638-9.",
    "Final estimates are Supplementary Material 2 Table S5; the covariate",
    "model is main-text Equation 2; the model structure is the NONMEM",
    "control stream in Supplementary Material 2 Method 7 ('NONMEM codes of",
    "FVCmL model') and Equation 6 of Method 5.",
    sep = " "
  )

  vignette <- "Liu_2026_ipf_placebo"

  # Absolute-FVC change from baseline has no registered output state (only
  # the percent-predicted fvcpp / fvcppcfb are registered); kept paper-specific
  # until a second model of absolute FVC arrives.
  paper_specific_compartments <- c("fvccfb")

  units <- list(
    time = "month (months since randomization)",
    dosing = "(no dose events; placebo arm only)",
    concentration = "mL (change from baseline in absolute FVC)"
  )

  covariateData <- list(
    FVC_BL = list(
      description = "Arm-mean baseline absolute forced vital capacity.",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on emax, (FVC_BL / 2768)^2.64 (main-text Equation 2; control stream TVEM = THETA(1)*(Baseline/2768)**THETA(3)). Table 1 gives the median arm baseline as 2763 mL (range 2300-3083.6 mL); the equation and control stream normalise by 2768 mL, which is kept.",
      source_name = "Baseline"
    ),
    N_ARM = list(
      description = "Number of participants in the placebo arm behind the arm-mean change of the record (the source's 'Size').",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Enters only the residual weight W = 1/sqrt(N_ARM) of the control stream, Y = EFT*(1+W*ERR(1)). Must be strictly positive.",
      source_name = "Size"
    )
  )

  covariatesDataExcluded <- list(
    SEX_MALE_PCT = list(
      description = "Percentage of male participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S7) but not retained. Subgroup analysis only (Figure 5)."
    ),
    CONMED_ANTIFIBROTIC = list(
      description = "Whether the placebo arm received background antifibrotic therapy (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Supplementary Figure S7, Discussion) but not retained. Subgroup analysis only (Figure 4)."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S7) but not retained."
    ),
    SMOKE_PCT = list(
      description = "Percentage of current or former smokers in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S7) but not retained."
    ),
    RACE_WHITE_PCT = list(
      description = "Percentage of White participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S7) but not retained."
    ),
    DISEASE_DURATION = list(
      description = "Arm-mean time since IPF diagnosis.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S7) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3089L,
    n_studies = 24L,
    n_arms = 26L,
    age_range = "arm-mean age 63.2-72.1 years (median 68.0; Liu 2026 Table 1)",
    weight_range = "not reported",
    sex_female_pct = 23.1,
    race_ethnicity = "arm-level percentage White screened as a covariate; not tabulated in the main text",
    disease_state = "idiopathic pulmonary fibrosis, placebo arms of randomized drug trials",
    dose_range = "placebo only (with or without background antifibrotic therapy)",
    regions = "multinational",
    baseline_endpoint = "arm-mean baseline FVC 2300-3083.6 mL (median 2763 mL; Table 1)",
    notes = paste(
      "Arm-level MBMA: each observation is one placebo arm's mean change",
      "from baseline in absolute FVC at one time point. Male percentage",
      "58.5-91.3% (median 76.9%), so sex_female_pct is 100 - 76.9.",
      "Literature search of PubMed, Embase and Cochrane Library to",
      "12 November 2024 (PROSPERO CRD42024557923)."
    )
  )

  ini({
    lemax <- log(332)
    label("Log of the maximal placebo-arm decline in absolute FVC at a baseline of 2768 mL (mL)") # Supplementary Material 2 Table S5 (FVCmL) 'theta Emax' = 332 (RSE 7.4%; bootstrap median 344, 95% CI 298-498); main-text Equation 2.

    lkonset <- fixed(log(0.0697))
    label("Log of the first-order rate constant of the approach to the plateau decline (1/month)") # Supplementary Material 2 Table S5 'theta K' = 0.0697 (Fixed); control stream '$THETA 0.0697,Fixed; k'. Discussion: half of the maximal decline at 9.9 months = log(2)/0.0697.

    cov_fvc_bl_emax <- 2.64
    label("Power exponent of the arm baseline FVC (relative to 2768 mL) on emax (unitless)") # Supplementary Material 2 Table S5 'theta Baseline on Emax' = 2.64 (RSE 41.3%; bootstrap median 2.64, 95% CI 0.026-5.97); main-text Equation 2.

    etalemax ~ 0.076729 # Supplementary Material 2 Table S5 'eta Emax' = 0.277 (RSE 16.9%), read as an SD: 0.277^2 = 0.076729. Between-trial variability; the control stream's ETA(2) on k is $OMEGA 0 FIX and is not carried.

    propSd <- 2.775
    label("Proportional residual SD on the FVC change for an arm of one participant; the per-record SD is propSd / sqrt(N_ARM) (fraction)") # Supplementary Material 2 Table S5 'epsilon' = 2.775 (RSE 9.6%), read as an SD. Control stream Y = EFT*(1+W*ERR(1)), W = 1/SQRT(Size).
  })

  model({
    konset <- exp(lkonset)
    emax <- exp(lemax + etalemax) * (FVC_BL / 2768)^cov_fvc_bl_emax

    fvccfb <- -emax * (1 - exp(-konset * time))

    propSdArm <- propSd / sqrt(N_ARM)
    fvccfb ~ prop(propSdArm)
  })
}
