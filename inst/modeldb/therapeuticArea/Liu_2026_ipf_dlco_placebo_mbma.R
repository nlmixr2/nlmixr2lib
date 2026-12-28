Liu_2026_ipf_dlco_placebo_mbma <- function() {
  description <- paste(
    "MBMA. Placebo-arm disease-progression model of the change from baseline",
    "in the diffusing capacity of the lung for carbon monoxide as a percent",
    "of predicted (DLCO%) in idiopathic pulmonary fibrosis (IPF), fit in",
    "NONMEM 7.4 (FOCE-I) to the arm-mean changes of 20 placebo arms (2,650",
    "participants) from placebo-controlled randomized trials published",
    "2004-2024 (Liu 2026). The decline is linear in time with no intercept,",
    "dlcoppcfb = slope_placebo * t, slope_placebo = -0.403 percentage points",
    "per month, with an additive between-trial random effect on the slope",
    "(SD 0.181). No covariate was retained. The residual error is combined",
    "additive plus proportional, both SDs divided by sqrt(N_ARM), so the arm",
    "size is a required model input. The authors",
    "state that the linear form is an approximation valid only over the",
    "observed trial durations (12-130 weeks) and cannot capture a floor",
    "effect. The output is the PLAIN (not placebo-corrected) change from",
    "baseline of a placebo arm. Suitable simulation scope is study-arm-mean",
    "DLCO% change over roughly 3-30 months, NOT individual-patient DLCO.",
    "Companion placebo-arm models from the same paper:",
    "modellib('Liu_2026_ipf_mortality_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvcpp_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvc_placebo_mbma') and",
    "modellib('Liu_2026_ipf_6mwd_placebo_mbma').",
    sep = " "
  )

  reference <- paste(
    "Liu Y, et al. Construction and application of a disease progression",
    "model for the placebo group in clinical trials of idiopathic pulmonary",
    "fibrosis. BMC Pulm Med. 2026. doi:10.1186/s12890-026-04638-9.",
    "Final estimates are Supplementary Material 2 Table S5; the model",
    "structure is the NONMEM control stream in Supplementary Material 2",
    "Method 7 ('NONMEM codes of DLCO% model') and Equation 7 of Method 5.",
    sep = " "
  )

  vignette <- "Liu_2026_ipf_placebo"

  # DLCO percent predicted has no registered output state; the change from
  # baseline is kept paper-specific until a second DLCO model arrives.
  paper_specific_compartments <- c("dlcoppcfb")

  units <- list(
    time = "month (months since randomization)",
    dosing = "(no dose events; placebo arm only)",
    concentration = "% predicted (change from baseline in DLCO percent predicted, in percentage points)"
  )

  covariateData <- list(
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
    DLCO_PCTPRED = list(
      description = "Arm-mean baseline DLCO as a percent of the predicted value.",
      units = "% predicted",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9, Pearson p = 0.963) but not retained; the Discussion states the decline is unrelated to baseline over the observed 26.7-57.1% range."
    ),
    CONMED_ANTIFIBROTIC = list(
      description = "Whether the placebo arm received background antifibrotic therapy (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Supplementary Figure S9, Discussion) but not retained. Subgroup analysis only (Figure 4)."
    ),
    SEX_MALE_PCT = list(
      description = "Percentage of male participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9) but not retained. Subgroup analysis only (Figure 5)."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9) but not retained."
    ),
    SMOKE_PCT = list(
      description = "Percentage of current or former smokers in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9) but not retained."
    ),
    RACE_WHITE_PCT = list(
      description = "Percentage of White participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9) but not retained."
    ),
    DISEASE_DURATION = list(
      description = "Arm-mean time since IPF diagnosis.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S9) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2650L,
    n_studies = 18L,
    n_arms = 20L,
    age_range = "arm-mean age 65.1-71.0 years (median 67.6; Liu 2026 Table 1)",
    weight_range = "not reported",
    sex_female_pct = 23.6,
    race_ethnicity = "arm-level percentage White screened as a covariate; not tabulated in the main text",
    disease_state = "idiopathic pulmonary fibrosis, placebo arms of randomized drug trials",
    dose_range = "placebo only (with or without background antifibrotic therapy)",
    regions = "multinational",
    baseline_endpoint = "arm-mean baseline DLCO 26.7-52.6% predicted (median 45.8%; Table 1)",
    notes = paste(
      "Arm-level MBMA: each observation is one placebo arm's mean change",
      "from baseline in DLCO% at one time point. Male percentage 58.5-91.3%",
      "(median 76.4%), so sex_female_pct is 100 - 76.4. Literature search",
      "of PubMed, Embase and Cochrane Library to 12 November 2024 (PROSPERO",
      "CRD42024557923)."
    )
  )

  ini({
    slope_placebo <- -0.403
    label("Placebo-arm rate of change of DLCO percent predicted (%/month)") # Supplementary Material 2 Table S5 (DLCO%) 'theta B0' = 0.403 (RSE 10.9%; bootstrap median 0.406, 95% CI 0.336-0.475). The control stream writes EFT = -B0*Time with B0 > 0; the sign is carried here so that dlcoppcfb = slope_placebo * t.

    etaslope_placebo ~ 0.032761 # Supplementary Material 2 Table S5 'eta B0' = 0.181 (RSE 18.8%), read as an SD: 0.181^2 = 0.032761. Additive between-trial effect (control stream B0 = TVB0 + ETA(1)); the sign flip of the slope leaves a symmetric eta unchanged.

    addSd <- 3.886
    label("Additive residual SD on the DLCO percent-predicted change for an arm of one participant; the per-record SD is addSd / sqrt(N_ARM) (%)") # Supplementary Material 2 Table S5 'epsilon1' = 3.886 (RSE 25.6%), read as an SD. Control stream Y = EFT*(1+W*ERR(2)) + W*ERR(1), W = 1/SQRT(Size); ERR(1) is the additive term.

    propSd <- 1.643
    label("Proportional residual SD on the DLCO percent-predicted change for an arm of one participant; the per-record SD is propSd / sqrt(N_ARM) (fraction)") # Supplementary Material 2 Table S5 'epsilon2' = 1.643 (RSE 10.2%), read as an SD; ERR(2) of the control stream.
  })

  model({
    slope_i <- slope_placebo + etaslope_placebo

    dlcoppcfb <- slope_i * time

    # The control stream adds independent additive and proportional terms,
    # both scaled by W = 1/sqrt(N_ARM): variance W^2 * (addSd^2 + f^2 * propSd^2).
    addSdArm <- addSd / sqrt(N_ARM)
    propSdArm <- propSd / sqrt(N_ARM)
    dlcoppcfb ~ add(addSdArm) + prop(propSdArm) + combined2()
  })
}
