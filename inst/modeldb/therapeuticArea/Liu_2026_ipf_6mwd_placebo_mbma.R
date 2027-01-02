Liu_2026_ipf_6mwd_placebo_mbma <- function() {
  description <- paste(
    "MBMA. Placebo-arm disease-progression model of the change from baseline",
    "in 6-minute walk distance (6MWD) in idiopathic pulmonary fibrosis (IPF),",
    "fit in NONMEM 7.4 (FOCE-I) to the arm-mean changes of 21 placebo arms",
    "(2,898 participants) from placebo-controlled randomized trials published",
    "2004-2024 (Liu 2026). The decline is linear in time with no intercept,",
    "walk_distcfb = slope_placebo * t, slope_placebo = -2.39 m/month, with an",
    "additive between-trial random effect on the slope (SD 1.487 m/month). No",
    "covariate was retained. The additive residual SD is divided by",
    "sqrt(N_ARM), so the arm size is a required model input. The authors",
    "state that the linear form is an approximation valid only over the",
    "observed trial durations (12-130 weeks) and cannot capture a floor",
    "effect. The output is the PLAIN (not placebo-corrected) change from",
    "baseline of a placebo arm. Suitable simulation scope is study-arm-mean",
    "6MWD change over roughly 3-30 months, NOT individual-patient 6MWD.",
    "Companion placebo-arm models from the same paper:",
    "modellib('Liu_2026_ipf_mortality_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvcpp_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvc_placebo_mbma') and",
    "modellib('Liu_2026_ipf_dlco_placebo_mbma').",
    sep = " "
  )

  reference <- paste(
    "Liu Y, et al. Construction and application of a disease progression",
    "model for the placebo group in clinical trials of idiopathic pulmonary",
    "fibrosis. BMC Pulm Med. 2026. doi:10.1186/s12890-026-04638-9.",
    "Final estimates are Supplementary Material 2 Table S5; the model",
    "structure is the NONMEM control stream in Supplementary Material 2",
    "Method 7 ('NONMEM codes of 6MWD model') and Equation 7 of Method 5.",
    sep = " "
  )

  vignette <- "Liu_2026_ipf_placebo"

  units <- list(
    time = "month (months since randomization)",
    dosing = "(no dose events; placebo arm only)",
    concentration = "m (change from baseline in 6-minute walk distance)"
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
    WALK_DIST_BL = list(
      description = "Arm-mean baseline 6-minute walk distance.",
      units = "m",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained; the Discussion states the decline is unrelated to baseline over the observed 267-458 m range."
    ),
    CONMED_ANTIFIBROTIC = list(
      description = "Whether the placebo arm received background antifibrotic therapy (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Supplementary Figure S11, Discussion) but not retained. Subgroup analysis only (Figure 4)."
    ),
    SEX_MALE_PCT = list(
      description = "Percentage of male participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained. Subgroup analysis only (Figure 5)."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained."
    ),
    SMOKE_PCT = list(
      description = "Percentage of current or former smokers in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained."
    ),
    RACE_WHITE_PCT = list(
      description = "Percentage of White participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained."
    ),
    DISEASE_DURATION = list(
      description = "Arm-mean time since IPF diagnosis.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S11) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2898L,
    n_studies = 20L,
    n_arms = 21L,
    age_range = "arm-mean age 64.8-71.6 years (median 67.8; Liu 2026 Table 1)",
    weight_range = "not reported",
    sex_female_pct = 23.1,
    race_ethnicity = "arm-level percentage White screened as a covariate; not tabulated in the main text",
    disease_state = "idiopathic pulmonary fibrosis, placebo arms of randomized drug trials",
    dose_range = "placebo only (with or without background antifibrotic therapy)",
    regions = "multinational",
    baseline_endpoint = "arm-mean baseline 6MWD 267.7-458.4 m (median 398.6 m; Table 1)",
    notes = paste(
      "Arm-level MBMA: each observation is one placebo arm's mean change",
      "from baseline in 6MWD at one time point. Male percentage 58.5-83.9%",
      "(median 76.9%), so sex_female_pct is 100 - 76.9. Literature search",
      "of PubMed, Embase and Cochrane Library to 12 November 2024 (PROSPERO",
      "CRD42024557923)."
    )
  )

  paper_specific_compartments <- c("walk_distcfb")

  ini({
    slope_placebo <- -2.39
    label("Placebo-arm rate of change of 6-minute walk distance (m/month)") # Supplementary Material 2 Table S5 (6MWD) 'theta B0' = 2.39 (RSE 15.0%; bootstrap median 2.39, 95% CI 1.75-2.97). The control stream writes EFT = -B0*Time with B0 > 0; the sign is carried here so that walk_distcfb = slope_placebo * t.

    etaslope_placebo ~ 2.211169 # Supplementary Material 2 Table S5 'eta B0' = 1.487 (RSE 17.6%), read as an SD: 1.487^2 = 2.211169. Additive between-trial effect (control stream B0 = TVB0 + ETA(1)); the sign flip of the slope leaves a symmetric eta unchanged.

    addSd <- 53.198
    label("Additive residual SD on the 6MWD change for an arm of one participant; the per-record SD is addSd / sqrt(N_ARM) (m)") # Supplementary Material 2 Table S5 'epsilon1' = 53.198 (RSE 12.7%), read as an SD. Control stream Y = EFT + W*ERR(1), W = 1/SQRT(Size).
  })

  model({
    slope_i <- slope_placebo + etaslope_placebo

    walk_distcfb <- slope_i * time

    addSdArm <- addSd / sqrt(N_ARM)
    walk_distcfb ~ add(addSdArm)
  })
}
