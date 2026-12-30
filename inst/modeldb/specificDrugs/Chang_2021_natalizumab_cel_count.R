Chang_2021_natalizumab_cel_count <- function() {
  description <- paste(
    "Exposure-response model for the number of gadolinium-enhancing (Gd+,",
    "contrast-enhancing) MRI lesions at a 4-weekly visit, as a log-linear",
    "function of the trough alpha-4 integrin saturation by natalizumab",
    "(Chang 2021). Fitted by generalized estimating equations (log link,",
    "negative binomial, exchangeable working correlation) to RESTORE",
    "patients with relapsing-remitting multiple sclerosis who had been",
    "relapse-free on natalizumab 300 mg IV every 4 weeks for at least 1",
    "year and then continued, interrupted or replaced it for 24 weeks;",
    "visits at weeks 4, 8, 12 and 16. The model is static: it has no PK",
    "layer, no dose events and no time dimension. The saturation is supplied",
    "as the ROTROUGH data column. The negative-binomial dispersion was not",
    "reported, so the observation is declared Poisson with the published",
    "mean; the Poisson variance is a lower bound on the source variance.",
    "Companion models from the same paper: Chang_2021_natalizumab_cel",
    "(probability of at least one Gd+ lesion) and",
    "Chang_2021_natalizumab_relapse (relapse within a 4-week period)."
  )
  reference <- paste(
    "Chang I, Muralidharan KK, Campbell N, Ho PR.",
    "Modeling the efficacy of natalizumab in multiple sclerosis patients",
    "who switch from every-4-week dosing to extended-interval dosing.",
    "J Clin Pharmacol. 2021;61(3):339. doi:10.1002/jcph.1737.",
    "PMCID PMC7891569."
  )
  vignette <- "Chang_2021_natalizumab"

  units <- list(
    time = "n/a (static exposure-response model evaluated once per visit; no time dimension)",
    dosing = "n/a (no dose events; natalizumab acts through the ROTROUGH data column)",
    concentration = "n/a",
    cel_count = "number of Gd+ lesions at the visit"
  )

  covariateData <- list(
    ROTROUGH = list(
      description = "Trough alpha-4 integrin saturation by natalizumab on peripheral blood mononuclear cells at the visit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Percent (0-100), NOT a fraction: the slope is per percentage point.",
        "Enters the log mean linearly and uncentred. In the RESTORE fit it is",
        "the measured saturation at weeks 4, 8, 12 and 16, paired with the",
        "lesion count at the same visit (Chang 2021 Methods, Model Building).",
        "For prediction the source supplies the steady-state trough",
        "saturation simulated from the Muralidharan 2017 natalizumab PK/PD",
        "model (Supplemental Table S1)."
      ),
      source_name = "x_ij, 'alpha-4 integrin saturation level'"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 175L,
    n_studies = 1L,
    age_range = "not reported in Chang 2021 (adults; RESTORE, Fox 2014)",
    weight_range = "not reported for RESTORE in Chang 2021",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "relapsing-remitting multiple sclerosis, relapse-free on natalizumab 300 mg IV every 4 weeks for at least 1 year before randomisation",
    dose_range = "RESTORE (NCT01071083): randomised 1:1:2 to continue natalizumab 300 mg IV every 4 weeks (n = 45), switch to placebo (n = 42) or switch to an alternate therapy (intramuscular interferon beta-1a, glatiramer acetate or methylprednisolone; n = 88) for 24 weeks, then resume natalizumab at week 28",
    regions = "not reported in Chang 2021",
    notes = "Fitted to RESTORE weeks 4, 8, 12 and 16 (Chang 2021 Methods). External validation against REFINE (NCT01405820) every-4-week (n = 51) and every-12-week (n = 45) arms through week 24 (Chang 2021 Table 1)."
  )

  paper_specific_parameters <- c("lcel_ro0")

  ini({
    # Chang 2021 Results, Modeling Results: 'The estimates (+/- SE) for the
    # model parameter were beta0 = 1.22 +/- 0.36 and beta1 = -0.13 +/- 0.02
    # (P < .0001) for the log response', log link (Methods, Model Building).
    # Checked against the fitted curve of Figure 2: about 2.3 lesions at 3%
    # saturation and about 0.9 at 10%, matching exp(1.22 - 0.13 * x).
    lcel_ro0 <- 1.22
    label("Log of the mean number of Gd+ lesions at zero alpha-4 integrin saturation (lesions)")
    cov_ro_cel_count <- -0.13
    label("Change in the log mean Gd+ lesion count per percentage point of trough alpha-4 integrin saturation (1/%)")
  })

  model({
    lambda <- exp(lcel_ro0 + cov_ro_cel_count * ROTROUGH)
    cel_count <- lambda

    # Marginal mean number of Gd+ lesions at a visit. Negative binomial in
    # the source with an unreported dispersion; Poisson here.
    cel_count ~ pois(lambda)
  })
}
