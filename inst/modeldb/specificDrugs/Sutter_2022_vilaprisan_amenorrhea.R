Sutter_2022_vilaprisan_amenorrhea <- function() {
  description <- paste(
    "Landmark sigmoid Emax exposure-response model for the probability of",
    "induced amenorrhoea (no bleeding or spotting after the initial bleeding",
    "episode until the end of 12 weeks of treatment) in women with uterine",
    "fibroids treated with oral vilaprisan or placebo in ASTEROID 1 (Sutter",
    "2022). The probability rises from a placebo response fixed to zero to a",
    "maximum of 0.59 as a sigmoid function of the individual steady-state",
    "daily AUC(0-24) of vilaprisan, a covariate column produced by the",
    "companion popPK model Sutter_2022_vilaprisan."
  )
  reference <- paste(
    "Sutter G, Frei M, Schultze-Mosgau MH, Petersdorf K, Seitz C, Ploeger BA.",
    "Assessment of the safe and efficacious dose of the selective progesterone",
    "receptor modulator vilaprisan for the treatment of patients with uterine",
    "fibroids by exposure-response modelling and simulation.",
    "Br J Clin Pharmacol. 2022;88(2):734-741. doi:10.1111/bcp.15014"
  )
  vignette <- "Sutter_2022_vilaprisan"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "prob_amenorrhea (probability of induced amenorrhoea, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    AUC_VILAPRISAN = list(
      description = "Individual steady-state daily (0-24 h) AUC of vilaprisan",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual AUC(0-24)ss estimated with the popPK model",
        "(Sutter_2022_vilaprisan); 0 for placebo. Time-fixed per subject: the",
        "probability is a landmark outcome at the end of 12 weeks of",
        "treatment. ASTEROID 2 bin medians after 2 mg/day were 122-243 ug*h/L",
        "(Sutter 2022 Table 2)."
      ),
      source_name = "AUC(0-24)ss"
    )
  )

  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "Black or African American",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not Black or African American)",
      notes = paste(
        "Racial category was tested on Pmax and EAUC50 and was not",
        "statistically significant (Supplementary Methods; Results, Figure 2).",
        "Subgroup estimates were shown graphically only."
      ),
      source_name = "racial category"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 275L,
    n_studies = 1L,
    age_range = "27-50 years",
    age_median = "43 years",
    weight_range = "37-153 kg",
    weight_median = "70.4 kg",
    sex_female_pct = 100,
    race_ethnicity = c(White = 48.7, Asian = 25.5, Black = 21.5, Hispanic = 4.0, Other = 0.4),
    disease_state = "Premenopausal women with uterine fibroids and heavy menstrual bleeding",
    dose_range = "Placebo or oral vilaprisan 0.5, 1, 2 or 4 mg once daily for 12 weeks",
    regions = "North America, Europe, Asia",
    notes = paste(
      "Estimated on ASTEROID 1 only (n = 275, Supplementary Table 5) by",
      "maximum likelihood with the R package ucminf; qualified against",
      "ASTEROID 2 (n = 79, placebo or 2 mg/day; Table 2)."
    )
  )

  ini({
    # Sutter 2022 Equation 1 and Supplementary Table 7.
    e0 <- fixed(0); label("Probability of induced amenorrhoea after placebo, P0 (fraction)") # Suppl. Table 7 'P0' = 'Fixed to 0'
    lemax <- log(0.59); label("Maximum probability of induced amenorrhoea, Pmax (fraction)") # Suppl. Table 7 'Pmax' = 0.59 (RSE 8.26%, 95% CI 0.49-0.68)
    lauc50 <- log(36.93); label("Steady-state AUC(0-24) giving half of Pmax, EAUC50 (ug*h/L)") # Suppl. Table 7 'EAUC50' = 36.93 ug*h/L (RSE 64.08%, 95% CI 27.69-48.69)
    hill <- 4.01; label("Shape factor gamma of the sigmoid (unitless)") # Suppl. Table 7 'gamma' = 4.01 (RSE 13.97%, 95% CI 1.30-12.66)

    # Placeholder residual: the source likelihood is Bernoulli and estimates
    # no residual error or between-subject variability.
    addSd_prob_amenorrhea <- fixed(0.001); label("Placeholder additive residual SD on prob_amenorrhea; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    emax <- exp(lemax)
    auc50 <- exp(lauc50)

    # Equation 1: P(IA = 1) = P0 + (Pmax - P0) * AUC^gamma / (AUC^gamma + EAUC50^gamma)
    prob_amenorrhea <- e0 + (emax - e0) * AUC_VILAPRISAN^hill /
      (AUC_VILAPRISAN^hill + auc50^hill)

    prob_amenorrhea ~ add(addSd_prob_amenorrhea)
  })
}
