Huang_2025_dexmedetomidine_sedation <- function() {
  description <- paste(
    "Static landmark binomial logistic exposure-response model for successful",
    "sedation -- reaching a Ramsay Sedation Scale (RSS) score >= 3 within",
    "45 min of intranasal dexmedetomidine administration -- in Chinese adults",
    "undergoing elective abdominal surgery in phase III study NCT04383418",
    "(Huang 2025; n = 148 surgical patients in the phase III popPK/ER cohort).",
    "Fitted in R (Version 4.3.3) separately from the NONMEM population PK",
    "fit (Huang_2025_dexmedetomidine), so packaged as its own companion file.",
    "The linear predictor is logit(p) = 0.27 + 0.01 * CMAX (Chi-square ANOVA",
    "vs null model p < 0.001), where CMAX (pg/mL) is the individual",
    "empirical-Bayes predicted peak total plasma dexmedetomidine concentration",
    "from dosing until first RSS >= 3 (or up to 45 min post-dose if RSS >= 3",
    "was not reached), generated from modellib('Huang_2025_dexmedetomidine').",
    "Note that the concentration slope is printed to one significant figure",
    "(0.01 per pg/mL); inverting the printed equation at p = 0.80 and 0.90",
    "gives 111.6 and 192.7 pg/mL versus the paper's stated ~100 and ~180",
    "pg/mL, a gap fully inside two-decimal rounding of the slope (slopes in",
    "0.0107-0.0111 print as 0.01 and span 100-104 and 174-180 pg/mL). No ODE,",
    "no between-subject random effect, and no residual error (Bernoulli",
    "likelihood; placeholder additive residual for rxode2 observation syntax)."
  )
  reference <- paste(
    "Huang Y, Xu S, Djebli N, Jiang H, Yang G (2025). Population",
    "pharmacokinetic modeling of dexmedetomidine nasal spray in Chinese",
    "adults. Frontiers in Pharmacology 16:1662364.",
    "doi:10.3389/fphar.2025.1662364. PMCID: PMC12436384.",
    "Coefficients from Abstract and Results ('Exposure-response analysis');",
    "fitted curve in Figure 3.",
    "Exposure metric produced by modellib('Huang_2025_dexmedetomidine').",
    sep = " "
  )
  vignette <- "Huang_2025_dexmedetomidine"
  units <- list(
    time = "n/a (static landmark exposure-response regression over the first 45 min post-dose; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "prob_rss_ge3 (probability of reaching Ramsay Sedation Scale >= 3 within 45 min, 0-1; also logit_rss_ge3)"
  )

  covariateData <- list(
    CMAX = list(
      description = paste(
        "Individual predicted peak plasma dexmedetomidine concentration",
        "from dosing until first Ramsay Sedation Scale >= 3 (or up to 45 min",
        "post-dose if RSS >= 3 was not reached)."
      ),
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma dexmedetomidine concentration (HPLC-MS/MS assay in",
        "plasma, consistent with Kuang et al. 2022). Single-dose peak",
        "following intranasal administration (75 or 100 ug in phase III",
        "study NCT04383418), derived per subject from individual empirical-",
        "Bayes parameter estimates of the companion final population PK",
        "model modellib('Huang_2025_dexmedetomidine'). Methods ('Exposure-",
        "response analysis'): 'Cmax from the time of dosing until the first",
        "occurrence of a RSS score of >= 3 was calculated using individual",
        "empirical Bayes estimated PK parameters from the final model. If",
        "the RSS score did not reach 3 within 45 min post-dose, then the",
        "predicted maximum concentration up to reaching this level was used",
        "instead.' Enters linearly, uncentred and unscaled, in pg/mL (the",
        "native Cc unit of Huang_2025_dexmedetomidine); CMAX = 0 returns",
        "the intercept-only probability expit(0.27) = 0.567, matching the",
        "y-intercept of Figure 3."
      ),
      source_name = "Cmax"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 148L,
    n_studies = 1L,
    n_observations = "148 binary per-subject sedation-success outcomes (RSS >= 3 within 45 min; landmark analysis, no repeated measures)",
    age_range = "20-65 years",
    age_median = "44 years",
    weight_range = "46-97 kg",
    weight_median = "60 kg",
    bmi_range = "18.6-29.9 kg/m^2",
    bmi_median = "23.3 kg/m^2",
    bsa_range = "1.32-2.19 m^2",
    bsa_median = "1.61 m^2",
    sex_female_pct = 73.0,
    race_ethnicity = "Chinese (all subjects enrolled in China; no race/ethnicity breakdown reported)",
    disease_state = paste(
      "Adults undergoing elective abdominal surgery excluding liver surgery,",
      "requiring general anaesthesia, endotracheal intubation, and mechanical",
      "ventilation (phase III NCT04383418)"
    ),
    dose_range = "75 and 100 ug intranasal dexmedetomidine nasal spray (single dose)",
    regions = "China",
    notes = paste(
      "Phase III cohort baseline demographics from Huang 2025 Table 3",
      "(N = 148 in the PopPK dataset: 40 male, 108 female [73.0%]; Table 1",
      "lists nominal enrolment of N = 80 at 75 ug and N = 80 at 100 ug).",
      "Phase I healthy volunteers (n = 48) did not have Ramsay Sedation",
      "Scale assessments and are excluded from the ER analysis. RSS was",
      "assessed at 15, 30, and 45 min post-dose as well as anytime within",
      "45 min based on sedation status (Table 2 defines scores 1-6; score 3",
      "= 'Responds to commands only')."
    )
  )

  ini({
    # ==================================================================
    # Huang 2025 Abstract and Results ('Exposure-response analysis'),
    # Figure 3: logistic regression in R (Version 4.3.3) of the binary
    # endpoint P(RSS >= 3 within 45 min) on individual EBE Cmax (pg/mL):
    #
    #   logit(p) = 0.27 + 0.01 * Cmax
    #
    # Chi-square ANOVA against the null model: p < 0.001. Standard errors
    # and confidence intervals are not tabulated (Figure 3 plots a 95% CI
    # ribbon). Both coefficients were estimated rather than fixed, so
    # neither is wrapped in fixed().
    # ==================================================================
    logit_ref <- 0.27
    label("Logit of the probability of reaching Ramsay Sedation Scale >= 3 within 45 min at Cmax = 0 pg/mL (unitless)") # Huang 2025 Abstract and Results 'Exposure-response analysis': intercept = 0.27; expit(0.27) = 0.567 matches Figure 3 y-intercept
    cov_cmax_logit <- 0.01
    label("Log-odds of reaching Ramsay Sedation Scale >= 3 within 45 min per 1 pg/mL increase in Cmax (1/(pg/mL))") # Huang 2025 Abstract and Results 'Exposure-response analysis': concentration slope = 0.01 per pg/mL (printed to one significant figure; Chi-square ANOVA p < 0.001)

    # ==================================================================
    # Bernoulli likelihood: no inter-individual random effects and no
    # residual error are estimated in the source regression. The tiny
    # fixed additive residual exists only so rxode2 accepts the
    # observation declaration, mirroring
    # Komatsu_2016_penicillinG_clinical_success.R and
    # Assmus_2022_emodepside_eye_disorder.R.
    # ==================================================================
    addSd_prob_rss_ge3 <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value sedation-success probability; source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # CMAX must be supplied in pg/mL (native Cc unit of Huang_2025_dexmedetomidine).
    logit_rss_ge3 <- logit_ref + cov_cmax_logit * CMAX
    prob_rss_ge3 <- expit(logit_rss_ge3)

    # Deterministic probability of reaching Ramsay Sedation Scale >= 3
    # within 45 min. Downstream callers can sample binary outcomes with
    # rbinom(n, 1, prob_rss_ge3).
    prob_rss_ge3 ~ add(addSd_prob_rss_ge3)
  })
}
