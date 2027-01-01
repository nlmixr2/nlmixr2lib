Straatmijer_2023_ustekinumab_w8_biorem_w12 <- function() {
  description <- paste0(
    "Logistic exposure-response model for BIOCHEMICAL REMISSION at week ",
    "12 versus the week-8 ustekinumab trough concentration in adults ",
    "with Crohn's disease starting ustekinumab (Straatmijer 2023, 124 ",
    "patients). Biochemical remission is CRP <= 5 mg/L and faecal ",
    "calprotectin <= 250 mg/kg. The trough is the individual prediction ",
    "of the companion population PK model, supplied as the CTROUGH ",
    "column. Univariate fit: odds ratio 1.35 per ug/mL (95% CI 1.16-1.56); ",
    "the intercept is not printed and was recovered from the fitted ",
    "curve of Figure 3 top-left. Typical-value model with no random effects. One of ",
    "three Straatmijer_2023_ustekinumab_* exposure-response models."
  )
  reference <- paste(
    "Straatmijer T, Biemans VBC, Moes DJAR, Hoentjen F, ter Heine R,",
    "Maljaars PWJ, Theeuwen R, Pierik M, Duijvestein M, van der Meulen-de",
    "Jong AE; Dutch Initiative on Crohn and Colitis (ICC). Ustekinumab",
    "Trough Concentrations Are Associated with Biochemical Outcomes in",
    "Patients with Crohn's Disease. Dig Dis Sci. 2023;68(6):2647-2657.",
    "doi:10.1007/s10620-023-07822-7.",
    "Slope from the Results text and Figure 3 top-left; intercept digitised",
    "from the same panel by the maintainers.",
    sep = " "
  )
  vignette <- "Straatmijer_2023_ustekinumab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_biorem (probability of biochemical remission at week 12, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Ustekinumab serum trough concentration at week 8",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "TOTAL serum ustekinumab (ELISA, Sanquin) at the week-8 landmark, ",
        "just before the SC dose given at that visit; the individual ",
        "prediction of the companion population PK model ",
        "modellib('Straatmijer_2023_ustekinumab') rather than a measured ",
        "value, because samples were not drawn exactly at the landmark ",
        "(Straatmijer 2023 Methods 'Ustekinumab Levels'). Enters the logit ",
        "LINEARLY and UNCENTRED, per ug/mL. Figure 3 top-left spans 0.2-18.2 ug/mL."
      ),
      source_name = "UST levels week 8"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 124L,
    n_studies = 1L,
    n_observations = "124 patients, one landmark outcome each; 32/124 (25.8%) in biochemical remission at week 12",
    age_range = "mean 41 years (SD 14)",
    sex_female_pct = 62.1,
    disease_state = "Active Crohn's disease (biochemical or endoscopic activity) starting ustekinumab; 96% anti-TNF experienced",
    dose_range = "Weight-tiered IV induction (260, 390 or 520 mg), 90 mg SC at week 8, then 90 mg SC every 8 or 12 weeks",
    regions = "Netherlands (four academic centres of the Initiative on Crohn and Colitis Registry)",
    notes = paste0(
      "Prospective observational registry (Straatmijer 2023 Table 1). ",
      "Patients with missing outcome data were counted as non-responders. ",
      "Median week-8 trough in remitters versus non-remitters: 6.6 versus 3.9 ug/mL (P < 0.01)."
    )
  )

  ini({
    # Straatmijer 2023 Results and Figure 3 top-left: univariate logistic regression
    # logit(P) = b0 + b1 * C. Only the odds ratio exp(b1) is printed.
    logite0 <- -2.73; label("Logit of biochemical remission at week 12 at zero week-8 trough (unitless)") # not printed; digitised from Figure 3 top-left: least-squares fit of 263 curve pixels with the slope fixed at log(1.35) gives b0 = -2.73 (P = 0.061 at 0 ug/mL); a free two-parameter fit returns OR 1.344
    cov_ctrough_biorem <- log(1.35); label("Log-odds of biochemical remission at week 12 per ug/mL of week-8 trough (mL/ug)") # Results and Figure 3 top-left: OR 1.35, 95% CI 1.16-1.56, P < 0.01

    addSd_prob_biorem <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_biorem <- logite0 + cov_ctrough_biorem * CTROUGH
    prob_biorem <- expit(logit_biorem)
    prob_biorem ~ add(addSd_prob_biorem)
  })
}
