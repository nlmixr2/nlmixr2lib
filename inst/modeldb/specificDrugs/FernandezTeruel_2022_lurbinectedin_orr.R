FernandezTeruel_2022_lurbinectedin_orr <- function() {
  description <- paste(
    "Sigmoid-Emax logistic exposure-efficacy model for objective response",
    "(RECIST 1.1 complete or partial response confirmed by an independent",
    "review committee) in adults with relapsed small-cell lung cancer",
    "receiving lurbinectedin 3.2 mg/m^2 as a 1-h IV infusion every 3 weeks",
    "(study B-005; Fernandez-Teruel 2022, n = 99). logit(P) = -10 + Emax *",
    "AUCu^10 / (877^10 + AUCu^10), with AUCu the cycle-1 unbound",
    "lurbinectedin AUC in ng*h/L and Emax 10.81 for sensitive disease",
    "(chemotherapy-free interval >= 90 days) or 8.49 for resistant disease",
    "(< 90 days): maximal response probabilities 69.1% and 18.1%. There is",
    "no PK layer: AUCu is supplied as data; derive it from",
    "FernandezTeruel_2022_lurbinectedin as 1000 * fu * Dose / CL."
  )
  reference <- paste(
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Integrated exposure-response",
    "analysis of efficacy and safety of lurbinectedin to support the dose",
    "regimen in small-cell lung cancer. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594. doi:10.1007/s00280-021-04366-3. PMID 34739582.",
    "PMCID PMC9054899. Model form from Eq. 7; estimates from Table 1."
  )
  vignette <- "FernandezTeruel_2022_lurbinectedin"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_LURBINECTEDIN_UNBOUND covariate column)",
    concentration = "prob_orr_central (probability of objective response by independent review committee, 0-1)"
  )

  covariateData <- list(
    AUC_LURBINECTEDIN_UNBOUND = list(
      description = "Cycle-1 unbound lurbinectedin plasma AUC from time zero to infinity",
      units = "ng*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual AUCtot = Dose / CL (ug*h/L) from the empirical Bayes",
        "clearance of the PopPK model, converted to unbound with Eq. 1 and",
        "expressed in ng*h/L. Reproduce with",
        "modellib('FernandezTeruel_2022_lurbinectedin'): AUCu = 1000 * fu *",
        "1000 * Dose / CL. Study B-005 median (range) 1400 (433-3136)",
        "ng*h/L; Figure 1 95% prediction interval approximately 620-2300."
      ),
      source_name = "AUCu"
    ),
    CHEMOTHERAPY_FREE_INTERVAL_LT90D = list(
      description = "Resistant relapse: chemotherapy-free interval after first-line chemotherapy shorter than 90 days",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sensitive disease, CTFI >= 90 days)",
      notes = paste(
        "Selects the Table 1 Emax: 8.49 when 1 (resistant), 10.81 when 0",
        "(sensitive). Source dataset coding 'CTFI 2' in Table 2 (Cox OS)."
      ),
      source_name = "CTFI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 99L,
    n_studies = 1L,
    disease_state = "Relapsed small-cell lung cancer after one prior chemotherapy-containing line (resistant or sensitive by chemotherapy-free interval)",
    dose_range = "Lurbinectedin 3.2 mg/m^2 1-h IV infusion every 3 weeks",
    regions = "Europe and North America (basket trial PM1183-B-005-14, NCT02454972)",
    notes = paste(
      "SCLC cohort of study B-005 with exposure and independent-review",
      "response data (96 per Table S1, 99 per the Methods). Observed",
      "responders by AUCu quartile are plotted in Figure 1."
    )
  )

  ini({
    logite0 <- fixed(-10)
    label("Logit of the objective-response probability at zero exposure (unitless)") # Eq. 7, intercept printed as the constant -10
    emax_sensitive <- 10.81
    label("Maximal logit increase with exposure, sensitive disease (unitless)") # Table 1 'Emax sensitive' = 10.81 (RSE 3.94%)
    emax_resistant <- 8.49
    label("Maximal logit increase with exposure, resistant disease (unitless)") # Table 1 'Emax resistant' = 8.49 (RSE 5.88%)
    lec50 <- log(877)
    label("Unbound AUC producing half the maximal logit increase (ng*h/L)") # Table 1 'EC50 (ng*h/L)' = 877 (RSE 7.73%)
    lhill <- fixed(log(10))
    label("Hill coefficient of the AUCu effect (unitless)") # Eq. 7, exponent printed as the constant 10

    # Bernoulli likelihood in the source: no between-subject variability and
    # no residual error. The tiny fixed additive residual lets rxode2 attach
    # an error model to the probability; it is not a published quantity.
    addSd_prob_orr_central <- fixed(0.001)
    label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli with no residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    emax <- emax_sensitive * (1 - CHEMOTHERAPY_FREE_INTERVAL_LT90D) +
      emax_resistant * CHEMOTHERAPY_FREE_INTERVAL_LT90D

    # Eq. 7
    logit_orr <- logite0 + emax * AUC_LURBINECTEDIN_UNBOUND^hill /
      (ec50^hill + AUC_LURBINECTEDIN_UNBOUND^hill)
    prob_orr_central <- expit(logit_orr)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
