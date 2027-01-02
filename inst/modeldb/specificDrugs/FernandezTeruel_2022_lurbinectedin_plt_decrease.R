FernandezTeruel_2022_lurbinectedin_plt_decrease <- function() {
  description <- paste(
    "Linear logistic exposure-safety model for grade >= 3 thrombocytopenia",
    "(NCI-CTCAE v4, from routine blood counts) in adults with cancer",
    "receiving single-agent lurbinectedin every 3 weeks at 0.02-6.9 mg/m^2",
    "(Fernandez-Teruel 2022, pooled phase I-III, n = 692). logit(P) = -4.61",
    "+ 0.000873 * AUCu - 0.01 * (platelets - 243) - 2.58 * (BSA - 1.75) -",
    "1.04 * (albumin - 4.0), with AUCu the cycle-1 unbound lurbinectedin AUC",
    "in ng*h/L, baseline platelets in 10^9/L and albumin in g/dL; this is",
    "the paper's final (preferred) thrombocytopenia model. There is no PK",
    "layer: AUCu is supplied as data. The AUCtot model is",
    "FernandezTeruel_2022_lurbinectedin_plt_decrease_auctot."
  )
  reference <- paste(
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Integrated exposure-response",
    "analysis of efficacy and safety of lurbinectedin to support the dose",
    "regimen in small-cell lung cancer. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594. doi:10.1007/s00280-021-04366-3. PMID 34739582.",
    "PMCID PMC9054899. Model form from Eq. 9; estimates from Table 1."
  )
  vignette <- "FernandezTeruel_2022_lurbinectedin"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_LURBINECTEDIN_UNBOUND covariate column)",
    concentration = "prob_plt_decrease (probability of grade >= 3 thrombocytopenia, 0-1)"
  )

  covariateData <- list(
    AUC_LURBINECTEDIN_UNBOUND = list(
      description = "Cycle-1 unbound lurbinectedin plasma AUC from time zero to infinity",
      units = "ng*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY and uncentred. Derived from the PopPK empirical",
        "Bayes clearance and Eq. 1; reproduce with",
        "modellib('FernandezTeruel_2022_lurbinectedin') as 1000 * fu * 1000",
        "* Dose / CL."
      ),
      source_name = "AUCu"
    ),
    PLT = list(
      description = "Platelet count at baseline",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value, time-fixed; centred at 243 (Eq. 9). Units not",
        "printed in the source; 10^9/L is assumed from the 243 centring",
        "value."
      ),
      source_name = "Platelets"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline, time-fixed; centred at 1.75 m^2 (Eq. 9).",
      source_name = "BSA"
    ),
    ALB = list(
      description = "Serum albumin concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. The source centres albumin at 4.0 g/dL (Eq. 9);",
        "model() converts the canonical g/L column with ALB * 0.1."
      ),
      source_name = "Albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 692L,
    n_studies = 10L,
    disease_state = "Advanced solid tumours and haematological malignancies, single-agent lurbinectedin",
    dose_range = "0.02-6.9 mg/m^2 or flat doses up to 7 mg, every 3 weeks",
    regions = "Europe and North America (PharmaMar-sponsored phase I-III trials)",
    notes = paste(
      "Exposure-safety pool of single-agent phase I-III studies. Cycle-1",
      "exposure; grade >= 3 thrombocytopenia by NCI-CTCAE v4 from routine",
      "blood counts."
    )
  )

  ini({
    logite0 <- -4.61
    label("Logit of the grade >= 3 thrombocytopenia probability at zero exposure and reference covariates (unitless)") # Table 1 'Baseline' = -4.61 (RSE 8.32%)
    cov_auc_unbound_logit <- 0.000873
    label("Logit slope per ng*h/L of unbound AUC (1/(ng*h/L))") # Table 1 'SlopeAUCu (ng*h/L)' = 0.000873 (RSE 19.9%)
    cov_plt_logit <- -0.01
    label("Logit slope per 10^9/L of baseline platelets above 243 (1/(10^9/L))") # Table 1 'SlopePlatelets' = -0.01 (RSE 41.9%)
    cov_bsa_logit <- -2.58
    label("Logit slope per m^2 of BSA above 1.75 (1/m^2)") # Table 1 'SlopeBSA' = -2.58 (RSE 31.9%)
    cov_alb_logit <- -1.04
    label("Logit slope per g/dL of baseline albumin above 4.0 (1/(g/dL))") # Table 1 'SlopeAlbumin' = -1.04 (RSE 36.9%)

    addSd_prob_plt_decrease <- fixed(0.001)
    label("Placeholder additive residual SD on the grade >= 3 thrombocytopenia probability; the source likelihood is Bernoulli with no residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    alb_gdl <- ALB * 0.1 # canonical g/L -> g/dL used in Eq. 9
    # Eq. 9
    logit_plt_decrease <- logite0 + cov_auc_unbound_logit * AUC_LURBINECTEDIN_UNBOUND +
      cov_plt_logit * (PLT - 243) + cov_bsa_logit * (BSA - 1.75) +
      cov_alb_logit * (alb_gdl - 4.0)
    prob_plt_decrease <- expit(logit_plt_decrease)
    prob_plt_decrease ~ add(addSd_prob_plt_decrease)
  })
}
