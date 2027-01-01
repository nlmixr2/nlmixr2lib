FernandezTeruel_2022_lurbinectedin_plt_decrease_auctot <- function() {
  description <- paste(
    "Linear logistic exposure-safety model for grade >= 3 thrombocytopenia",
    "(NCI-CTCAE v4, from routine blood counts) against TOTAL lurbinectedin",
    "exposure in adults with cancer receiving single-agent lurbinectedin",
    "every 3 weeks at 0.02-6.9 mg/m^2 (Fernandez-Teruel 2022, pooled phase",
    "I-III, n = 692). logit(P) = -3.96 + 0.00136 * AUCtot - 0.00635 *",
    "(platelets - 243) - 2.31 * (BSA - 1.75) - 1.23 * (albumin - 4.0) -",
    "0.00911 * (AAG - 121), with AUCtot the cycle-1 total AUC in ug*h/L,",
    "platelets in 10^9/L, albumin in g/dL and AAG in mg/dL. The AAG centring",
    "value is not printed; 121 mg/dL (the PopPK reference) is assumed (see",
    "the vignette). The paper's alternative to the preferred",
    "unbound-exposure model FernandezTeruel_2022_lurbinectedin_plt_decrease.",
    "There is no PK layer: AUCtot is supplied as data."
  )
  reference <- paste(
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Integrated exposure-response",
    "analysis of efficacy and safety of lurbinectedin to support the dose",
    "regimen in small-cell lung cancer. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594. doi:10.1007/s00280-021-04366-3. PMID 34739582.",
    "PMCID PMC9054899. Model form from Eq. 9 plus the AAG term reported in",
    "Table 1; estimates from Table 1."
  )
  vignette <- "FernandezTeruel_2022_lurbinectedin"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_LURBINECTEDIN covariate column)",
    concentration = "prob_plt_decrease (probability of grade >= 3 thrombocytopenia, 0-1)"
  )

  covariateData <- list(
    AUC_LURBINECTEDIN = list(
      description = "Cycle-1 total (bound + unbound) lurbinectedin plasma AUC from time zero to infinity",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY and uncentred. AUCtot = Dose / CL from the PopPK",
        "empirical Bayes clearance; reproduce with",
        "modellib('FernandezTeruel_2022_lurbinectedin') as 1000 * Dose (mg) /",
        "CL (L/h)."
      ),
      source_name = "AUCtot"
    ),
    PLT = list(
      description = "Platelet count at baseline",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value, time-fixed; centred at 243 (Eq. 9). Units assumed 10^9/L.",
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
      notes = "Time-fixed. Centred at 4.0 g/dL (Eq. 9); model() converts the canonical g/L column with ALB * 0.1.",
      source_name = "Albumin"
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Table 1 'SlopeAAG' = -0.00911 is per mg/dL (the PopPK",
        "unit); model() converts the canonical g/L column with AAG * 100.",
        "The centring value is not printed; 121 mg/dL (the PopPK reference",
        "AAG, Eqs. 2-6) is assumed."
      ),
      source_name = "AAG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 692L,
    n_studies = 10L,
    disease_state = "Advanced solid tumours and haematological malignancies, single-agent lurbinectedin",
    dose_range = "0.02-6.9 mg/m^2 or flat doses up to 7 mg, every 3 weeks",
    regions = "Europe and North America (PharmaMar-sponsored phase I-III trials)",
    notes = "Same exposure-safety pool as FernandezTeruel_2022_lurbinectedin_plt_decrease."
  )

  ini({
    logite0 <- -3.96
    label("Logit of the grade >= 3 thrombocytopenia probability at zero exposure and reference covariates (unitless)") # Table 1 AUCtot model 'Baseline' = -3.96 (RSE 10.1%)
    cov_auc_logit <- 0.00136
    label("Logit slope per ug*h/L of total AUC (1/(ug*h/L))") # Table 1 AUCtot model 'SlopeAUCu (ug*h/L)' = 0.00136 (RSE 34.2%); the row label repeats 'AUCu' but the unit and model heading are AUCtot
    cov_plt_logit <- -0.00635
    label("Logit slope per 10^9/L of baseline platelets above 243 (1/(10^9/L))") # Table 1 AUCtot model 'SlopePlatelets' = -0.00635 (RSE 45.5%)
    cov_bsa_logit <- -2.31
    label("Logit slope per m^2 of BSA above 1.75 (1/m^2)") # Table 1 AUCtot model 'SlopeBSA' = -2.31 (RSE 32.9%)
    cov_alb_logit <- -1.23
    label("Logit slope per g/dL of baseline albumin above 4.0 (1/(g/dL))") # Table 1 AUCtot model 'SlopeAlbumin' = -1.23 (RSE 35.8%)
    cov_aag_logit <- -0.00911
    label("Logit slope per mg/dL of baseline AAG above 121 (1/(mg/dL))") # Table 1 AUCtot model 'SlopeAAG' = -0.00911 (RSE 45.5%); centring value assumed, see vignette

    addSd_prob_plt_decrease <- fixed(0.001)
    label("Placeholder additive residual SD on the grade >= 3 thrombocytopenia probability; the source likelihood is Bernoulli with no residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    alb_gdl <- ALB * 0.1 # canonical g/L -> g/dL used in Eq. 9
    aag_mgdl <- AAG * 100 # canonical g/L -> mg/dL used in Table 1
    logit_plt_decrease <- logite0 + cov_auc_logit * AUC_LURBINECTEDIN +
      cov_plt_logit * (PLT - 243) + cov_bsa_logit * (BSA - 1.75) +
      cov_alb_logit * (alb_gdl - 4.0) + cov_aag_logit * (aag_mgdl - 121)
    prob_plt_decrease <- expit(logit_plt_decrease)
    prob_plt_decrease ~ add(addSd_prob_plt_decrease)
  })
}
